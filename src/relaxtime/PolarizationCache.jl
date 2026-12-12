"""
# PolarizationCache.jl

极化函数计算缓存模块，通过哈希表避免重复计算相同参数的极化函数。

## 使用场景
在单次输运系数计算中，多个散射过程/散射道可能需要相同参数的极化函数：
- 同一散射过程的t/u道可能共享Π
- 不同散射过程（如uu→uu和dd→dd）共享Π_uu
- 相同(k0, k_norm)但不同通道(:P vs :S)需分别缓存

缓存键对 Float64 参数做 mantissa 量化；收益取决于实际命中率。
字典和统计按 Julia Task 隔离；同一 Task 切换线程时仍复用自己的条目。
接口、单位和完整示例见 `docs/api/relaxtime/polarization/PolarizationCache.md`。
"""
module PolarizationCache

using ..PolarizationAniso: polarization_aniso, polarization_loop, polarization_from_loop, moving_strange_loop, EPS_K
using ..OneLoopIntegralsCorrection: normalize_b0_direction

# 导出函数
export polarization_aniso_cached, reset_cache!, get_cache_stats

@inline function _channel_code(channel::Symbol)::UInt8
    channel === :P && return UInt8(0x01)
    channel === :S && return UInt8(0x02)
    throw(ArgumentError("Unknown polarization channel: $channel (expected :P or :S)"))
end

include("StaticLoopTable.jl")
using Main.Constants_PNJL: Λ_inv_fm

# Production profiles own this object for precisely one background. Each
# flavor line holds its last exact kinematics; it covers consecutive P/S and
# mixed/simple queries without growing to millions of hash entries.
mutable struct PointLoopLine
    k0::Float64
    k::Float64
    b::NTuple{2,Float64}
    table::Vector{StaticLoopCell}
end
struct PointScatteringContext
    lines::Dict{Tuple{NTuple{8,Float64},Int,Symbol},PointLoopLine}
    interpolate_static::Bool
end
PointScatteringContext(;interpolate_static=false) = PointScatteringContext(
    Dict{Tuple{NTuple{8,Float64},Int,Symbol},PointLoopLine}(),interpolate_static)

@inline function point_polarization(ctx::PointScatteringContext,channel,k0,k,m1,m2,mu1,mu2,
                                    T,phi,phibar,xi,a1,a2,ns,direction)
    key = ((m1,m2,mu1,mu2,T,phi,phibar,xi),ns,direction)
    line = get!(ctx.lines,key) do
        PointLoopLine(NaN,NaN,(NaN,NaN),StaticLoopCell[])
    end
    if line.k0 != k0 || line.k != k
        direct(q)=ctx.interpolate_static && ns==1 && mu1==mu2 && k0!=0 && q>EPS_K ?
            moving_strange_loop(k0,q,m1,m2,mu1,T,phi,phibar,xi,direction) :
            polarization_loop(k0,q,m1,m2,mu1,mu2,T,phi,phibar,xi,ns,direction)
        v=nothing
        if ctx.interpolate_static && k0==0.0 && mu1==mu2 && 1e-4<k<2Λ_inv_fm
            if isempty(line.table)
                line.table=_static_loop_table(q->complex(direct(q)...),m1,m2,Λ_inv_fm)
            end
            v=_lookup_static(line.table,k)
        end
        line.b = v===nothing ? direct(k) : v
        line.k0 = k0
        line.k = k
    end
    return polarization_from_loop(channel,k0+mu1-mu2,k,m1,m2,a1,a2,line.b)
end

# 缓存量化精度：通过截断 Float64 的 mantissa（有效位）把“浮点容差”落到离散桶。
# 好处：
# 1) Dict 的 hash/== 一致性由“离散桶”保证
# 2) 避免 round(sigdigits=...) 带来的 log10/^ 等昂贵开销（profile 热点）
# 3) 量化后的相对误差上界约为 2^(-CACHE_MANTISSA_BITS)
const CACHE_MANTISSA_BITS = 40  # 2^-40 ≈ 9.09e-13，接近原先 1e-12 的容差目标

const _SIGN_EXP_MASK = UInt64(0xFFF0000000000000)
const _MANTISSA_MASK = UInt64(0x000FFFFFFFFFFFFF)
const _MANTISSA_KEEP_MASK = _MANTISSA_MASK & ~((UInt64(1) << (52 - CACHE_MANTISSA_BITS)) - 1)

@inline function _round_cache(x::Float64)
    # 这些特殊值保持不变
    (x == 0.0 || isnan(x) || isinf(x)) && return x
    bits = reinterpret(UInt64, x)
    sign_exp = bits & _SIGN_EXP_MASK
    mantissa = bits & _MANTISSA_MASK
    return reinterpret(Float64, sign_exp | (mantissa & _MANTISSA_KEEP_MASK))
end

# ----------------------------------------------------------------------------
# 缓存键结构
# ----------------------------------------------------------------------------

"""
    PolarizationKey

极化函数缓存的键结构，包含所有影响计算结果的参数。

# 字段
- `channel`: 通道类型（:P或:S）
- `k0`: 能量分量（fm⁻¹）
- `k_norm`: 三动量大小（fm⁻¹）
- `m1, m2`: 两个夸克质量（fm⁻¹）
- `μ1, μ2`: 两个夸克化学势（fm⁻¹）
- `T`: 温度（fm⁻¹）
- `Φ, Φbar`: Polyakov环期望值
- `ξ`: 各向异性参数
- `A1, A2`: 预计算的A函数值（fm⁻²）
- `num_s_quark`: 奇异夸克数量（0或1）

# 注意
hash/isequal 比较量化后的键；同桶复用不等于任意两值的近似相等判断。
"""
struct PolarizationKey
    channel_code::UInt8
    k0::Float64
    k_norm::Float64
    m1::Float64
    m2::Float64
    μ1::Float64
    μ2::Float64
    T::Float64
    Φ::Float64
    Φbar::Float64
    ξ::Float64
    A1::Float64
    A2::Float64
    num_s_quark::UInt8
    b0_direction::Symbol

    function PolarizationKey(channel::Symbol, k0::Float64, k_norm::Float64,
                             m1::Float64, m2::Float64, μ1::Float64, μ2::Float64,
                             T::Float64, Φ::Float64, Φbar::Float64, ξ::Float64,
                             A1::Float64, A2::Float64, num_s_quark::Int;
                             b0_direction::Symbol=:aligned)
        return new(
            _channel_code(channel),
            _round_cache(k0),
            _round_cache(k_norm),
            _round_cache(m1),
            _round_cache(m2),
            _round_cache(μ1),
            _round_cache(μ2),
            _round_cache(T),
            _round_cache(Φ),
            _round_cache(Φbar),
            _round_cache(ξ),
            _round_cache(A1),
            _round_cache(A2),
            UInt8(num_s_quark),
            normalize_b0_direction(b0_direction),
        )
    end
end

@inline function Base.isequal(a::PolarizationKey, b::PolarizationKey)
    return a.channel_code == b.channel_code &&
           isequal(a.k0, b.k0) &&
           isequal(a.k_norm, b.k_norm) &&
           isequal(a.m1, b.m1) &&
           isequal(a.m2, b.m2) &&
           isequal(a.μ1, b.μ1) &&
           isequal(a.μ2, b.μ2) &&
           isequal(a.T, b.T) &&
           isequal(a.Φ, b.Φ) &&
           isequal(a.Φbar, b.Φbar) &&
           isequal(a.ξ, b.ξ) &&
           isequal(a.A1, b.A1) &&
           isequal(a.A2, b.A2) &&
           a.num_s_quark == b.num_s_quark &&
           a.b0_direction === b.b0_direction
end

@inline function Base.hash(k::PolarizationKey, h::UInt)
    h = hash(k.channel_code, h)
    h = hash(k.k0, h)
    h = hash(k.k_norm, h)
    h = hash(k.m1, h)
    h = hash(k.m2, h)
    h = hash(k.μ1, h)
    h = hash(k.μ2, h)
    h = hash(k.T, h)
    h = hash(k.Φ, h)
    h = hash(k.Φbar, h)
    h = hash(k.ξ, h)
    h = hash(k.A1, h)
    h = hash(k.A2, h)
    h = hash(k.num_s_quark, h)
    h = hash(k.b0_direction, h)
    return h
end

# ----------------------------------------------------------------------------
# Task 内缓存存储
# ----------------------------------------------------------------------------

mutable struct PolarizationCacheState
    entries::Dict{PolarizationKey, Tuple{Float64, Float64}}
    total_calls::Int
    hits::Int
end

PolarizationCacheState() = PolarizationCacheState(Dict{PolarizationKey,Tuple{Float64,Float64}}(), 0, 0)
const _CACHE_TLS_KEY = gensym(:polarization_cache)

@inline _task_cache() = get!(PolarizationCacheState, task_local_storage(), _CACHE_TLS_KEY)::PolarizationCacheState

@inline _existing_task_cache() =
    get(task_local_storage(), _CACHE_TLS_KEY, nothing)::Union{Nothing, PolarizationCacheState}

# Diagnostic adapters can prefill a temporary cache without changing the caller's cache.
function _with_isolated_cache(f::F) where {F}
    state = PolarizationCacheState()
    return task_local_storage(_CACHE_TLS_KEY, state) do
        f(state.entries)
    end
end

# ----------------------------------------------------------------------------
# 带缓存的极化函数接口
# ----------------------------------------------------------------------------

"""
    polarization_aniso_cached(channel, k0, k_norm, m1, m2, μ1, μ2, T, Φ, Φbar, ξ, A1_value, A2_value, num_s_quark)

带缓存的极化函数计算，自动查询缓存或调用底层计算函数。

# 参数
与`PolarizationAniso.polarization_aniso`完全相同

# 返回值
返回元组 `(Π_real, Π_imag)`

能量、动量、质量、化学势和温度使用 fm⁻¹，A 函数与返回分量使用 fm⁻²。
本层不做单位转换。缓存命中复用当前 Task 中同一量化桶的结果。
"""
function polarization_aniso_cached(channel::Symbol, k0::Float64, k_norm::Float64, 
                                  m1::Float64, m2::Float64, μ1::Float64, μ2::Float64, 
                                  T::Float64, Φ::Float64, Φbar::Float64, ξ::Float64, 
                                  A1_value::Float64, A2_value::Float64, num_s_quark::Int;
                                  b0_direction::Symbol=:aligned)
    state = _task_cache()
    state.total_calls += 1
    
    # 构造缓存键
    key = PolarizationKey(channel, k0, k_norm, m1, m2, μ1, μ2, T, Φ, Φbar, ξ, A1_value, A2_value, num_s_quark; b0_direction)
    
    # 单次查找：命中则直接返回，避免 haskey + getindex 的双查找
    cached = get(state.entries, key, nothing)
    if cached !== nothing
        state.hits += 1
        return cached
    end

    # 缓存未命中，计算并缓存
    result = polarization_aniso(channel, k0, k_norm, m1, m2, μ1, μ2, T, Φ, Φbar, ξ, A1_value, A2_value, num_s_quark; b0_direction)
    state.entries[key] = result
    return result
end

# ----------------------------------------------------------------------------
# 缓存管理函数
# ----------------------------------------------------------------------------

"""
    reset_cache!()

清空当前 Julia Task 的极化函数缓存和统计信息。

# 使用场景
- 开始新的输运系数计算任务
- 需要重新统计命中率时（全部物理参数已包含在缓存键中）
- 内存不足需要释放缓存

# 注意
通常在单次输运系数计算的开始和结束时调用

# 示例
```julia
# 开始新的计算任务
reset_cache!()

# ... 进行输运系数计算 ...

# 结束后查看统计并清空
stats = get_cache_stats()
println("本次计算缓存命中率: \$(stats.hit_rate * 100)%")
reset_cache!()
```
"""
function reset_cache!()
    state = _existing_task_cache()
    state === nothing && return nothing
    empty!(state.entries)
    state.total_calls = 0
    state.hits = 0
    return nothing
end

"""
    get_cache_stats()

获取当前 Julia Task 的缓存统计信息。

# 返回值
返回NamedTuple，包含以下字段：
- `total_calls`: 总调用次数
- `cache_hits`: 缓存命中次数
- `cache_misses`: 缓存未命中次数
- `hit_rate`: 缓存命中率（0.0-1.0）
- `cache_size`: 当前缓存条目数

# 示例
```julia
stats = get_cache_stats()
println("总调用: \$(stats.total_calls)")
println("命中次数: \$(stats.cache_hits)")
println("未命中次数: \$(stats.cache_misses)")
println("命中率: \$(stats.hit_rate * 100)%")
println("缓存大小: \$(stats.cache_size) 条目")
```
"""
function get_cache_stats()
    state = _existing_task_cache()
    total = state === nothing ? 0 : state.total_calls
    hits = state === nothing ? 0 : state.hits
    misses = total - hits
    hit_rate = total > 0 ? hits / total : 0.0
    cache_size = state === nothing ? 0 : length(state.entries)
    
    return (
        total_calls = total,
        cache_hits = hits,
        cache_misses = misses,
        hit_rate = hit_rate,
        cache_size = cache_size
    )
end

end # module PolarizationCache
