"""
单圈积分在各向异性一阶修正下的修正项B0_correction和A_correction的计算函数
"""
module OneLoopIntegralsCorrection

export B0_correction, A_correction, A_aniso, A_aniso_ward,
    A_aniso_reduced,
    IntegrationDiagnostics

import ..GaussLegendre  # needed by IntervalQuadratureStrategies
include("../integration/IntervalQuadratureStrategies.jl")
using ForwardDiff
using ..GaussLegendre: transform_standard16, transform_standard32, gauleg, gausslegendre
using Main.PNJLQuarkDistributions_Aniso: correction_cos_theta_coefficient, distribution_aniso
using Main.PNJLQuarkDistributions: quark_distribution, antiquark_distribution
using ..OneLoopIntegrals: internal_momentum, EPS_K,
    energy_cutoff, singularity_k_positive, _cut_intervals, const_integral_term_A

@inline _primal_value(x::Float64) = x
@inline _primal_value(x::ForwardDiff.Dual) = ForwardDiff.value(x)

const B0_DIRECTION_POLICIES = (:aligned, :sphere_average)

@inline function normalize_b0_direction(direction::Symbol)::Symbol
    direction in B0_DIRECTION_POLICIES || throw(ArgumentError(
        "unknown b0_direction=$direction; expected one of $B0_DIRECTION_POLICIES"))
    return direction
end

# The sphere average is applied to the linear occupation before constructing
# the propagator. It is not an average of the squared scattering amplitude.
@inline function _real_direction_kernel(a::Float64, b::T, direction::Symbol) where {T<:Real}
    direction === :aligned && return real_integral_tool(a, b)
    if abs(a) < 1e-3 * abs(_primal_value(b))
        r2 = (a / b)^2
        return (2 / (3b)) * (1 + r2 / 3 + r2^2 / 5 + r2^3 / 7)
    end
    return log(abs((b + a) / (b - a))) / (3a)
end

@inline _imag_direction_kernel(a::Float64, b::Real, direction::Symbol) =
    direction === :aligned ? imag_integral_tool(a, b) : π / (3a)

@inline function _loop_correction(sign_,p,m,μ,T,Φ,Φbar,ξ)
    sign_===:combined && return correction_cos_theta_coefficient(:quark,p,m,μ,T,Φ,Φbar,ξ)+
        correction_cos_theta_coefficient(:antiquark,p,m,μ,T,Φ,Φbar,ξ)
    return correction_cos_theta_coefficient(sign_,p,m,μ,T,Φ,Φbar,ξ)
end

""" k>0时
对x积分所得结果的Sokhotski–Plemelj formula实部部分(柯西主值积分)
被积函数展开到一阶,与x相关的项只多了x^2
对x的积分的被积函数可以抽象为x^2/(Ax+B)
积分变量x=cosθ从-1积到1
A对应的形参名:coeff_x
B对应的形参名:denominator_const
"""
function real_integral_tool(coeff_x::Float64, denominator_const::T) where {T<:Real}
    # Integral x²/(b+a*x): avoid subtracting the two O(b/a²) terms.
    if abs(coeff_x)<1e-3*abs(_primal_value(denominator_const))
        r2=(coeff_x/denominator_const)^2
        return (2/denominator_const)*(1/3+r2*(1/5+r2*(1/7+r2/9)))
    end
    term1 = -2*denominator_const/coeff_x^2
    term2 = denominator_const^2/coeff_x^3
    log_arg = (coeff_x + denominator_const) / (coeff_x - denominator_const)
    term3 = log(abs(log_arg))
    result = term1 + term2 * term3
    return result
end

"""对x积分的虚部部分"""
function imag_integral_tool(coeff_x::Float64, denominator_const::T) where {T<:Real}
    return π *denominator_const ^ 2 / coeff_x^3
end

"""阶跃函数,确保奇点出现在积分范围内时才贡献虚部"""
@inline function heaviside_step(coeff_x::T1, denominator_const::T2, x_min::Float64, x_max::Float64) where {T1<:Real,T2<:Real}
    # 计算奇点位置
    x = -_primal_value(denominator_const) / _primal_value(coeff_x)
    return (x >= x_min && x <= x_max) ? 1.0 : 0.0
end

"""coeff_x和denominator_const的计算函数"""
@inline function compute_coefficients(λ::T, k::Float64, m::Float64, m_prime::Float64, E::Float64) where {T<:Real}
    if k>EPS_K # k>0
        denominator_const = λ^2+2*λ*E + m^2 - m_prime^2-k^2
        p = internal_momentum(E,m)
        coeff_x = 2*p*k
        return coeff_x, denominator_const
    else # k=0
        denominator_const = λ^2+m^2-m_prime^2
        coeff_E = 2*λ
        return coeff_E, denominator_const
    end
end

"""k=0 时被积函数的分子（不含分母）

返回值 f(E) = (4/3) * p(E) * correction_cos_theta_coefficient(...)
此函数仅计算分子部分，便于在外部进行奇点减法或在不同分母下复用。
"""
function real_integrand_k_zero_numer(sign_::Symbol, λ::R, m::Float64, m_prime::Float64, E::Float64,
    ξ::Float64, T::Float64, μ::Float64, Φ::Float64, Φbar::Float64) where {R<:Real}
    p = internal_momentum(E, m)
    return (4.0/3.0) * p * correction_cos_theta_coefficient(sign_, p, m, μ, T, Φ, Φbar, ξ)
end

"""k=0 时被积函数的分母

返回值 denom(E) = coeff_E * E + denominator_const
此处复用 `compute_coefficients` 的 k=0 分支以确保与其它代码一致。
"""
@inline function real_integrand_k_zero_denom(λ::T, m::Float64, m_prime::Float64, E::Float64) where {T<:Real}
    coeff_E, denominator_const = compute_coefficients(λ, 0.0, m, m_prime, E)
    return coeff_E * E + denominator_const
end

"""k=0时的积分实部被积函数（保留原名，用分子/分母组合）"""
function real_integrand_k_zero(sign_::Symbol, λ::R, m::Float64, m_prime::Float64, E::Float64,
    ξ::Float64, T::Float64, μ::Float64, Φ::Float64, Φbar::Float64) where {R<:Real}
    num = real_integrand_k_zero_numer(sign_, λ, m, m_prime, E, ξ, T, μ, Φ, Φbar)
    den = real_integrand_k_zero_denom(λ, m, m_prime, E)
    return isfinite(den) && isfinite(num) ? num / den : zero(den)
end

"""k>0时的积分实部被积函数"""
function real_integrand_k_positive(sign_::Symbol, λ::R, k::Float64, m::Float64, m_prime::Float64, E::Float64,
    ξ::Float64, T::Float64, μ::Float64, Φ::Float64, Φbar::Float64;
    b0_direction::Symbol=:aligned) where {R<:Real}
    coeff_x, denominator_const = compute_coefficients(λ, k, m, m_prime, E)
    p = internal_momentum(E,m)
    # 含各向异性修正项
    real_ = 2.0*p*_real_direction_kernel(coeff_x, denominator_const, b0_direction)*
        _loop_correction(sign_, p, m, μ, T, Φ, Φbar, ξ)
    return real_
end

"""k=0时的积分虚部函数"""
function imag_integrand_k_zero(sign_::Symbol, λ::R, m::Float64, m_prime::Float64,
    ξ::Float64, T::Float64, μ::Float64, Φ::Float64, Φbar::Float64) where {R<:Real}
    coeff_E, denominator_const = compute_coefficients(λ, 0.0, m, m_prime, 0.0)
    E_pole = -denominator_const / coeff_E
    Θ = heaviside_step(coeff_E, denominator_const, m, energy_cutoff(m))
    if Θ == 0.0
        return zero(coeff_E)
    else
        p_pole = internal_momentum(E_pole,m)
        # 含各向异性修正项
        imag_ = R(π*(4.0/3.0)*p_pole)*correction_cos_theta_coefficient(sign_, p_pole, m, μ, T, Φ, Φbar, ξ) / coeff_E
        return imag_
    end
end

"""k>0时的积分虚部被积函数"""
function imag_integrand_k_positive(sign_::Symbol, λ::R, k::Float64, m::Float64, m_prime::Float64, E::Float64,
    ξ::Float64, T::Float64, μ::Float64, Φ::Float64, Φbar::Float64;
    b0_direction::Symbol=:aligned) where {R<:Real}

    coeff_x, denominator_const = compute_coefficients(λ, k, m, m_prime, E)
    
    p = internal_momentum(E,m)
    # 含各向异性修正项
    imag_ = 2.0*p*_imag_direction_kernel(coeff_x, denominator_const, b0_direction)*
            _loop_correction(sign_, p, m, μ, T, Φ, Φbar, ξ)
    return imag_
end

function prepare_zero_correction(sign,m,mu,T,phi,bar,xi)
    scale = (energy_cutoff(m)-m)/2
    center = (energy_cutoff(m)+m)/2
    return [real_integrand_k_zero_numer(sign,0.,m,m,center+scale*t,xi,T,mu,phi,bar)
        for t in _STD_32_NODES]
end

"""k=0时的 B0分量 含各向异性修正项的积分计算"""
function tilde_B0_correction_k_zero(sign_::Symbol, λ::T, m::Float64, m_prime::Float64, μ::Float64, T0::Float64,
    Φ::Float64, Φbar::Float64, ξ::Float64, table=nothing) where {T<:Real}
    Emin = m
    Emax = energy_cutoff(m)
    # 采用奇点减法：f(E) = (4/3)*p(E)*correction(...) ，integrand = f(E) / (coeff_E*E + denominator_const)
    coeff_E = T(2) * λ
    denominator_const = λ^2 + m^2 - m_prime^2

    # 寻找奇点 E0，当 coeff_E != 0 时
    E0 = nothing
    if _primal_value(coeff_E) != 0.0
        E0_val = -_primal_value(denominator_const) / _primal_value(coeff_E)
        if isfinite(E0_val) && (E0_val >= Emin) && (E0_val <= Emax)
            E0 = E0_val
        end
    end

    # 使用已拆分的分子函数 `real_integrand_k_zero_numer` 来获取 f(E)
    # 注意：不要在此重复实现分子，直接调用模块级 helper。 

    # 使用模块内预计算的标准 32 节点并仿射映射到 [Emin, Emax]
    # 提升默认节点数到 32 以提高在奇点附近的近似精度
    scale = (Emax-Emin)/2
    center = (Emax+Emin)/2

    # 如果存在奇点，仍做奇点减法（计算 A），但不在节点处特殊替代极限值。
    # 使用 GL 节点处直接评估剩余函数 (f(E)-A)/den，节点恰好命中奇点的概率极小。
    if E0 !== nothing
        # 直接调用分子函数计算 A = f(E0)
        A = real_integrand_k_zero_numer(sign_, λ, m, m_prime, E0, ξ, T0, μ, Φ, Φbar)
        real_part = zero(T)
        @inbounds for i in eachindex(_STD_32_NODES)
            E = center + scale*_STD_32_NODES[i]
            den = coeff_E * E + denominator_const
            num = table === nothing ?
                real_integrand_k_zero_numer(sign_, λ, m, m_prime, E, ξ, T0, μ, Φ, Φbar) : table[i]
            v = num - A
            if isfinite(den) && isfinite(v)
                real_part += scale*_STD_32_WEIGHTS[i] * (v / den)
            end
        end
        # 将常数项 A 的主值积分解析部分加回：
        # PV ∫_Emin^Emax A / (coeff_E * E + denominator_const) dE = A/coeff_E * ln|coeff_E*E + denominator_const| |_Emin^Emax
        if _primal_value(coeff_E) != 0.0
            real_part += A/coeff_E * (log(abs(coeff_E * Emax + denominator_const)) - log(abs(coeff_E * Emin + denominator_const)))
        end
        imag_part = imag_integrand_k_zero(sign_, λ, m, m_prime,
            ξ, T0, μ, Φ, Φbar)
        return real_part, imag_part
    else
        # 无奇点或 coeff_E == 0：直接用 GL 对原始实部被积函数求积
        real_part = zero(T)
        @inbounds for i in eachindex(_STD_32_NODES)
            E = center + scale*_STD_32_NODES[i]
            v = table === nothing ?
                real_integrand_k_zero(sign_, λ, m, m_prime, E, ξ, T0, μ, Φ, Φbar) :
                table[i] / (coeff_E*E + denominator_const)
            if isfinite(v)
                real_part += scale*_STD_32_WEIGHTS[i] * v
            end
        end
        imag_part = imag_integrand_k_zero(sign_, λ, m, m_prime,
            ξ, T0, μ, Φ, Φbar)
        return real_part , imag_part
    end
end

# ============================================================================
# 辅助函数：根查找与区间构建
# ============================================================================
"""解析求解 A±B=0 的根

方程推导：
  A = 2*k*sqrt(E² - m²)
  B = λ² + 2λE + m² - m'² - k²
  
  A ± B = 0 两边平方后化简为二次方程：
  (k² - λ²)E² - λCE - (k²m² + C²/4) = 0
  其中 C = λ² + m² - m'² - k²

返回在 [Emin, Emax] 范围内的有效根。
"""
@inline function _ab_roots(λ, k, m, mp, emin, emax)
    w=_primal_value(λ); c0=w*w + m*m - mp*mp - k*k
    a=k*k-w*w; b=-w*c0; c=-(k*k*m*m+c0*c0/4)
    valid(e)=emin<=e<=emax && min(abs(c0+2w*e-2k*sqrt(max(0.,e*e-m*m))),
        abs(c0+2w*e+2k*sqrt(max(0.,e*e-m*m)))) < 1e-10
    if abs(a)<1e-14
        abs(b)<1e-14 && return (NaN,NaN)
        e=-c/b
        return (valid(e) ? e : NaN, NaN)
    end
    d=b*b-4a*c
    d<0 && return (NaN,NaN)
    r=sqrt(d); x,y=minmax((-b-r)/(2a),(-b+r)/(2a))
    if valid(x)
        return (x, y!=x && valid(y) ? y : NaN)
    end
    return (valid(y) ? y : NaN,NaN)
end

function find_roots_AB(λ,k,m,mp,emin,emax)
    return Float64[e for e in _ab_roots(λ,k,m,mp,emin,emax) if isfinite(e)]
end

"""根据根位置构建分割区间"""
function build_intervals_from_roots(roots::Vector{Float64}, Emin::Float64, Emax::Float64)
    δ = max(1e-10, 1e-8*(Emax-Emin))
    endpoints = [Emin]
    for r in roots
        push!(endpoints, r-δ)
        push!(endpoints, r+δ)
    end
    push!(endpoints, Emax)
    
    pairs = Tuple{Float64,Float64}[]
    for i in 1:2:length(endpoints)-1
        a, b = endpoints[i], endpoints[i+1]
        if b > a + 1e-16
            push!(pairs, (a, b))
        end
    end
    return pairs
end

# ============================================================================
# k>0 时的 B0 分量积分计算（增强版）
# ============================================================================
"""k>0时的 B0分量 含各向异性修正项的积分计算

参数:
- sign_: 符号类型 (:quark 或 :antiquark)
- λ, k, m, m_prime: 物理参数
- μ, T, Φ, Φbar, ξ: 热力学参数
- diagnostics: 是否返回诊断信息 (默认 false)

返回:
- (real_part, imag_part) 或 (real_part, imag_part, diagnostics)
"""
function tilde_B0_correction_k_positive(sign_::Symbol, λ::T, k::Float64, m::Float64, m_prime::Float64, μ::Float64, T0::Float64,
    Φ::Float64, Φbar::Float64, ξ::Float64;
    diagnostics::Bool=false, b0_direction::Symbol=:aligned) where {T<:Real}

    normalize_b0_direction(b0_direction)
    
    t_start = diagnostics ? time_ns() : UInt64(0)
    Emin = m
    Emax = energy_cutoff(m)

    # 被积函数闭包
    integrand_real(E) = real_integrand_k_positive(sign_, λ, k, m, m_prime, E, ξ, T0, μ, Φ, Φbar; b0_direction)
    integrand_imag(E) = imag_integrand_k_positive(sign_, λ, k, m, m_prime, E, ξ, T0, μ, Φ, Φbar; b0_direction)

    # 获取虚部积分区间
    intervals_imag, _ = _cut_intervals(λ, k, m, m_prime, Emin, Emax)
    
    # 固定 hybrid：根据 A±B=0 的根分段，并按奇点位置选择映射
    real_part = 0.0
    # 查找 A±B=0 的根并构造分段
    # Two roots give at most three regular integration intervals. Preserve the
    # historical hole and endpoint mappings, and materialize vectors only for
    # callers requesting the diagnostics.
    x,y=_ab_roots(λ,k,m,m_prime,Emin,Emax)
    δ=max(1e-10,1e-8*(Emax-Emin))
    has_x=isfinite(x); has_y=isfinite(y)
    spans=((Emin,has_x ? x-δ : Emax),
           (has_x ? x+δ : Emax,has_y ? y-δ : Emax),
           (has_y ? y+δ : Emax,Emax))
    n_intervals=count(ab->ab[2]>ab[1]+1e-16,spans)
    idx=0
    for (a,b) in spans
        b>a+1e-16 || continue
        idx+=1
        mode=!has_x ? SING_NONE : n_intervals==1 ? SING_BOTH :
             idx==1 ? SING_RIGHT : idx==n_intervals ? SING_LEFT : SING_BOTH
        real_part+=integrate_hybrid_interval(integrand_real,a,b,mode;
            n=(!has_x || mode==SING_LEFT) ? 16 : 32)
    end

    # 计算虚部（使用标准 16 节点 GL，无分配）
    imag_part = zero(T)
    if !isempty(intervals_imag)
        for (E1, E2) in intervals_imag
            half = (E2 - E1) / 2
            center = (E1 + E2) / 2
            @inbounds @simd for i in eachindex(_STD_16_NODES)
                energy = center + half * _STD_16_NODES[i]
                w = _STD_16_WEIGHTS[i] * half
                v = integrand_imag(energy)
                if isfinite(v)
                    imag_part += w * v
                end
            end
        end
        imag_part *= sign(λ)
    end
    
    if diagnostics
        t_elapsed = (time_ns() - t_start) * 1e-6
        roots=Float64[e for e in (x,y) if isfinite(e)]
        intervals_real=build_intervals_from_roots(roots,Emin,Emax)
        diag = IntegrationDiagnostics(
            STRATEGY_HYBRID, length(roots), roots,
            length(intervals_real), intervals_real,
            real_part, imag_part, t_elapsed
        )
        return real_part, imag_part, diag
    else
        return real_part, imag_part
    end
end

"""含各向异性修正项的 B0分量 积分计算"""
function tilde_B0_correction(sign_::Symbol, λ::T, k::Float64, m::Float64, m_prime::Float64, μ::Float64, T0::Float64,
    Φ::Float64, Φbar::Float64, ξ::Float64; b0_direction::Symbol=:aligned, table=nothing) where {T<:Real}
    if k > EPS_K
        return tilde_B0_correction_k_positive(sign_, λ, k, m, m_prime, μ, T0,
            Φ, Φbar, ξ; b0_direction)
    else
        return tilde_B0_correction_k_zero(sign_, λ, m, m_prime, μ, T0,
            Φ, Φbar, ξ, table)
    end
end

"""
    B0_correction(λ, k, m1, m2, μ1, μ2, T, Φ, Φbar, ξ)
动量各向异性下B0的一阶修正
"""
function B0_correction(λ::T, k::Float64, m1::Float64, m2::Float64, μ1::Float64, μ2::Float64, T0::Float64,
    Φ::Float64, Φbar::Float64, ξ::Float64; b0_direction::Symbol=:aligned, _tables=ntuple(_ -> nothing,4)) where {T<:Real}

    normalize_b0_direction(b0_direction)

    term1 = tilde_B0_correction(:quark, -λ, k, m1, m2, μ1, T0, Φ, Φbar, ξ; b0_direction, table=_tables[1])
    term2 = tilde_B0_correction(:antiquark, λ, k, m1, m2, μ1, T0, Φ, Φbar, ξ; b0_direction, table=_tables[2])
    term3 = tilde_B0_correction(:quark, λ, k, m2, m1, μ2, T0, Φ, Φbar, ξ; b0_direction, table=_tables[3])
    term4 = tilde_B0_correction(:antiquark, -λ, k, m2, m1, μ2, T0, Φ, Φbar, ξ; b0_direction, table=_tables[4])

    # 注意：B0 的 pm=-1(antiquark) 分支语义是 NJL 中的f(-E-μ)=1-f(E+μ)
    # 这里f(E+μ)是NJL中反粒子的分布函数，为避免 PNJL 分布在负能量下的数值溢出，
    # 实现上采将严格恒等式变换后的NJL形式转换到PNJL的分布函数f^-(E,μ)上计算：
    # 一阶各向异性修正只取 δf（对 ξ 的线性项），常数 1 无修正：
    #   δ f(−E-μ) = δ(1 − f^−(E, μ)) = − δ f^−(E, μ)
    # 因此在最终组合 B0 = B0^+(...) − B0^−(...) + ... 中，对应 term2/term4 出现“负负得正”。
    real_part = term1[1] + term2[1] + term3[1] + term4[1]
    imag_part = term1[2] + term2[2] + term3[2] + term4[2]
    return real_part, imag_part
end

# -------------------------------------
"""
    A_aniso_ward(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p, nodes_cos, weights_cos)

Use Eξ in the thermal denominator, matching the mass derivative of the RS
variational potential. The vacuum term retains the ordinary dispersion and
the NJL cutoff. This restores the static soft-pion relation; B0 still uses
ordinary on-shell dispersion.
"""
function A_aniso_ward(m::Float64, μ::Float64, T::Float64, Φ::Float64, Φbar::Float64,
    ξ::Float64, nodes_p::AbstractVector, weights_p::AbstractVector,
    nodes_cos::AbstractVector, weights_cos::AbstractVector)
    isfinite(ξ) && ξ > -1 || throw(ArgumentError("Ward-matched A requires finite xi > -1"))
    length(nodes_p) == length(weights_p) && length(nodes_cos) == length(weights_cos) ||
        throw(ArgumentError("Ward-matched A requires paired quadrature nodes and weights"))
    isfinite(T) && T > 0 && isfinite(m) && m > 0 ||
        throw(ArgumentError("Ward-matched A requires positive finite mass and temperature"))
    integral = 0.0
    @inbounds for j in eachindex(nodes_cos, weights_cos), i in eachindex(nodes_p, weights_p)
        p, x = nodes_p[i], nodes_cos[j]
        energy = sqrt(m*m + p*p*(1 + ξ*x*x))
        occupations = distribution_aniso(:quark, p, m, μ, T, Φ, Φbar, ξ, x) +
            distribution_aniso(:antiquark, p, m, μ, T, Φ, Φbar, ξ, x)
        integral += weights_p[i]*weights_cos[j]*p*p*occupations/energy
    end
    return 2integral - 4const_integral_term_A(m)
end

"""
    A_correction(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p)
计算单线积分函数A对ξ的一阶修正项(需要加上各向同性项才能进行后续计算，即零阶项),需要传入预生成的动量的积分节点与权重
可以使用 GaussLegendre 模块中的 DEFAULT_MOMENTUM_NODES, DEFAULT_MOMENTUM_WEIGHTS (积分上限 10.0 fm⁻¹)
"""
function A_correction(m::Float64, μ::Float64, T::Float64, Φ::Float64, Φbar::Float64,
    ξ::Float64, nodes_p::Vector{Float64}, weights_p::Vector{Float64})
    integral = 0.0
    @inbounds for i in eachindex(nodes_p)
        node_p = nodes_p[i]
        weight_p = weights_p[i]
        E = sqrt(node_p^2 + m^2)
        quark_correction = correction_cos_theta_coefficient(:quark, node_p, m, μ, T, Φ, Φbar, ξ)
        antiquark_correction = correction_cos_theta_coefficient(:antiquark, node_p, m, μ, T, Φ, Φbar, ξ)
        integral += weight_p * node_p^2 / E * (quark_correction + antiquark_correction)
    end
    return 4.0 * integral / 3.0
end

"""
    A_aniso(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p, nodes_cosθ, weights_cosθ)
计算单线积分函数A在动量各向异性下的完整形式,需要传入预生成的动量和角度的积分节点与权重
可以使用 GaussLegendre 模块中的常量：
- DEFAULT_MOMENTUM_NODES, DEFAULT_MOMENTUM_WEIGHTS (p ∈ [0, 10] fm⁻¹)
- DEFAULT_COSΘ_NODES, DEFAULT_COSΘ_WEIGHTS (cosθ ∈ [-1, 1])
"""
function A_aniso(m::Float64, μ::Float64, T::Float64, Φ::Float64, Φbar::Float64,
    ξ::Float64, nodes_p::Vector{Float64}, weights_p::Vector{Float64},
    nodes_cosθ::Vector{Float64}, weights_cosθ::Vector{Float64})
    # 只计算分布函数的积分部分，常数项单独处理
    integral = 0.0
    @inbounds @simd for i in eachindex(nodes_p)
        node_p = nodes_p[i]
        weight_p = weights_p[i]
        # 对角度进行积分
        angle_integral_quark = 0.0
        angle_integral_antiquark = 0.0
        E = sqrt(node_p^2 + m^2)  # 使用各向同性能量作为分母
        @inbounds @simd for j in eachindex(nodes_cosθ)
            cosθ = nodes_cosθ[j]
            weight_cosθ = weights_cosθ[j]
            dist_quark = distribution_aniso(:quark, node_p, m, μ, T, Φ, Φbar, ξ, cosθ)
            dist_antiquark = distribution_aniso(:antiquark, node_p, m, μ, T, Φ, Φbar, ξ, cosθ)
            angle_integral_quark += weight_cosθ * node_p^2 / E * dist_quark
            angle_integral_antiquark += weight_cosθ * node_p^2 / E * dist_antiquark
        end
        integral += weight_p * (angle_integral_quark + angle_integral_antiquark)
    end
    # 分布函数项：angle integration给出因子2（cosθ权重和），φ积分贡献2π→归一化为2，总共4
    # 常数项：无角度依赖，需要完整4π因子
    return 2.0 * integral - 4.0 * const_integral_term_A(m)
end

@inline function _a_reduced_ratio_atan(z::Float64)
    return z == 0.0 ? 1.0 : atan(z) / z
end

@inline function _a_reduced_ratio_asinh(z::Float64)
    return z == 0.0 ? 1.0 : asinh(z) / z
end

"""
    _a_reduced_radial_weight(q, m, ξ, u=1)

Analytic integral of the transformed angular measure over `[-u, u]`.
The ordinary on-shell denominator is retained.  The negative-`ξ` branch is
written with `asinh` so that the argument does not round to one as `ξ → -1`.
"""
@inline function _a_reduced_radial_weight(q::Float64, m::Float64, ξ::Float64, u::Float64=1.0)
    q >= 0.0 && m >= 0.0 || throw(ArgumentError("q and m must be nonnegative"))
    0.0 <= u <= 1.0 || throw(ArgumentError("u must lie in [0, 1]"))
    (q == 0.0 || u == 0.0) && return 0.0

    if ξ == 0.0
        return 2.0 * q^2 * u / hypot(q, m)
    elseif ξ > 0.0
        a = 1.0 + ξ * u^2
        d = hypot(q, m * sqrt(a))
        z = q * sqrt(ξ) * u / d
        return 2.0 * q^2 * u / d * _a_reduced_ratio_atan(z)
    else
        a = 1.0 + ξ * u^2
        # This is algebraically equivalent to the atanh form with
        # q*sqrt(-ξ)*u/sqrt(q^2 + m^2*a), but remains stable near ξ=-1.
        d = hypot(q, m) * sqrt(a)
        z = q * sqrt(-ξ) * u / d
        return 2.0 * q^2 * u / d * _a_reduced_ratio_asinh(z)
    end
end

@inline function _a_reduced_thermal_sum(q::Float64, m::Float64, μ::Float64,
    T::Float64, Φ::Float64, Φbar::Float64)
    E = hypot(q, m)
    return quark_distribution(E, μ, T, Φ, Φbar) +
        antiquark_distribution(E, μ, T, Φ, Φbar)
end

function _validate_a_reduced_inputs(m::Float64, μ::Float64, T::Float64,
    Φ::Float64, Φbar::Float64, ξ::Float64, p_max::Float64,
    radial_nodes::Int, semi_infinite_scale::Float64)
    all(isfinite, (m, μ, T, Φ, Φbar, ξ)) ||
        throw(ArgumentError("A_aniso_reduced inputs must be finite"))
    m >= 0.0 || throw(ArgumentError("m must be nonnegative"))
    T > 0.0 || throw(ArgumentError("T must be positive"))
    ξ > -1.0 || throw(ArgumentError("ξ must be finite and greater than -1"))
    (isfinite(p_max) && p_max > 0.0) || p_max == Inf ||
        throw(ArgumentError("p_max must be positive and finite, or Inf"))
    radial_nodes > 0 || throw(ArgumentError("radial_nodes must be positive"))
    isfinite(semi_infinite_scale) && semi_infinite_scale > 0.0 ||
        throw(ArgumentError("semi_infinite_scale must be positive and finite"))
    return nothing
end

function _a_reduced_thermal_finite(m::Float64, μ::Float64, T::Float64,
    Φ::Float64, Φbar::Float64, ξ::Float64, p_max::Float64, n::Int)
    edge = sqrt(1.0 + ξ)
    q_break = p_max * min(1.0, edge)
    q_max = p_max * max(1.0, edge)
    q, w = gauleg(0.0, q_break, n)
    total = 0.0
    @inbounds @simd for i in eachindex(q, w)
        total += w[i] * _a_reduced_radial_weight(q[i], m, ξ) *
            _a_reduced_thermal_sum(q[i], m, μ, T, Φ, Φbar)
    end
    q_max == q_break && return 2.0 * total

    # The finite spherical p cutoff produces a square-root angular endpoint.
    # A squared variable removes that endpoint from the radial quadrature.
    t, wt = gauleg(0.0, 1.0, n)
    width = q_max - q_break
    @inbounds for i in eachindex(t, wt)
        qi = ξ > 0.0 ? q_break + width * t[i]^2 : q_max - width * t[i]^2
        u2 = ξ > 0.0 ? ((qi / p_max)^2 - 1.0) / ξ :
            (1.0 - (qi / p_max)^2) / (-ξ)
        -64eps() <= u2 <= 1.0 + 64eps() ||
            throw(ArgumentError("transformed finite-cutoff angular domain is invalid"))
        u = sqrt(clamp(u2, 0.0, 1.0))
        angular_weight = ξ > 0.0 ?
            _a_reduced_radial_weight(qi, m, ξ) - _a_reduced_radial_weight(qi, m, ξ, u) :
            _a_reduced_radial_weight(qi, m, ξ, u)
        total += wt[i] * (2.0 * width * t[i]) * angular_weight *
            _a_reduced_thermal_sum(qi, m, μ, T, Φ, Φbar)
    end
    return 2.0 * total
end

function _a_reduced_thermal_semi_infinite(m::Float64, μ::Float64, T::Float64,
    Φ::Float64, Φbar::Float64, ξ::Float64, n::Int, scale::Float64)
    x, w = gauleg(0.0, 1.0, n)
    total = 0.0
    @inbounds @simd for i in eachindex(x, w)
        denominator = 1.0 - x[i]
        q = scale * x[i] / denominator
        q_weight = scale * w[i] / denominator^2
        total += q_weight * _a_reduced_radial_weight(q, m, ξ) *
            _a_reduced_thermal_sum(q, m, μ, T, Φ, Φbar)
    end
    return 2.0 * total
end

"""
    A_aniso_reduced(m, μ, T, Φ, Φbar, ξ; p_max=20.0,
                    radial_nodes=16, semi_infinite_scale=5.0)

Optional one-dimensional angular-reduction implementation of the full RS
single-line integral.  It keeps the ordinary on-shell denominator and the
existing vacuum cutoff.  A finite `p_max` is interpreted as the original
spherical cutoff; `p_max=Inf` selects the semi-infinite thermal mapping.

This is an opt-in internal algorithm.  The production default remains
`A_aniso`, which uses the existing two-dimensional quadrature.
"""
function A_aniso_reduced(m::Float64, μ::Float64, T::Float64, Φ::Float64,
    Φbar::Float64, ξ::Float64; p_max::Float64=20.0, radial_nodes::Int=16,
    semi_infinite_scale::Float64=5.0)
    _validate_a_reduced_inputs(m, μ, T, Φ, Φbar, ξ, p_max,
        radial_nodes, semi_infinite_scale)
    thermal = isinf(p_max) ?
        _a_reduced_thermal_semi_infinite(m, μ, T, Φ, Φbar, ξ,
            radial_nodes, semi_infinite_scale) :
        _a_reduced_thermal_finite(m, μ, T, Φ, Φbar, ξ, p_max, radial_nodes)
    result = thermal - 4.0 * const_integral_term_A(m)
    isfinite(result) || throw(ArgumentError("A_aniso_reduced result is not finite"))
    return result
end
end # module OneLoopIntegralsCorrection
