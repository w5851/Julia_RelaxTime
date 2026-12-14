"""
    TrhoScan

T-ρ 参数空间扫描模块（使用新求解器架构）。

## 功能
- 在 (T, ρ, ξ) 参数空间进行网格扫描
- 支持断点续扫（resume）
- 连续性跟踪初值策略
- 自适应密度网格

## 使用示例
```julia
using PNJL.TrhoScan

# 基本扫描
result = run_trho_scan()

# 自定义参数
result = run_trho_scan(
    T_values = 50.0:10.0:200.0,
    rho_values = 0.0:0.1:3.0,
    xi_values = [0.0],
    output_path = "my_scan.csv"
)
```
"""
module TrhoScan

import ..Models
using Printf
using StaticArrays
using Statistics

# 导入新架构模块
using Main.Constants_PNJL: ħc_MeV_fm
using ..Models: FixedRho, FixedAsymmetricRho, ConstraintMode, SolverResult
using ..Models: SolverWorkTelemetry
using ..Models: build_seed_pool, solve_weighted_block_fallback
using ..Models: coerce_solver_result, create_model, build_problem_spec, solve_constraint
using ..Models: model_rho
using ..Models: PNJLIntegrals
using ..SeedStrategies: SeedStrategy, DefaultSeed, MultiSeed, HybridContinuitySeed
using ..SeedStrategies: get_seed, update!, extend_seed
using ..SeedStrategies: get_all_seeds
using ..SeedStrategies: HADRON_SEED_5, QUARK_SEED_5, MEDIUM_SEED_5, HIGH_DENSITY_SEED_5
using ..SeedStrategies: HADRON_SEED_8, MEDIUM_SEED_8, HIGH_DENSITY_SEED_8
using ..Models: solve
using ..ScanCommon
using ..ScanConfig: TrhoScanConfig, scan_kwargs
using ..ScanResultFinalize: finalize_solver_result, promote_near_converged, is_success, refine_near_converged
using ..ScanResultFinalize: scan_acceptance_diagnostics

export run_trho_scan, DEFAULT_T_VALUES, DEFAULT_RHO_VALUES, DEFAULT_OUTPUT_PATH
export build_default_rho_grid

# ============================================================================
# 默认配置
# ============================================================================

const DEFAULT_T_VALUES = collect(50.0:10.0:200.0)

"""构建默认密度网格（多分辨率）"""
function build_default_rho_grid(;
    rho_max::Float64=3.0,
    coarse_step::Float64=0.05,
    medium_switch::Float64=1.0,
    medium_step::Float64=0.02,
    fine_switch::Float64=0.3,
    fine_step::Float64=0.01,
    ultra_fine_switch::Float64=0.15,
    ultra_fine_step::Float64=0.005
)
    rho_max > 0 || error("rho_max must be positive")
    values = Float64[]
    
    # 粗网格
    append!(values, collect(0.0:coarse_step:rho_max))
    # 中等网格
    append!(values, collect(0.0:medium_step:medium_switch))
    # 细网格
    append!(values, collect(0.0:fine_step:fine_switch))
    # 超细网格
    append!(values, collect(0.0:ultra_fine_step:ultra_fine_switch))
    
    unique_vals = unique(round.(values; digits=6))
    sort!(unique_vals)
    return unique_vals
end

const DEFAULT_RHO_VALUES = build_default_rho_grid()
const DEFAULT_OUTPUT_PATH = normpath(joinpath(@__DIR__, "..", "..", "..", "data", "outputs", "results", "pnjl", "scan", "trho", "trho_scan.csv"))
const SEED_KEY_DIGITS = 6
const ACCEPTABLE_RESIDUAL = 1e-4

const LEGACY_HEADER = join((
    "T_MeV",
    "rho",
    "xi",
    "mu_u_MeV",
    "mu_d_MeV",
    "mu_s_MeV",
    "mu_avg_MeV",
    "mu_B_MeV",
    "mu_Q_MeV",
    "mu_S_MeV",
    "pressure_fm4",
    "entropy_fm3",
    "energy_fm4",
    "rho_u_fm3",
    "rho_d_fm3",
    "rho_s_fm3",
    "phi_u",
    "phi_d",
    "phi_s",
    "Phi1",
    "Phi2",
    "M_u_MeV",
    "M_d_MeV",
    "M_s_MeV",
    "iterations",
    "residual_norm",
    "converged",
    "message",
), ",")
const HEADER = LEGACY_HEADER * "," * join(ScanCommon.CONVERGENCE_COLUMNS, ',')

@inline function _validate_real_vector(name::Symbol, values)
    values isa AbstractVector{<:Real} || throw(ArgumentError("$(name) must be AbstractVector{<:Real}, got $(typeof(values))"))
    isempty(values) && throw(ArgumentError("$(name) must not be empty"))
    for (i, v) in pairs(values)
        isfinite(Float64(v)) || throw(ArgumentError("$(name)[$(i)] must be finite Real, got $(v)"))
    end
    return nothing
end

@inline function _validate_trho_scan_inputs(T_values, rho_values, xi_values,
                                            seed_policy::Symbol, constraint_mode::Symbol,
                                            solver_backend::Symbol, model_kind::Symbol)
    _validate_real_vector(:T_values, T_values)
    _validate_real_vector(:rho_values, rho_values)
    _validate_real_vector(:xi_values, xi_values)

    (seed_policy === :hybrid_continuity || seed_policy === :candidates) ||
        throw(ArgumentError("seed_policy must be :hybrid_continuity or :candidates, got $(seed_policy)"))
    (constraint_mode === :fixed_rho || constraint_mode === :fixed_asymmetric_rho) ||
        throw(ArgumentError("constraint_mode must be :fixed_rho or :fixed_asymmetric_rho, got $(constraint_mode)"))
    (solver_backend === :models || solver_backend === :auto) ||
        throw(ArgumentError("solver_backend must be :models or :auto (legacy backend removed), got $(solver_backend)"))

    if model_kind in ScanCommon.PARAMETERIZED_MODEL_KIND_ALIASES
        throw(ArgumentError("model_kind=:pnjl_aniso is not supported; use model_kind=:PNJL with profile/xi parameterization"))
    end

    model_kind === :PNJLMagnetic && throw(ArgumentError(
        "TrhoScan does not implement magnetic FixedRho equilibrium; magnetic FixedRho and phase routes are intentionally unsupported",
    ))

    model_kind in ScanCommon.SUPPORTED_SCAN_MODEL_KINDS ||
        throw(ArgumentError("model_kind must be one of $(ScanCommon.SUPPORTED_SCAN_MODEL_KINDS), got $(model_kind)"))

    return nothing
end

@inline function _validate_semantic_mode(semantic_mode::Symbol)
    (semantic_mode === :ground_state || semantic_mode === :constrained_manifold) ||
        throw(ArgumentError("semantic_mode must be :ground_state or :constrained_manifold, got $(semantic_mode)"))
    return nothing
end

@inline function _validate_auto_pnjl_backend(auto_pnjl_backend::Symbol)
    (auto_pnjl_backend === :models || auto_pnjl_backend === :legacy) ||
        throw(ArgumentError("auto_pnjl_backend must be :models or :legacy, got $(auto_pnjl_backend)"))
    return nothing
end

@inline function _effective_solver_backend(solver_backend::Symbol, model_kind::Symbol; auto_pnjl_backend::Symbol=:models)::Symbol
    if solver_backend !== :auto
        return solver_backend
    end
    if model_kind === :PNJL
        return auto_pnjl_backend
    end
    return :models
end

# ============================================================================
# 主扫描函数
# ============================================================================

"""
    run_trho_scan(; kwargs...) -> NamedTuple

执行 T-ρ 参数空间扫描。

# 关键字参数
- `T_values`: 温度值列表 (MeV)，默认 50:10:200
- `rho_values`: 归一化密度值列表 (ρ/ρ₀)，默认多分辨率网格
- `xi_values`: 各向异性参数列表，默认 [0.0]
- `output_path`: 输出文件路径
- `overwrite`: 是否覆盖已有文件，默认 false
- `resume`: 是否断点续扫，默认 true
- `reverse_rho`: 是否反向扫描 ρ（从大到小），默认 true
  - 反向扫描可避免 ρ=0 奇异点导致的连续性跟踪失败
- `seed_policy`: 初值策略模式，默认 `:hybrid_continuity`
    - `:hybrid_continuity`：连续性优先（无历史解时使用策略内 fallback seed；仅 `fixed_asymmetric_rho`）
    - `:candidates`：使用旧的候选初值链路
- `hybrid_weighted_fallback`: 是否在 `hybrid` 失败后启用 weighted-block 兜底（默认 false）
- `hybrid_weighted_max_seed_candidates`: weighted fallback 最多尝试的 seed 数（默认 3）
- `p_num`, `t_num`: 积分节点数
- `progress_cb`: 进度回调函数 `(point, result) -> nothing`

# 返回
NamedTuple 包含：
- `total`: 总点数
- `success`: 成功点数
- `failure`: 失败点数
- `skipped`: 跳过点数
- `output`: 输出文件路径
"""
function run_trho_scan(;
    T_values=DEFAULT_T_VALUES,
    rho_values=DEFAULT_RHO_VALUES,
    xi_values=[0.0],
    output_path::AbstractString=DEFAULT_OUTPUT_PATH,
    overwrite::Bool=false,
    resume::Bool=true,
    reverse_rho::Bool=true,
    seed_policy::Symbol=:hybrid_continuity,
    continuation::Symbol=:auto,
    palc_options::NamedTuple=(;),
    reuse_temperature_anchor::Union{Nothing,Bool}=nothing,
    hybrid_weighted_fallback::Bool=false,
    hybrid_weighted_max_seed_candidates::Int=3,
    constraint_mode::Symbol=:fixed_rho,
    asym_ud_ratio_target::Float64=0.876,
    asym_s_target::Float64=0.0,
    solver_backend::Symbol=:auto,
    auto_pnjl_backend::Symbol=:models,
    semantic_mode::Symbol=:ground_state,
    selector::Union{Nothing, Function}=nothing,
    model_kind::Symbol=:PNJL,
    p_num::Int=24,
    t_num::Int=8,
    progress_cb::Union{Nothing, Function}=nothing,
    stop_requested::Union{Nothing, Function}=nothing,
    diagnostic_level::Symbol=:none,
    thermo_quadrature_policy::Symbol=:tensor_gauss,
    thermo_quadrature_rtol::Float64=1e-8,
    thermo_quadrature_atol::Float64=1e-10,
    thermo_quadrature_maxevals::Int=10^7,
    work_telemetry::Union{Nothing, SolverWorkTelemetry}=nothing,
    path_diagnostics_cb::Union{Nothing, Function}=nothing,
    nlsolve_kwargs...
)
    _validate_trho_scan_inputs(T_values, rho_values, xi_values, seed_policy, constraint_mode, solver_backend, model_kind)
    _validate_semantic_mode(semantic_mode)
    _validate_auto_pnjl_backend(auto_pnjl_backend)
    reuse_temperature_anchor = something(reuse_temperature_anchor, constraint_mode === :fixed_rho)
    continuation_mode = Models.resolve_scan_continuation(continuation, model_kind,
        thermo_quadrature_policy, semantic_mode, selector, length(rho_values);
        constraint_mode, controls_supported=Models._scan_path_controls_supported(nlsolve_kwargs) &&
            _effective_solver_backend(solver_backend, model_kind; auto_pnjl_backend) === :models)
    model_kind === :PNJL && foreach(PNJLIntegrals.validate_rs_anisotropy, xi_values)
    PNJLIntegrals.validate_thermal_quadrature_policy(thermo_quadrature_policy)
    thermo_quadrature_policy === :rs_finite_c2 && model_kind !== :PNJL &&
        throw(ArgumentError("rs_finite_c2 requires the scalar PNJL model"))
    if thermo_quadrature_policy === :rs_reduced_adaptive
        model_kind === :PNJL || throw(ArgumentError(
            "rs_reduced_adaptive thermal quadrature is supported only for model_kind=:PNJL",
        ))
        constraint_mode === :fixed_rho || throw(ArgumentError(
            "rs_reduced_adaptive thermal quadrature currently supports constraint_mode=:fixed_rho only",
        ))
    end
    PNJLIntegrals.validate_thermal_quadrature_controls(
        thermo_quadrature_rtol,
        thermo_quadrature_atol,
        thermo_quadrature_maxevals,
    )
    solver_kwargs = (
        thermo_quadrature_policy=thermo_quadrature_policy,
        thermo_quadrature_rtol=thermo_quadrature_rtol,
        thermo_quadrature_atol=thermo_quadrature_atol,
        thermo_quadrature_maxevals=thermo_quadrature_maxevals,
        work_telemetry=work_telemetry,
        nlsolve_kwargs...,
    )

    Models._check_scan_stop(stop_requested)
    mkpath(dirname(output_path))
    exact_xi = thermo_quadrature_policy === :rs_finite_c2
    rule_record = ScanCommon.finite_rule_record(output_path, model_kind, thermo_quadrature_policy,
        p_num, t_num; overwrite)
    completed = (resume && !overwrite && isfile(output_path)) ? ScanCommon.load_completed_keys3(output_path; digits=6, exact_xi=exact_xi) : Set{NTuple{3, Float64}}()
    io_mode = (overwrite || !isfile(output_path)) ? "w" : "a"
    io_mode == "a" && ScanCommon.ensure_convergence_header!(output_path, LEGACY_HEADER, HEADER)

    stats = Dict(
        :total => 0,
        :success => 0,
        :failure => 0,
        :skipped => 0,
        :weighted_plugin_rescued => 0,
    )
    
    # 旧候选链路连续性缓存（按 T, xi 分组）
    continuation_seeds = Dict{Tuple{Float64, Float64}, Vector{Float64}}()
    # 新混合策略跟踪器（按 T, xi 分组）
    hybrid_trackers = Dict{Tuple{Float64, Float64}, HybridContinuitySeed}()
    
    # 根据 reverse_rho 决定扫描顺序
    rho_scan_order = reverse_rho ? reverse(collect(rho_values)) : collect(rho_values)

    open(output_path, io_mode) do io
        isnothing(rule_record) || write(rule_record.tag, rule_record.key * "\n")
        if io_mode == "w"
            println(io, HEADER)
        end

        previous_path = nothing
        for xi in xi_values, T in T_values
            Models._check_scan_stop(stop_requested)
            # 每个新温度重置连续性种子
            seed_key = _seed_continuation_key(T, xi)
            delete!(continuation_seeds, seed_key)
            if seed_policy === :hybrid_continuity
                delete!(hybrid_trackers, seed_key)
                hybrid_trackers[seed_key] = HybridContinuitySeed()
            end
            
            path = continuation_mode === :legacy ? nothing : constraint_mode === :fixed_asymmetric_rho ?
                Models.FixedAsymmetricRhoPath(T / ħc_MeV_fm, rho_scan_order;
                    ud_ratio_target=asym_ud_ratio_target, s_target=asym_s_target, xi, p_num, t_num) :
                Models.FixedRhoPath(T / ħc_MeV_fm, rho_scan_order; xi, p_num, t_num)
            path_results = nothing
            single_previous = nothing
            if continuation_mode in (:palc,:natural) && any(rho -> !(ScanCommon.key3(T, rho, xi; digits=6, exact_xi=exact_xi) in completed), rho_scan_order)
                path_result = Models.solve_path(create_model(model_kind), path;
                    anchor_strategy=reuse_temperature_anchor && model_kind === :PNJL ?
                        Models._reusable_endpoint_anchor(previous_path, path) : nothing,
                    continuation_strategy=continuation_mode === :palc ?
                        Models.PALCContinuation(; palc_options...) : Models.NaturalContinuation(),
                    (continuation_mode === :natural ? (;recovery_strategy=Models.PALCContinuation(;palc_options...)) : (;))...,
                    stop_requested, solver_kwargs...)
                path_results = Models.selected_path_results(create_model(model_kind), path_result; stop_requested, solver_kwargs...)
                path_diagnostics_cb === nothing || path_diagnostics_cb((; T, xi), path_result)
                previous_path = path_result
            end

            for (rho_index, rho) in enumerate(rho_scan_order)
            Models._check_scan_stop(stop_requested)
            stats[:total] += 1
            key = ScanCommon.key3(T, rho, xi; digits=6, exact_xi=exact_xi)
            
            if key in completed
                stats[:skipped] += 1
                continue
            end

            # 转换单位：MeV -> fm⁻¹
            T_fm = T / ħc_MeV_fm

            local result, message
            if continuation_mode in (:palc,:natural)
                result = path_results[rho_index]
                message = "continuation=$(continuation_mode)"
            elseif continuation_mode === :single_pass
                if constraint_mode === :fixed_asymmetric_rho
                    mode = FixedAsymmetricRho(rho, asym_ud_ratio_target, asym_s_target)
                    seeds = Models._seed_continuation_seeds(path, mode, single_previous)
                    single_kwargs = merge(solver_kwargs, (; evaluate_all_attempts=true,
                        fixedasymrho_seed_policy=:single_pass))
                    single_kwargs = (; (key => value for (key, value) in pairs(single_kwargs) if key !== :path_work)...)
                    result = Models.solve_multi(create_model(model_kind), mode, T_fm;
                        seeds, xi, p_num, t_num, single_kwargs...)
                else
                    result = Models._single_pass_path_result(create_model(model_kind), path,
                        rho, single_previous; solver_kwargs...)
                end
                result === nothing || !result.converged || (single_previous = copy(result.solution))
                message = "continuation=single_pass"
            elseif seed_policy === :hybrid_continuity && constraint_mode === :fixed_asymmetric_rho
                strategy = hybrid_trackers[seed_key]
                result, message = _attempt_with_strategy(T_fm, rho, xi, strategy;
                    constraint_mode=constraint_mode,
                    hybrid_weighted_fallback=hybrid_weighted_fallback,
                    hybrid_weighted_max_seed_candidates=hybrid_weighted_max_seed_candidates,
                    asym_ud_ratio_target=asym_ud_ratio_target,
                    asym_s_target=asym_s_target,
                    solver_backend=solver_backend,
                    auto_pnjl_backend=auto_pnjl_backend,
                    semantic_mode=semantic_mode,
                    selector=selector,
                    model_kind=model_kind,
                    diagnostic_level=diagnostic_level,
                    p_num=p_num, t_num=t_num, solver_kwargs...)
            else
                # 兼容旧链路
                candidates = _build_seed_candidates(continuation_seeds, seed_key, T, rho)
                result, message = _attempt_with_candidates(T_fm, rho, xi, candidates;
                    constraint_mode=constraint_mode,
                    asym_ud_ratio_target=asym_ud_ratio_target,
                    asym_s_target=asym_s_target,
                    solver_backend=solver_backend,
                    auto_pnjl_backend=auto_pnjl_backend,
                    semantic_mode=semantic_mode,
                    selector=selector,
                    model_kind=model_kind,
                    diagnostic_level=diagnostic_level,
                    p_num=p_num, t_num=t_num, solver_kwargs...)

                if result !== nothing && _is_success(result)
                    continuation_seeds[seed_key] = copy(result.solution)
                end
            end

            # 写入结果
            Models._check_scan_stop(stop_requested)
            _write_row(io, T, rho, xi, result, message;
                model_kind=model_kind,
                p_num=p_num,
                t_num=t_num,
                thermo_quadrature_policy=thermo_quadrature_policy,
                thermo_quadrature_rtol=thermo_quadrature_rtol,
                thermo_quadrature_atol=thermo_quadrature_atol,
                thermo_quadrature_maxevals=thermo_quadrature_maxevals,
            )
            flush(io)
            push!(completed, key)

            # 更新统计
            if _is_success(result)
                stats[:success] += 1
            else
                stats[:failure] += 1
            end

            if occursin("weighted-block fallback rescued", message)
                stats[:weighted_plugin_rescued] += 1
            end

            # 进度回调
            if progress_cb !== nothing
                progress_cb((T=T, rho=rho, xi=xi), result)
            end
            end  # for rho
        end  # for T, xi
    end  # open

    return (;
        total=stats[:total],
        success=stats[:success],
        failure=stats[:failure],
        skipped=stats[:skipped],
        weighted_plugin_enabled=hybrid_weighted_fallback,
        weighted_plugin_rescued=stats[:weighted_plugin_rescued],
        output=output_path,
        effective_config=(; model_kind, T_values, rho_values, xi_values, overwrite, resume,
            p_num, t_num, reverse_rho, seed_policy, constraint_mode, asym_ud_ratio_target, asym_s_target,
            continuation=continuation_mode, palc_options, reuse_temperature_anchor, semantic_mode,
            hybrid_weighted_fallback, hybrid_weighted_max_seed_candidates,
            solver_backend=_effective_solver_backend(solver_backend, model_kind; auto_pnjl_backend),
            solver_options=Base.structdiff(solver_kwargs, (; work_telemetry))),
    )
end

"""run_trho_scan(config::TrhoScanConfig; kwargs...) -> NamedTuple

结构化配置入口。`kwargs` 会覆盖 config 中同名项，保持与原 kwargs 接口兼容。
"""
function run_trho_scan(config::TrhoScanConfig; kwargs...)
    cfg = scan_kwargs(config)
    return run_trho_scan(; cfg..., config.nlsolve_kwargs..., kwargs...)
end

# ============================================================================
# 内部辅助函数
# ============================================================================

_seed_continuation_key(T, xi) = ScanCommon.key2(T, xi; digits=SEED_KEY_DIGITS)

@inline function _seed_pool_source_to_label(source::Symbol, idx::Int)
    if source == :primary
        return "continuation"
    elseif source == :provided
        return "provided_$(idx)"
    elseif source == :extra
        return "extra_$(idx)"
    end
    return "default_$(idx)"
end

"""根据密度选择合适的初值"""
function _select_seed_for_rho(rho::Float64)
    if rho < 0.5
        return HADRON_SEED_8
    elseif rho < 2.0
        return MEDIUM_SEED_8
    else
        return HIGH_DENSITY_SEED_8
    end
end

"""构建初值候选列表"""
function _build_seed_candidates(cache::Dict, seed_key, T, rho)
    primary_seed = nothing
    default_seed_pool = Vector{Vector{Float64}}()

    # 1. 连续性种子（优先）
    if haskey(cache, seed_key)
        cached = cache[seed_key]
        # 确保是 8 维
        if length(cached) == 8
            primary_seed = Float64.(cached)
        elseif length(cached) >= 5
            # 扩展为 8 维
            extended = extend_seed(cached, FixedRho(rho))
            primary_seed = Float64.(extended)
        end
    end
    
    # 2. 基于密度的默认种子
    primary = _select_seed_for_rho(rho)
    push!(default_seed_pool, copy(primary))
    
    # 3. 其他候选
    if rho >= 0.5
        push!(default_seed_pool, copy(HADRON_SEED_8))
    end
    if rho < 2.0
        push!(default_seed_pool, copy(HIGH_DENSITY_SEED_8))
    end

    if primary_seed === nothing
        primary_seed = default_seed_pool[1]
        default_seed_pool = default_seed_pool[2:end]
    end

    seed_pool = build_seed_pool(FixedRho(rho);
        primary_seed=primary_seed,
        default_seed_pool=default_seed_pool,
        seed_extend=(seed, _) -> Float64.(seed),
    )

    candidates = NamedTuple{(:label, :state), Tuple{String, Vector{Float64}}}[]
    for (idx, entry) in enumerate(seed_pool)
        push!(candidates, (label=_seed_pool_source_to_label(entry.source, idx), state=entry.seed))
    end
    
    return candidates
end

"""尝试多个初值候选"""
function _attempt_with_candidates(T_fm, rho, xi, candidates;
    constraint_mode::Symbol=:fixed_rho,
    asym_ud_ratio_target::Float64=0.876,
    asym_s_target::Float64=0.0,
    solver_backend::Symbol=:auto,
    auto_pnjl_backend::Symbol=:models,
    semantic_mode::Symbol=:ground_state,
    selector::Union{Nothing, Function}=nothing,
    model_kind::Symbol=:PNJL,
    diagnostic_level::Symbol=:none,
    p_num,
    t_num,
    nlsolve_kwargs...)
    return ScanCommon.attempt_with_candidates(candidates;
        solve_point=seed_state -> _solve_point(T_fm, rho, xi, seed_state;
            constraint_mode=constraint_mode,
            asym_ud_ratio_target=asym_ud_ratio_target,
            asym_s_target=asym_s_target,
            solver_backend=solver_backend,
            auto_pnjl_backend=auto_pnjl_backend,
            semantic_mode=semantic_mode,
            selector=selector,
            model_kind=model_kind,
            diagnostic_level=diagnostic_level,
            p_num=p_num,
            t_num=t_num,
            nlsolve_kwargs...,
        ),
        refine=result -> _refine_result(T_fm, rho, xi, result;
            constraint_mode=constraint_mode,
            asym_ud_ratio_target=asym_ud_ratio_target,
            asym_s_target=asym_s_target,
            solver_backend=solver_backend,
            auto_pnjl_backend=auto_pnjl_backend,
            semantic_mode=semantic_mode,
            selector=selector,
            model_kind=model_kind,
            diagnostic_level=diagnostic_level,
            p_num=p_num,
            t_num=t_num,
            nlsolve_kwargs...,
        ),
        promote=_promote_success,
        is_success=_is_success,
    )
end

"""使用单一策略（如 HybridContinuitySeed）尝试求解"""
function _attempt_with_strategy(T_fm, rho, xi, strategy::SeedStrategy;
    constraint_mode::Symbol=:fixed_rho,
    hybrid_weighted_fallback::Bool=true,
    hybrid_weighted_max_seed_candidates::Int=3,
    asym_ud_ratio_target::Float64=0.876,
    asym_s_target::Float64=0.0,
    solver_backend::Symbol=:auto,
    auto_pnjl_backend::Symbol=:models,
    semantic_mode::Symbol=:ground_state,
    selector::Union{Nothing, Function}=nothing,
    model_kind::Symbol=:PNJL,
    diagnostic_level::Symbol=:none,
    p_num,
    t_num,
    nlsolve_kwargs...)

    effective_solver_backend = _effective_solver_backend(solver_backend, model_kind; auto_pnjl_backend=auto_pnjl_backend)

    mode = if constraint_mode === :fixed_rho
        FixedRho(rho)
    elseif constraint_mode === :fixed_asymmetric_rho
        FixedAsymmetricRho(rho, asym_ud_ratio_target, asym_s_target)
    else
        error("unknown constraint_mode=$constraint_mode (expected :fixed_rho or :fixed_asymmetric_rho)")
    end

    primary_err_msg = ""
    result = try
        if effective_solver_backend === :models
            _solve_with_models(mode, T_fm;
                xi=xi,
                model_kind=model_kind,
                diagnostic_level=diagnostic_level,
                seed_strategy=strategy,
                semantic_mode=semantic_mode,
                selector=selector,
                p_num=p_num,
                t_num=t_num,
                nlsolve_kwargs...)
        elseif mode isa FixedAsymmetricRho
            solve(mode, T_fm;
                xi=xi,
                model_kind=model_kind,
                seed_strategy=strategy,
                p_num=p_num,
                t_num=t_num,
                nlsolve_kwargs...
            )
        else
            solve(mode, T_fm;
                xi=xi,
                seed_strategy=strategy,
                p_num=p_num,
                t_num=t_num,
                nlsolve_kwargs...
            )
        end
    catch err
        primary_err_msg = sprint() do io
            showerror(io, err)
        end
        nothing
    end

    if result !== nothing
        result = finalize_solver_result(result, T_fm, xi;
            solver_backend=effective_solver_backend,
            p_num=p_num,
            t_num=t_num,
            model_kind=model_kind,
        )
    end

    if _is_success(result)
        refined, refine_msg = _refine_result(T_fm, rho, xi, result;
            constraint_mode=constraint_mode,
            asym_ud_ratio_target=asym_ud_ratio_target,
            asym_s_target=asym_s_target,
            solver_backend=solver_backend,
            auto_pnjl_backend=auto_pnjl_backend,
            semantic_mode=semantic_mode,
            selector=selector,
            model_kind=model_kind,
            diagnostic_level=diagnostic_level,
            p_num=p_num,
            t_num=t_num,
            nlsolve_kwargs...,
        )
        promoted, promote_msg = _promote_success(refined)
        msg = _join_messages(filter(!isempty, [refine_msg, promote_msg]))
        return promoted, msg
    end

    if hybrid_weighted_fallback &&
       constraint_mode === :fixed_asymmetric_rho &&
       strategy isa HybridContinuitySeed

        initial_seed = if result !== nothing && length(result.solution) >= 8
            copy(result.solution)
        elseif strategy.previous_solution !== nothing
            copy(strategy.previous_solution)
        else
            get_seed(strategy, [T_fm], mode)
        end

        wb_result = solve_weighted_block_fallback(mode, T_fm;
            initial_seed=initial_seed,
            max_seed_candidates=hybrid_weighted_max_seed_candidates,
            xi=xi,
            p_num=p_num,
            t_num=t_num,
            model_kind=model_kind)

        if wb_result !== nothing
            wb_final = finalize_solver_result(wb_result, T_fm, xi;
                solver_backend=effective_solver_backend,
                p_num=p_num,
                t_num=t_num,
                model_kind=model_kind,
            )

            if _is_success(wb_final)
                update!(strategy, wb_final.solution)
                msg = isempty(primary_err_msg) ? "hybrid weighted-block fallback rescued" : "hybrid weighted-block fallback rescued; primary=$( _clean_message(primary_err_msg) )"
                return wb_final, msg
            end
        end
    end

    msg = isempty(primary_err_msg) ? "seed[strategy] failed" : _clean_message(primary_err_msg)
    return result, msg
end

"""单点求解"""
function _solve_point(T_fm, rho_target, xi, seed_state;
    constraint_mode::Symbol=:fixed_rho,
    asym_ud_ratio_target::Float64=0.876,
    asym_s_target::Float64=0.0,
    solver_backend::Symbol=:auto,
    auto_pnjl_backend::Symbol=:models,
    semantic_mode::Symbol=:ground_state,
    selector::Union{Nothing, Function}=nothing,
    model_kind::Symbol=:PNJL,
    diagnostic_level::Symbol=:none,
    p_num,
    t_num,
    nlsolve_kwargs...)
    try
        effective_solver_backend = _effective_solver_backend(solver_backend, model_kind; auto_pnjl_backend=auto_pnjl_backend)
        effective_solver_backend === :models ||
            throw(ArgumentError("solver_backend=:legacy has been removed from TrhoScan models path; use :models or :auto"))

        mode = if constraint_mode === :fixed_rho
            FixedRho(rho_target)
        elseif constraint_mode === :fixed_asymmetric_rho
            FixedAsymmetricRho(rho_target, asym_ud_ratio_target, asym_s_target)
        else
            error("unknown constraint_mode=$constraint_mode (expected :fixed_rho or :fixed_asymmetric_rho)")
        end
        
        # 确保种子是 8 维
        if length(seed_state) >= 8
            seed_8 = Float64.(seed_state[1:8])
        else
            # 扩展为 8 维
            seed_5 = seed_state[1:min(5, length(seed_state))]
            seed_8 = extend_seed(seed_5, mode)
        end
        
        # 创建自定义策略，直接返回指定种子
        strategy = ScanCommon.FixedSeedStrategy(seed_8)

        result = _solve_with_models(mode, T_fm;
            xi=xi,
            model_kind=model_kind,
            diagnostic_level=diagnostic_level,
            seed_strategy=strategy,
            semantic_mode=semantic_mode,
            selector=selector,
            p_num=p_num,
            t_num=t_num,
            nlsolve_kwargs...)

        result = finalize_solver_result(result, T_fm, xi;
            solver_backend=effective_solver_backend,
            p_num=p_num,
            t_num=t_num,
            model_kind=model_kind,
        )
        return result, ""
    catch err
        msg = sprint() do io
            showerror(io, err)
        end
        return nothing, _clean_message(msg)
    end
end

"""精炼近似收敛的结果"""
function _refine_result(T_fm, ρ_fm, xi, result;
    constraint_mode::Symbol=:fixed_rho,
    asym_ud_ratio_target::Float64=0.876,
    asym_s_target::Float64=0.0,
    solver_backend::Symbol=:auto,
    auto_pnjl_backend::Symbol=:models,
    semantic_mode::Symbol=:ground_state,
    selector::Union{Nothing, Function}=nothing,
    model_kind::Symbol=:PNJL,
    diagnostic_level::Symbol=:none,
    p_num,
    t_num,
    nlsolve_kwargs...)

    return refine_near_converged(result;
        acceptable_residual=ACCEPTABLE_RESIDUAL,
        solve_again=seed -> _solve_point(T_fm, ρ_fm, xi, seed;
            constraint_mode=constraint_mode,
            asym_ud_ratio_target=asym_ud_ratio_target,
            asym_s_target=asym_s_target,
            solver_backend=solver_backend,
            auto_pnjl_backend=auto_pnjl_backend,
            semantic_mode=semantic_mode,
            selector=selector,
            model_kind=model_kind,
            diagnostic_level=diagnostic_level,
            p_num=p_num,
            t_num=t_num,
            nlsolve_kwargs...,
        ),
    )
end

"""判断是否成功"""
_is_success(result) = is_success(result; acceptable_residual=ACCEPTABLE_RESIDUAL)

"""提升近似收敛为成功"""
_promote_success(result) = promote_near_converged(result; acceptable_residual=ACCEPTABLE_RESIDUAL)

@inline function _models_mode(mode::FixedRho)
    return FixedRho(mode.rho_target)
end

@inline function _models_mode(mode::FixedAsymmetricRho)
    return FixedAsymmetricRho(mode.rho_target, mode.ud_ratio_target, mode.s_target)
end

function _to_solver_result(mode::ConstraintMode, result, xi::Real)
    return coerce_solver_result(mode, result; xi_override=xi)
end

@inline function _reject_legacy_solver_kwargs(nlsolve_kwargs)
    legacy_switches = (:use_problem_spec, :allow_legacy_path, :warn_on_legacy_path)
    for key in keys(nlsolve_kwargs)
        if key in legacy_switches || key === :problem_spec
            throw(ArgumentError("legacy solver switch '$key' is not allowed from TrhoScan models path"))
        end
    end
    return nothing
end

function _solve_with_models(mode::ConstraintMode, T_fm;
    xi::Real,
    model_kind::Symbol,
    diagnostic_level::Symbol=:none,
    seed_strategy::SeedStrategy,
    semantic_mode::Symbol=:ground_state,
    selector::Union{Nothing, Function}=nothing,
    p_num::Int,
    t_num::Int,
    nlsolve_kwargs...)
    model = create_model(model_kind)
    mapped_mode = _models_mode(mode)
    rho0_kwargs = (mapped_mode isa FixedRho) ? NamedTuple() : (; rho0=Main.Constants_PNJL.ρ0_inv_fm3)
    seed_guess = get_seed(seed_strategy, [T_fm], mode)
    seed_candidates = if seed_strategy isa MultiSeed
        get_all_seeds(seed_strategy, [T_fm], mode)
    else
        [seed_guess]
    end
    _reject_legacy_solver_kwargs(nlsolve_kwargs)
    use_problem_spec_chain = (semantic_mode !== :ground_state) || (selector !== nothing)
    raw = if use_problem_spec_chain
        problem_spec = build_problem_spec(mapped_mode)
        solve_constraint(
            model,
            mapped_mode,
            T_fm;
            problem_spec=problem_spec,
            semantic_mode=semantic_mode,
            selector=selector,
            seed_guess=seed_guess,
            seed_candidates=seed_candidates,
            rho0_kwargs...,
            xi=xi,
            p_num=p_num,
            t_num=t_num,
            diagnostic_level=diagnostic_level,
            nlsolve_kwargs...,
        )
    else
        solve_constraint(
            model,
            mapped_mode,
            T_fm;
            seed_guess=seed_guess,
            seed_candidates=seed_candidates,
            rho0_kwargs...,
            xi=xi,
            p_num=p_num,
            t_num=t_num,
            diagnostic_level=diagnostic_level,
            nlsolve_kwargs...,
        )
    end
    return _to_solver_result(mode, raw, xi)
end

"""写入一行结果"""
function _write_row(io, T, rho, xi, result, message;
    model_kind::Symbol=:PNJL,
    p_num::Int=24,
    t_num::Int=8,
    thermo_quadrature_policy::Symbol=:tensor_gauss,
    thermo_quadrature_rtol::Float64=1e-8,
    thermo_quadrature_atol::Float64=1e-10,
    thermo_quadrature_maxevals::Int=10^7,
)
    diagnostic_values = ScanCommon.convergence_csv_values(scan_acceptance_diagnostics(result;
        acceptable_residual=ACCEPTABLE_RESIDUAL, accepted=_is_success(result)))
    if result === nothing
        values = (
            _fmt(T), _fmt(rho), ScanCommon.fmt_xi(xi, thermo_quadrature_policy === :rs_finite_c2),
            "NaN", "NaN", "NaN", "NaN",
            "NaN", "NaN", "NaN",
            "NaN", "NaN", "NaN",
            "NaN", "NaN", "NaN",
            "NaN", "NaN", "NaN", "NaN", "NaN",
            "NaN", "NaN", "NaN",
            "-1", "NaN", "false",
            _quote(message),
        )
        println(io, join((values..., diagnostic_values...), ','))
        return
    end

    # 提取解
    mu_vec_mev = result.mu_vec .* ħc_MeV_fm
    mu_avg = sum(mu_vec_mev) / 3
    mu_B = mu_vec_mev[1] + 2 * mu_vec_mev[2]
    mu_Q = mu_vec_mev[1] - mu_vec_mev[2]
    mu_S = mu_vec_mev[2] - mu_vec_mev[3]

    T_fm = T / ħc_MeV_fm
    rho_vec = model_rho(
        create_model(model_kind),
        result.x_state,
        result.mu_vec,
        T_fm;
        p_num=p_num,
        t_num=t_num,
        xi=xi,
        thermo_quadrature_policy=thermo_quadrature_policy,
        thermo_quadrature_rtol=thermo_quadrature_rtol,
        thermo_quadrature_atol=thermo_quadrature_atol,
        thermo_quadrature_maxevals=thermo_quadrature_maxevals,
    )
    rho_u, rho_d, rho_s = rho_vec[1], rho_vec[2], rho_vec[3]

    phi = result.x_state[1:3]
    Phi1 = result.x_state[4]
    Phi2 = result.x_state[5]
    masses_mev = result.masses .* ħc_MeV_fm

    values = (
        _fmt(T),
        _fmt(rho),
        ScanCommon.fmt_xi(xi, thermo_quadrature_policy === :rs_finite_c2),
        _fmt(mu_vec_mev[1]),
        _fmt(mu_vec_mev[2]),
        _fmt(mu_vec_mev[3]),
        _fmt(mu_avg),
        _fmt(mu_B),
        _fmt(mu_Q),
        _fmt(mu_S),
        _fmt(result.pressure),
        _fmt(result.entropy),
        _fmt(result.energy),
        _fmt(rho_u),
        _fmt(rho_d),
        _fmt(rho_s),
        _fmt(phi[1]),
        _fmt(phi[2]),
        _fmt(phi[3]),
        _fmt(Phi1),
        _fmt(Phi2),
        _fmt(masses_mev[1]),
        _fmt(masses_mev[2]),
        _fmt(masses_mev[3]),
        string(result.iterations),
        _fmt(result.residual_norm),
        string(result.converged),
        _quote(message),
    )
    println(io, join((values..., diagnostic_values...), ','))
end

# ============================================================================
# 格式化辅助（复用 ScanCommon）
# ============================================================================

const _fmt = ScanCommon.fmt
const _clean_message = ScanCommon.clean_message
const _quote = ScanCommon.quote_csv
const _join_messages = ScanCommon.join_messages
const _format_candidate_failure = ScanCommon.format_candidate_failure

# -----------------------------------------------------------------------------
# Request-scoped point session for opt-in phase refinement
# -----------------------------------------------------------------------------

"""A request-scoped cache used by the production rho-support shadow path.

The ordinary `run_trho_scan` path intentionally does not use this type.  It
exists so a refinement pass can reuse exact `(T, xi, rho)` points without
changing the historical scan ordering or resume contract.
"""
mutable struct RhoPointSession
    model_kind::Symbol
    reverse_rho::Bool
    seed_policy::Symbol
    solver_backend::Symbol
    p_num::Int
    t_num::Int
    iterations::Int
    thermo_quadrature_policy::Symbol
    thermo_quadrature_rtol::Float64
    thermo_quadrature_atol::Float64
    thermo_quadrature_maxevals::Int
    telemetry::Union{Nothing, SolverWorkTelemetry}
    cache::Dict{Tuple{Float64, Float64, Float64}, NamedTuple}
    # Per-slice rho keys avoid scanning every temperature/xi slice when finding
    # the nearest cached continuation seed.
    cache_by_slice::Dict{Tuple{Float64, Float64}, Vector{Float64}}
    # Sorted successful rho keys make nearest-seed lookup logarithmic while the
    # materialization-order index above remains unchanged for provenance.
    converged_rhos_by_slice::Dict{Tuple{Float64, Float64}, Vector{Float64}}
    point_requests::Int
    cache_hits::Int
    unique_solves::Int
    targeted_additions::Int
    failed_points::Int
    continuation::Symbol
    palc_options::NamedTuple
    prepared::Dict{Tuple{Float64,Float64,Float64}, Union{Nothing,SolverResult}}
    reuse_temperature_anchor::Bool
    previous_path::Union{Nothing,Models.PathSolveResult}
end

function new_rho_point_session(; model_kind::Symbol=:PNJL,
        reverse_rho::Bool=true,
        seed_policy::Symbol=:hybrid_continuity,
        solver_backend::Symbol=:models,
        p_num::Int=24,
        t_num::Int=8,
        iterations::Int=80,
        thermo_quadrature_policy::Symbol=:tensor_gauss,
        thermo_quadrature_rtol::Float64=1e-8,
        thermo_quadrature_atol::Float64=1e-10,
        thermo_quadrature_maxevals::Int=10^7,
        telemetry::Union{Nothing, SolverWorkTelemetry}=nothing,
        continuation::Symbol=:auto,
        palc_options::NamedTuple=(;),
        reuse_temperature_anchor::Bool=true)
    PNJLIntegrals.validate_thermal_quadrature_policy(thermo_quadrature_policy)
    thermo_quadrature_policy === :rs_finite_c2 && model_kind !== :PNJL &&
        throw(ArgumentError("rs_finite_c2 requires the scalar PNJL model"))
    Models.resolve_scan_continuation(continuation, model_kind, thermo_quadrature_policy,
        :ground_state, nothing, 5)
    model_kind in ScanCommon.SUPPORTED_SCAN_MODEL_KINDS ||
        throw(ArgumentError("rho point session model_kind is unsupported: $(model_kind)"))
    seed_policy in (:hybrid_continuity, :candidates) ||
        throw(ArgumentError("rho point session seed_policy must be :hybrid_continuity or :candidates"))
    solver_backend in (:models, :auto) ||
        throw(ArgumentError("rho point session solver_backend must be :models or :auto"))
    p_num > 0 || throw(ArgumentError("rho point session p_num must be positive"))
    t_num > 0 || throw(ArgumentError("rho point session t_num must be positive"))
    iterations > 0 || throw(ArgumentError("rho point session iterations must be positive"))
    all(isfinite, (thermo_quadrature_rtol, thermo_quadrature_atol)) ||
        throw(ArgumentError("rho point session quadrature tolerances must be finite"))
    thermo_quadrature_rtol > 0 && thermo_quadrature_atol >= 0 ||
        throw(ArgumentError("rho point session quadrature tolerances are invalid"))
    thermo_quadrature_maxevals > 0 || throw(ArgumentError("rho point session maxevals must be positive"))
    return RhoPointSession(
        model_kind, reverse_rho, seed_policy, solver_backend,
        p_num, t_num, iterations, thermo_quadrature_policy, thermo_quadrature_rtol,
        thermo_quadrature_atol, thermo_quadrature_maxevals, telemetry,
        Dict{Tuple{Float64, Float64, Float64}, NamedTuple}(),
        Dict{Tuple{Float64, Float64}, Vector{Float64}}(),
        Dict{Tuple{Float64, Float64}, Vector{Float64}}(), 0, 0, 0, 0, 0,
        continuation, palc_options,
        Dict{Tuple{Float64,Float64,Float64}, Union{Nothing,SolverResult}}(),
        reuse_temperature_anchor, nothing,
    )
end

"""Prepare a production rho slice through the selected path backend before cache materialization."""
function prepare_rho_path!(session::RhoPointSession, T::Real, xi::Real, values)
    strategy = Models.resolve_scan_continuation(session.continuation, session.model_kind,
        session.thermo_quadrature_policy, :ground_state, nothing, length(values))
    strategy in (:palc,:natural) || return nothing
    pending = Float64[value for value in values if !haskey(session.cache, (Float64(T), Float64(xi), Float64(value)))]
    isempty(pending) && return nothing
    path = Models.FixedRhoPath(T / ħc_MeV_fm, pending;
        xi, p_num=session.p_num, t_num=session.t_num)
    model = create_model(session.model_kind)
    common = (; iterations=session.iterations, work_telemetry=session.telemetry,
        thermo_quadrature_policy=session.thermo_quadrature_policy,
        thermo_quadrature_rtol=session.thermo_quadrature_rtol,
        thermo_quadrature_atol=session.thermo_quadrature_atol,
        thermo_quadrature_maxevals=session.thermo_quadrature_maxevals)
    result = Models.solve_path(model, path;
        anchor_strategy=session.reuse_temperature_anchor && session.model_kind === :PNJL ?
            Models._reusable_endpoint_anchor(session.previous_path, path) : nothing,
        continuation_strategy=strategy === :palc ? Models.PALCContinuation(; session.palc_options...) :
            Models.NaturalContinuation(),
        (strategy === :natural ? (;recovery_strategy=Models.PALCContinuation(;session.palc_options...)) : (;))...,
        common...)
    session.previous_path = result
    solutions = Models.selected_path_results(model, result; common...)
    for (rho, solution) in zip(pending, solutions)
        session.prepared[(Float64(T), Float64(xi), rho)] = solution
    end
    return result
end

function _session_default_seed_pool(rho::Float64)
    defaults = Vector{Vector{Float64}}()
    primary = _select_seed_for_rho(rho)
    push!(defaults, copy(primary))
    rho >= 0.5 && push!(defaults, copy(HADRON_SEED_8))
    rho < 2.0 && push!(defaults, copy(HIGH_DENSITY_SEED_8))
    return defaults
end

function _nearest_session_solution(session::RhoPointSession, T::Float64, xi::Float64, rho::Float64)
    slice_key = (T, xi)
    converged_rhos = get(session.converged_rhos_by_slice, slice_key, Float64[])
    isempty(converged_rhos) && return nothing

    best = nothing
    best_distance = Inf
    insertion_point = searchsortedfirst(converged_rhos, rho)
    # Only the two bracketing entries can be nearest.  The row checks preserve
    # the old behavior if a caller mutates the cache directly.
    for index in max(1, insertion_point - 1):min(length(converged_rhos), insertion_point)
        cached_rho = @inbounds converged_rhos[index]
        row = get(session.cache, (T, xi, cached_rho), nothing)
        row === nothing && continue
        row.converged || continue
        row.solution === nothing && continue
        distance = abs(cached_rho - rho)
        better = distance < best_distance
        if !better && distance == best_distance && best !== nothing
            better = session.reverse_rho ? cached_rho > best.rho : cached_rho < best.rho
        end
        if better
            best = (distance=distance, rho=cached_rho, solution=row.solution)
            best_distance = distance
        end
    end
    return best
end

function _index_converged_rho!(session::RhoPointSession, T::Float64, xi::Float64, rho::Float64)
    slice_key = (T, xi)
    converged_rhos = get!(session.converged_rhos_by_slice, slice_key, Float64[])
    insertion_point = searchsortedfirst(converged_rhos, rho)
    if insertion_point > length(converged_rhos) || @inbounds(converged_rhos[insertion_point] != rho)
        insert!(converged_rhos, insertion_point, rho)
    end
    return nothing
end

function _session_candidates(session::RhoPointSession, T::Float64, xi::Float64, rho::Float64)
    cached = _nearest_session_solution(session, T, xi, rho)
    defaults = _session_default_seed_pool(rho)
    primary = cached === nothing ? first(defaults) : Float64.(cached.solution)
    if cached === nothing
        defaults = defaults[2:end]
    else
        defaults = [seed for seed in defaults if seed != primary]
    end
    pool = build_seed_pool(FixedRho(rho);
        primary_seed=primary,
        default_seed_pool=defaults,
        seed_extend=(seed, _) -> Float64.(seed),
    )
    return [(label=_seed_pool_source_to_label(entry.source, index), state=entry.seed)
        for (index, entry) in enumerate(pool)]
end

function rho_point!(session::RhoPointSession, T::Real, xi::Real, rho::Real; targeted::Bool=false)
    T_value = Float64(T)
    xi_value = Float64(xi)
    rho_value = Float64(rho)
    all(isfinite, (T_value, xi_value, rho_value)) ||
        throw(ArgumentError("rho point session coordinates must be finite"))
    key = (T_value, xi_value, rho_value)
    session.point_requests += 1
    if haskey(session.cache, key)
        session.cache_hits += 1
        return session.cache[key]
    end

    candidates = _session_candidates(session, T_value, xi_value, rho_value)
    solver_kwargs = (
        thermo_quadrature_policy=session.thermo_quadrature_policy,
        thermo_quadrature_rtol=session.thermo_quadrature_rtol,
        thermo_quadrature_atol=session.thermo_quadrature_atol,
        thermo_quadrature_maxevals=session.thermo_quadrature_maxevals,
        iterations=session.iterations,
        work_telemetry=session.telemetry,
    )
    if haskey(session.prepared, key)
        result = pop!(session.prepared, key)
        message = session.continuation === :palc ? "continuation=palc" : "continuation=natural"
    elseif session.continuation === :single_pass
        path = Models.FixedRhoPath(T_value / ħc_MeV_fm, [rho_value];
            xi=xi_value, p_num=session.p_num, t_num=session.t_num)
        previous = _nearest_session_solution(session, T_value, xi_value, rho_value)
        result = Models._single_pass_path_result(create_model(session.model_kind), path, rho_value,
            previous === nothing ? nothing : previous.solution; solver_kwargs...)
        message = "continuation=single_pass"
    else
        result, message = _attempt_with_candidates(
            T_value / ħc_MeV_fm, rho_value, xi_value, candidates;
            constraint_mode=:fixed_rho,
            solver_backend=session.solver_backend,
            auto_pnjl_backend=:models,
            semantic_mode=:ground_state,
            model_kind=session.model_kind,
            p_num=session.p_num,
            t_num=session.t_num,
            solver_kwargs...,
        )
    end
    converged = result !== nothing && _is_success(result)
    finite = converged && all(isfinite, result.solution) && all(isfinite, result.mu_vec) &&
        isfinite(result.pressure) && isfinite(result.residual_norm)
    row = (
        T_MeV=T_value,
        xi=xi_value,
        rho=rho_value,
        result=result,
        message=String(message),
        converged=Bool(converged && finite),
        finite=Bool(finite),
        solution=finite ? Float64.(result.solution) : nothing,
        muq_MeV=finite ? ħc_MeV_fm * mean(result.mu_vec) : NaN,
        pressure_fm4=finite ? Float64(result.pressure) : NaN,
        residual_norm=finite ? Float64(result.residual_norm) : Inf,
        targeted=Bool(targeted),
    )
    session.cache[key] = row
    push!(get!(session.cache_by_slice, (T_value, xi_value), Float64[]), rho_value)
    row.converged && _index_converged_rho!(session, T_value, xi_value, rho_value)
    session.unique_solves += 1
    targeted && (session.targeted_additions += 1)
    !row.converged && (session.failed_points += 1)
    return row
end

"""Return rho keys materialized for one request-scoped slice."""
function rho_session_slice_rhos(session::RhoPointSession, T::Real, xi::Real)
    get(session.cache_by_slice, (Float64(T), Float64(xi)), Float64[])
end

function rho_session_snapshot(session::RhoPointSession)
    return (
        point_requests=session.point_requests,
        cache_hits=session.cache_hits,
        unique_solves=session.unique_solves,
        targeted_additions=session.targeted_additions,
        failed_points=session.failed_points,
    )
end

end # module TrhoScan
