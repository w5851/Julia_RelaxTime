module MesonMassWorkflow

"""
串联：PNJL 平衡求解 → 介子质量/宽度（MesonMass）→ Mott 阈值与 gap（MottTransition）。

定位：当前作为 models 侧 workflow 实体承载模块。
若调用方已自行提供 (quark_params, thermo_params)，则可直接调用 src/relaxtime/MesonMass.jl 与
src/relaxtime/MottTransition.jl，无需本工作流。

单位约定：
- 输入与输出均使用 fm⁻¹（T_fm, mu_fm, 质量/动量）
"""

# Load all relaxtime submodules via RelaxTime.jl (ensures Constants_PNJL, MesonMass, MottTransition etc.)
const _RELAX_TIME_MODULE_PATH = normpath(joinpath(@__DIR__, "..", "..", "relaxtime", "RelaxTime.jl"))
if !isdefined(Main, :RelaxTime)
    Base.include(Main, _RELAX_TIME_MODULE_PATH)
end

# Unified equilibrium facade (solve_gap + state_vector + masses)
const _EQUILIBRIUM_FACADE_PATH = normpath(joinpath(@__DIR__, "..", "pnjl_physics", "core", "EquilibriumFacade.jl"))
if !isdefined(Main, :EquilibriumFacade)
    Base.include(Main, _EQUILIBRIUM_FACADE_PATH)
end

# Shared parameter structs (QuarkParams/ThermoParams)
const _PARAMETER_TYPES_PATH = normpath(joinpath(@__DIR__, "..", "..", "ParameterTypes.jl"))
if !isdefined(Main, :ParameterTypes)
    Base.include(Main, _PARAMETER_TYPES_PATH)
end
using Main.ParameterTypes: QuarkParams, ThermoParams

using Main.ParameterAdapters: normalize_quark_params, normalize_thermo_params

using Main.Constants_PNJL: ħc_MeV_fm
using ..Models: RootPolicy, solve_root_with_policy, execute_governance_selector, select_residual_min_candidate
using ..Models: HADRON_SEED_5, default_momentum_count, default_theta_count
using ..Models: normalize_mu_vec, is_numerical_failure
const DEFAULT_MOMENTUM_COUNT = default_momentum_count()
const DEFAULT_THETA_COUNT = default_theta_count()
using Main.MesonMass: solve_meson_mass, default_meson_mass_guess, ensure_quark_params_has_A
using Main.PolarizationAniso: polarization_with_width
using Main.EffectiveCouplings: calculate_G_from_A, calculate_effective_couplings, mixing_matrix_elements
using Main.Constants_PNJL: G_fm2, K_fm5
using Main.MottTransition: mott_threshold_mass, mott_gap, mott_threshold_masses, mott_gaps

export DEFAULT_MESONS
export solve_gap_and_meson_point
export solve_meson_point_from_equilibrium
export build_equilibrium_params
export build_meson_continuation_state

const _DEFAULT_MESON_ROOT_POLICY = (
    residual_norm_max=1e-6,
    require_converged=true,
    use_trust_region_fallback=true,
)

const DEFAULT_MESONS = (
    :pi,
    :K,
    :eta,
    :eta_prime,
    :sigma_pi,
    :sigma_K,
    :sigma,
    :sigma_prime,
)

include("meson_mass/MixedBranchTracking.jl")
include("meson_mass/MixedPairRefinement.jl")
include("meson_mass/RootFallbackSearch.jl")
include("meson_mass/RootSelection.jl")

"""将 PNJL 平衡求解结果转换成 (quark_params, thermo_params)。"""
function build_equilibrium_params(base, T_fm::Real, mu_fm::Real; xi::Real=0.0, mu_vec_override=nothing)
    Φ = Float64(base.x_state[4])
    Φbar = Float64(base.x_state[5])

    masses = base.masses
    mu_vec = mu_vec_override === nothing ? normalize_mu_vec(mu_fm) : normalize_mu_vec(mu_vec_override)
    quark_params = QuarkParams((
        m=(u=Float64(masses[1]), d=Float64(masses[2]), s=Float64(masses[3])),
        μ=(u=Float64(mu_vec[1]), d=Float64(mu_vec[2]), s=Float64(mu_vec[3])),
    ))
    thermo_params = ThermoParams((T=Float64(T_fm), Φ=Φ, Φbar=Φbar, ξ=Float64(xi)))
    return (quark_params=quark_params, thermo_params=thermo_params)
end

"""
    solve_meson_point_from_equilibrium(equilibrium, T_fm; kwargs...) -> NamedTuple

Adapter：消费已经求解完成的 equilibrium result，继续执行 meson mass / width
后处理，不重新运行 gap solver。该入口用于把 `FixedMu`、`FixedAsymmetricRho`
等不同上游 equilibrium source 接入同一套 meson point 后处理链。
"""
function solve_meson_point_from_equilibrium(equilibrium, T_fm::Real; kwargs...)
    return solve_gap_and_meson_point(
        T_fm,
        0.0;
        equilibrium_result=equilibrium,
        kwargs...,
    )
end

"""一次性完成：平衡求解 → 介子质量/宽度 → Mott 阈值与 gap。

返回 NamedTuple：
- equilibrium: PNJL.solve 的输出
- quark_params, thermo_params
- meson_results: Dict{Symbol,NamedTuple}，每个介子对应 solve_meson_mass 的输出与阈值/gap

关键词：
- xi: 各向异性参数 ξ
- p_num/t_num: 能隙/密度积分节点（传给 PNJL.solve）
- seed_state: 初值策略（默认 HADRON_SEED_5）
- equilibrium_seed_strategy: 可选 FixedMu seed strategy；设为 `MultiSeed()` 时每点按压力选优选择稳定平衡分支，
  不沿上一点 equilibrium seed 继续，但仍可复用 meson continuation seed
- solver_kwargs: 透传到 PNJL.solve
- mass_kwargs: 透传到 MesonMass.solve_meson_mass（例如 nlsolve 的参数）
"""
function solve_gap_and_meson_point(
    T_fm::Real,
    mu_fm::Real;
    xi::Real=0.0,
    solver_backend::Symbol=:auto,
    mesons::Tuple{Vararg{Symbol}}=DEFAULT_MESONS,
    k_norm::Real=0.0,
    p_num::Int=DEFAULT_MOMENTUM_COUNT,
    t_num::Int=DEFAULT_THETA_COUNT,
    seed_state=HADRON_SEED_5,
    continuation_state=nothing,
    solver_kwargs::NamedTuple=(;),
    models_solver=nothing,
    models_residual_norm_max::Real=1e-4,
    equilibrium_seed_strategy=nothing,
    equilibrium_evaluate_all_attempts::Bool=true,
    mass_kwargs::NamedTuple=(;),
    meson_seed_state=nothing,
    meson_root_policy::NamedTuple=(;),
    meson_experiment_mode::Symbol=:default,
    mixed_branch_align::Symbol=:identity_track_label_output,
    mixed_seed_tracking_state=nothing,
    force_global_fallback::Bool=false,
    flavor_mu_override=nothing,
    equilibrium_result=nothing,
)
    continuation = _normalize_meson_continuation_state(continuation_state)
    effective_seed_state = (continuation.equilibrium_seed_state !== nothing && _is_default_hadron_seed(seed_state)) ? continuation.equilibrium_seed_state : seed_state
    effective_meson_seed_state = meson_seed_state === nothing ? continuation.meson_seed_state : meson_seed_state
    effective_mixed_seed_tracking_state = mixed_seed_tracking_state === nothing ? continuation.mixed_seed_tracking_state : mixed_seed_tracking_state

    seed_guess = if effective_seed_state isa AbstractVector
        length(effective_seed_state) >= 5 || throw(ArgumentError("seed_state must have length >= 5 (got $(length(effective_seed_state)))"))
        Float64.(effective_seed_state[1:5])
    else
        effective_seed_state
    end

    equilibrium_seed = equilibrium_seed_strategy === nothing ? seed_guess : nothing
    base = if equilibrium_result !== nothing
        equilibrium_result
    elseif flavor_mu_override === nothing
        Main.EquilibriumFacade.solve_equilibrium_backend(
            T_fm,
            mu_fm;
            xi=xi,
            solver_backend=solver_backend,
            p_num=p_num,
            t_num=t_num,
            seed_state=equilibrium_seed,
            solver_kwargs=solver_kwargs,
            models_solver=models_solver,
            models_residual_norm_max=models_residual_norm_max,
            fixedmu_seed_strategy=equilibrium_seed_strategy,
            fixedmu_evaluate_all_attempts=equilibrium_evaluate_all_attempts,
        )
    else
        Main.EquilibriumFacade.solve_equilibrium_backend(
            T_fm,
            collect(normalize_mu_vec(collect(flavor_mu_override)));
            xi=xi,
            solver_backend=solver_backend,
            p_num=p_num,
            t_num=t_num,
            seed_state=equilibrium_seed,
            solver_kwargs=solver_kwargs,
            models_solver=models_solver,
            models_residual_norm_max=models_residual_norm_max,
        )
    end

    params = build_equilibrium_params(base, T_fm, mu_fm; xi=xi, mu_vec_override=base.mu_vec)
    quark_params = params.quark_params
    thermo_params = params.thermo_params
    qp = normalize_quark_params(quark_params)
    tp = normalize_thermo_params(thermo_params)

    effective_policy = merge(_DEFAULT_MESON_ROOT_POLICY, meson_root_policy)

    meson_results = Dict{Symbol,NamedTuple}()
    meson_seed_out = Dict{Symbol,Vector{Float64}}()

    seed_in = Dict{Symbol,Vector{Float64}}()
    tracking_seed_in = _normalize_tracking_seed_state(effective_mixed_seed_tracking_state)
    if effective_meson_seed_state isa AbstractDict
        for (k, v) in effective_meson_seed_state
            k isa Symbol || continue
            vv = _as_vec2(v)
            vv === nothing && continue
            seed_in[k] = vv
        end
    end

    if mixed_branch_align === :identity_track_label_output || mixed_branch_align === :strict_sign_binding
        for meson in mesons
            _is_mixed_meson(meson) || continue
            minus_key, plus_key = _tracking_keys_for_mixed_pair(meson)
            key = _label_sign_for_mixed(meson) == -1 ? minus_key : plus_key
            if haskey(tracking_seed_in, key)
                seed_in[meson] = tracking_seed_in[key]
            end
        end
    end

    for meson in mesons
        initial_seed = haskey(seed_in, meson) ? seed_in[meson] : nothing
        res, root_quality, seed_vec, root_diagnostics = _solve_meson_mass_with_policy(
            meson,
            qp,
            tp;
            k_norm=Float64(k_norm),
            mass_kwargs=mass_kwargs,
            policy=effective_policy,
            experiment_mode=meson_experiment_mode,
            initial_seed=initial_seed,
            force_global_fallback=force_global_fallback,
        )

        mass_raw = res === nothing ? NaN : Float64(res.mass)
        gamma_raw = res === nothing ? NaN : Float64(res.gamma)
        mass, gamma, root_sign_flipped = _normalize_physical_pole_sign(mass_raw, gamma_raw)
        converged = res === nothing ? false : Bool(res.converged)
        residual = res === nothing ? Inf : Float64(res.residual_norm)

        if _is_mixed_meson(meson)
            thr = mott_threshold_masses(meson, qp)
            gaps = isfinite(mass) ? mott_gaps(meson, mass, qp) : (uu=NaN, ss=NaN, min=NaN)
            meson_results[meson] = (mass=mass, gamma=gamma, converged=converged, residual=residual,
                                    root_quality=root_quality,
                                    root_diagnostics=root_diagnostics,
                                    root_sign_flipped=root_sign_flipped,
                                    threshold=thr, gaps=gaps)
        else
            thr = mott_threshold_mass(meson, qp)
            gapv = isfinite(mass) ? mott_gap(meson, mass, qp) : NaN
            meson_results[meson] = (mass=mass, gamma=gamma, converged=converged, residual=residual,
                                    root_quality=root_quality,
                                    root_diagnostics=root_diagnostics,
                                    root_sign_flipped=root_sign_flipped,
                                    threshold=thr, gap=gapv)
        end

        if isfinite(mass) && isfinite(gamma)
            meson_seed_out[meson] = Float64[mass, gamma]
        elseif seed_vec !== nothing && isfinite(seed_vec[1]) && isfinite(seed_vec[2])
            meson_seed_out[meson] = seed_vec
        end
    end

    _annotate_mixed_branch_scores(meson_results, qp, tp, Float64(k_norm))

    _joint_refine_mixed_pairs!(
        meson_results,
        qp,
        tp,
        Float64(k_norm),
        tracking_seed_in,
        mass_kwargs,
        effective_policy,
    )

    if force_global_fallback
        _apply_eta_prime_b2_post_guard!(
            meson_results,
            tracking_seed_in,
            qp,
            tp,
            Float64(k_norm),
            mass_kwargs,
            effective_policy,
        )
    end

    _apply_physical_pole_sign_convention!(meson_results, qp)

    _annotate_mixed_branch_scores(meson_results, qp, tp, Float64(k_norm))
    for meson in mesons
        _is_mixed_meson(meson) || continue
        haskey(meson_results, meson) || continue
        ent = meson_results[meson]
        diag = ent.root_diagnostics
        meson_results[meson] = merge(ent, (
            root_diagnostics=merge(diag, (
                post_joint_mass=Float64(ent.mass),
                post_joint_gamma=Float64(ent.gamma),
                post_joint_residual=Float64(ent.residual),
            )),
        ))
    end
    mixed_seed_tracking_out = nothing
    if mixed_branch_align === :identity
        _apply_identity_alignment!(meson_results)
    elseif mixed_branch_align === :identity_track_label_output
        mixed_seed_tracking_out = _apply_identity_tracking_label_output!(meson_results, tracking_seed_in)
    elseif mixed_branch_align === :strict_sign_binding
        mixed_seed_tracking_out = _build_tracking_state_strict_sign_binding(meson_results)
    elseif mixed_branch_align !== :label
        throw(ArgumentError("mixed_branch_align must be :label, :identity, :identity_track_label_output or :strict_sign_binding, got $mixed_branch_align"))
    end

    # B2 post-alignment label guard:
    # if previous plus branch was in high-gamma basin but eta_prime label output
    # drops to low-gamma while eta keeps a high-gamma candidate, swap labels back.
    if force_global_fallback && mixed_branch_align === :identity_track_label_output &&
       haskey(meson_results, :eta) && haskey(meson_results, :eta_prime)
        prev_plus = get(tracking_seed_in, :eta_plus, nothing)
        if prev_plus !== nothing && isfinite(prev_plus[2]) && abs(Float64(prev_plus[2])) >= 2.3
            eta_e = meson_results[:eta]
            etap_e = meson_results[:eta_prime]
            etap_g = abs(Float64(etap_e.gamma))
            eta_g = abs(Float64(eta_e.gamma))
            etap_r = Float64(etap_e.residual)
            eta_r = Float64(eta_e.residual)
            if isfinite(etap_g) && isfinite(eta_g) && etap_g < 2.0 && eta_g >= 2.3 &&
               isfinite(eta_r) && isfinite(etap_r) && eta_r <= etap_r + 1e-6
                diag_eta = merge(eta_e.root_diagnostics, (
                    b2_guard_applied=true,
                    governance_selection_reason=:b2_label_guard,
                ))
                diag_etap = merge(etap_e.root_diagnostics, (
                    b2_guard_applied=true,
                    governance_selection_reason=:b2_label_guard,
                ))
                meson_results[:eta] = merge(etap_e, (root_diagnostics=diag_etap,))
                meson_results[:eta_prime] = merge(eta_e, (root_diagnostics=diag_eta,))

                if mixed_seed_tracking_out !== nothing
                    mixed_seed_tracking_out[:eta_minus] = Float64[Float64(meson_results[:eta].mass), Float64(meson_results[:eta].gamma)]
                    mixed_seed_tracking_out[:eta_plus] = Float64[Float64(meson_results[:eta_prime].mass), Float64(meson_results[:eta_prime].gamma)]
                end
            end
        end
    end

    return (
        equilibrium=base,
        quark_params=quark_params,
        thermo_params=thermo_params,
        meson_results=meson_results,
        meson_seed_state=meson_seed_out,
        mixed_seed_tracking=mixed_seed_tracking_out,
        continuation_state=build_meson_continuation_state((
            equilibrium=base,
            meson_seed_state=meson_seed_out,
            mixed_seed_tracking=mixed_seed_tracking_out,
        )),
    )
end

end # module
