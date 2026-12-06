@inline function _mass_result_good(res, policy)::Bool
    res === nothing && return false
    isfinite(Float64(res.residual_norm)) || return false
    Float64(res.residual_norm) <= Float64(policy.residual_norm_max) || return false
    if Bool(policy.require_converged)
        return Bool(res.converged)
    end
    return true
end

function _solve_meson_mass_with_policy(
    meson::Symbol,
    qp::NamedTuple,
    tp::NamedTuple;
    k_norm::Float64,
    mass_kwargs::NamedTuple,
    policy::NamedTuple,
    experiment_mode::Symbol=:default,
    initial_seed::Union{Nothing,Vector{Float64}}=nothing,
    force_global_fallback::Bool=false,
)
    function candidate_from_result(method::Symbol, seed_source::Symbol, seed::Vector{Float64}, result)
        if result === nothing
            return (
                method=method,
                seed_source=seed_source,
                seed=copy(seed),
                mass=NaN,
                gamma=NaN,
                converged=false,
                residual_norm=Inf,
                hard_constraint_ok=false,
                failed_constraints=Symbol[:solver_failed],
                pressure=-Inf,
                selection_score=Inf,
                quality_tag=:bad,
            )
        end
        resid = Float64(result.residual_norm)
        conv = Bool(result.converged)
        ok = conv && isfinite(resid) && resid <= Float64(policy.residual_norm_max)
        return (
            method=method,
            seed_source=seed_source,
            seed=copy(seed),
            mass=Float64(result.mass),
            gamma=Float64(result.gamma),
            converged=conv,
            residual_norm=resid,
            hard_constraint_ok=ok,
            failed_constraints=(ok ? Symbol[] : Symbol[:meson_root_unqualified]),
            pressure=-Inf,
            # Rank candidates for one meson using the solver residual. Pair
            # refinement compares the branch scores of both mesons together.
            selection_score=(isfinite(resid) ? resid : Inf),
            quality_tag=(ok ? :good : (isfinite(resid) ? :degraded : :bad)),
        )
    end


    function run_once(method::Union{Nothing,Symbol}; m0::Float64, g0::Float64)
        extra_kwargs = method === nothing ? mass_kwargs : merge(mass_kwargs, (method=method,))
        return try
            solve_meson_mass(meson, qp, tp;
                k_norm=k_norm,
                initial_mass=m0,
                initial_gamma=g0,
                extra_kwargs...,
            )
        catch err
            is_numerical_failure(err) || rethrow()
            nothing
        end
    end

    if initial_seed !== nothing
        if experiment_mode === :fortran_track
            m0 = initial_seed[1] * 1.001
            g0 = max(initial_seed[2] * 1.001, 0.0)
            seed_res = run_once(nothing; m0=m0, g0=g0)
            if seed_res === nothing
                diag = (selected_method=:fortran_track, selected_attempt=0, attempts=NamedTuple[])
                return nothing, :bad, nothing, diag
            end
            attempt = (
                method=:fortran_track,
                seed_source=:seed,
                converged=Bool(seed_res.converged),
                residual_norm=Float64(seed_res.residual_norm),
                quality_tag=_mass_result_good(seed_res, policy) ? :good : :bad,
                score=NaN,
            )
            diag = (selected_method=:fortran_track, selected_attempt=1, attempts=[attempt])
            if _mass_result_good(seed_res, policy)
                return seed_res, :good, Float64[seed_res.mass, seed_res.gamma], diag
            end
            return seed_res, :bad, Float64[seed_res.mass, seed_res.gamma], diag
        end
    end

    solve_once_callback(method::Symbol, seed::Vector{Float64}) =
        run_once(method; m0=seed[1], g0=max(seed[2], 0.0))

    guess = default_meson_mass_guess(meson, qp)
    seed0 = initial_seed === nothing ? Float64[guess, 0.0] : Float64[initial_seed[1], initial_seed[2]]

    root_policy = RootPolicy(
        primary_method=:newton,
        fallback_method=:trust_region,
        use_fallback=Bool(policy.use_trust_region_fallback),
        use_multiseed=true,
        residual_norm_max=Float64(policy.residual_norm_max),
        require_converged=Bool(policy.require_converged),
        diagnostics_level=:basic,
    )

    solved = solve_root_with_policy(solve_once_callback, seed0; policy=root_policy)
    root_quality = solved.quality_tag
    diag_attempts = map(solved.diagnostics.attempts) do a
        (
            method=a.method,
            seed_source=a.seed_source,
            converged=a.converged,
            residual_norm=a.residual_norm,
            quality_tag=a.quality_tag,
            score=a.score,
        )
    end

    selected_method = solved.diagnostics.attempts[solved.diagnostics.selected_attempt].method
    selected_seed = Float64[solved.x[1], solved.x[2]]
    selected = run_once(selected_method; m0=selected_seed[1], g0=max(selected_seed[2], 0.0))

    if selected === nothing
        if isfinite(solved.x[1]) && isfinite(solved.x[2])
            selected = (
                mass=Float64(solved.x[1]),
                gamma=Float64(solved.x[2]),
                converged=Bool(solved.converged),
                residual_norm=Float64(solved.residual_norm),
                solution=nothing,
            )
        end
    end

    governance_probe = _governed_probe_candidates(meson, qp, policy, initial_seed, force_global_fallback,
        run_once, candidate_from_result, selected, seed0, selected_seed, root_quality)

    if governance_probe !== nothing && governance_probe.probe_selected_result !== nothing
        probe_selected = governance_probe.probe_selected_result
        probe_good = _mass_result_good(probe_selected, policy)
        current_good = selected === nothing ? false : _mass_result_good(selected, policy)
        probe_resid = Float64(probe_selected.residual_norm)
        current_resid = selected === nothing ? Inf : Float64(selected.residual_norm)
        if (probe_good && !current_good) || (probe_good == current_good && isfinite(probe_resid) && (!isfinite(current_resid) || probe_resid < current_resid))
            selected = probe_selected
            selected_method = governance_probe.selected_method
            selected_seed = governance_probe.selected_seed
            root_quality = _mass_result_good(selected, policy) ? :good : :degraded
        end
    end

    root_diag = (
        selected_method=selected_method,
        selected_attempt=solved.diagnostics.selected_attempt,
        attempts=diag_attempts,
        governance_candidate_count=(governance_probe === nothing ? 0 : governance_probe.candidate_count),
        governance_selection_reason=(governance_probe === nothing ? :none : governance_probe.selection_reason),
        second_pass_triggered=(governance_probe === nothing ? false : governance_probe.second_pass_triggered),
        second_pass_candidate_count=(governance_probe === nothing ? 0 : governance_probe.second_pass_candidate_count),
        nudged_restart_applied=(governance_probe === nothing ? false : governance_probe.nudged_restart_applied),
        roi_rescue_attempted=(governance_probe === nothing ? false : governance_probe.roi_rescue_attempted),
        roi_rescue_applied=(governance_probe === nothing ? false : governance_probe.roi_rescue_applied),
        roi_rescue_candidate_count=(governance_probe === nothing ? 0 : governance_probe.roi_rescue_candidate_count),
        global_fallback_attempted=(governance_probe === nothing ? false : governance_probe.global_fallback_attempted),
        global_fallback_applied=(governance_probe === nothing ? false : governance_probe.global_fallback_applied),
        global_fallback_candidate_count=(governance_probe === nothing ? 0 : governance_probe.global_fallback_candidate_count),
        continuity_penalty_weight=(governance_probe === nothing ? 0.0 : governance_probe.continuity_penalty_weight),
        continuity_penalty_distance=(governance_probe === nothing ? Inf : governance_probe.continuity_penalty_distance),
        second_pass_eta_prime_fine_gamma=(governance_probe === nothing ? false : governance_probe.second_pass_eta_prime_fine_gamma),
        continuity_guard_applied=(governance_probe === nothing ? false : governance_probe.continuity_guard_applied),
        b2_guard_applied=(governance_probe === nothing ? false : governance_probe.b2_guard_applied),
        pre_joint_mass=(selected === nothing ? NaN : Float64(selected.mass)),
        pre_joint_gamma=(selected === nothing ? NaN : Float64(selected.gamma)),
        pre_joint_residual=(selected === nothing ? Inf : Float64(selected.residual_norm)),
        post_joint_mass=(selected === nothing ? NaN : Float64(selected.mass)),
        post_joint_gamma=(selected === nothing ? NaN : Float64(selected.gamma)),
        post_joint_residual=(selected === nothing ? Inf : Float64(selected.residual_norm)),
        joint_pair_refine_applied=false,
        joint_pair_objective=Inf,
        joint_pair_candidate_count=0,
        joint_pair_selection_reason=:none,
    )

    if selected === nothing
        return nothing, root_quality, nothing, root_diag
    end

    out_seed = (isfinite(selected.mass) && isfinite(selected.gamma)) ? Float64[selected.mass, selected.gamma] : nothing
    return selected, root_quality, out_seed, root_diag
end

@inline function _unique_positive_candidates(vals::Vector{Float64})
    out = Float64[]
    for v in vals
        isfinite(v) || continue
        v > 0 || continue
        any(x -> abs(x - v) ≤ 1e-12, out) && continue
        push!(out, v)
    end
    return out
end

function _solve_meson_mass_with_retries(
    meson::Symbol,
    quark_params,
    thermo_params;
    k_norm::Float64,
    mass_kwargs::NamedTuple,
)
    qp = normalize_quark_params(quark_params)
    tp = normalize_thermo_params(thermo_params)

    # 基础阈值：用于构造更稳健的初值候选。
    thr = if _is_mixed_meson(meson)
        mott_threshold_masses(meson, qp).min
    else
        mott_threshold_mass(meson, qp)
    end

    guess = default_meson_mass_guess(meson, qp)
    mass_candidates = _unique_positive_candidates(Float64[
        guess,
        0.7 * guess,
        0.4 * guess,
        0.2 * guess,
        0.7 * thr,
        0.4 * thr,
        0.2 * thr,
        thr,
        0.7,
        1.0,
    ])

    gamma_candidates = Float64[0.0, 1e-6, 1e-4]

    best = nothing
    best_resid = Inf

    for m0 in mass_candidates
        for g0 in gamma_candidates
            res = try
                solve_meson_mass(meson, qp, tp;
                    k_norm=k_norm,
                    initial_mass=m0,
                    initial_gamma=g0,
                    mass_kwargs...,
                )
            catch err
                is_numerical_failure(err) || rethrow()
                nothing
            end
            res === nothing && continue

            resid = Float64(res.residual_norm)
            if isfinite(resid) && resid < best_resid
                best = res
                best_resid = resid
            end
            if Bool(res.converged)
                return res
            end
        end
    end

    return best
end
