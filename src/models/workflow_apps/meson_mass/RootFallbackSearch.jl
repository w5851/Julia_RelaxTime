function _governed_probe_candidates(
    meson, qp, policy, initial_seed, force_global_fallback,
    run_once, candidate_from_result, selected,
    seed0::Vector{Float64}, selected_seed::Vector{Float64}, selected_quality::Symbol,
)
    selected_quality == :good && return nothing

    continuity_seed = initial_seed
    continuity_weight_base = 0.02
    continuity_weight_active = continuity_weight_base
    second_pass_eta_prime_fine_gamma = false
    continuity_guard_applied = false

    @inline function continuity_distance_from_seed(mass::Float64, gamma::Float64)
        continuity_seed === nothing && return Inf
        (isfinite(mass) && isfinite(gamma)) || return Inf
        return hypot(mass - continuity_seed[1], gamma - continuity_seed[2])
    end

    @inline function continuity_distance_from_candidate(c)
        continuity_seed === nothing && return Inf
        m = Float64(get(c, :mass, NaN))
        g = Float64(get(c, :gamma, NaN))
        if !(isfinite(m) && isfinite(g))
            return Inf
        end
        return continuity_distance_from_seed(m, g)
    end

    m0 = seed0[1]
    extra_seeds = Vector{Vector{Float64}}()
    push!(extra_seeds, copy(seed0))
    push!(extra_seeds, copy(selected_seed))
    push!(extra_seeds, Float64[max(m0 * 0.7, 1e-6), 0.0])
    push!(extra_seeds, Float64[max(m0 * 1.3, 1e-6), 0.0])
    push!(extra_seeds, Float64[max(m0, 1e-6), 0.05])

    if _is_mixed_meson(meson)
        thr = mott_threshold_masses(meson, qp).min
        base = abs(selected_seed[1])
        push!(extra_seeds, Float64[max(base, 1e-6), 0.0])
        push!(extra_seeds, Float64[max(base * 0.9, 1e-6), 0.0])
        push!(extra_seeds, Float64[max(base * 1.1, 1e-6), 0.0])
        push!(extra_seeds, Float64[max(thr, 1e-6), 0.0])
        push!(extra_seeds, Float64[max(thr * 0.9, 1e-6), 0.0])
        push!(extra_seeds, Float64[max(thr * 1.1, 1e-6), 0.0])
    end

    uniq = Vector{Vector{Float64}}()
    seen = Set{String}()
    for s in extra_seeds
        key = join(round.(s; digits=8), ",")
        key in seen && continue
        push!(uniq, s)
        push!(seen, key)
    end

    raw_candidates = NamedTuple[]
    for s in uniq
        for method in (:newton, :trust_region)
            r = run_once(method; m0=s[1], g0=max(s[2], 0.0))
            push!(raw_candidates, candidate_from_result(method, :governed_probe, s, r))
        end
    end

    selector_input = map(enumerate(raw_candidates)) do (i, c)
        (
            converged=c.converged,
            pressure=c.pressure,
            residual_norm=c.residual_norm,
            hard_constraint_ok=c.hard_constraint_ok,
            failed_constraints=c.failed_constraints,
            seed_index=i,
            selection_score=c.selection_score,
            quality_tag=c.quality_tag,
            method=c.method,
            seed_source=c.seed_source,
            mass=c.mass,
            gamma=c.gamma,
        )
    end

    selector_fn = if _is_mixed_meson(meson)
        candidates -> begin
            eligible = [i for i in eachindex(candidates) if Bool(candidates[i].hard_constraint_ok)]
            search = isempty(eligible) ? collect(eachindex(candidates)) : eligible
            seed_mass_ref = abs(seed0[1])
            w_mass = 0.02
            w_gamma = 0.005
            w_cont = continuity_weight_active

            candidate_primary_metric(c) = begin
                s = Float64(c.selection_score)
                r = isfinite(s) ? s : Inf
                if isempty(eligible)
                    m = abs(Float64(get(c, :mass, NaN)))
                    g = abs(Float64(get(c, :gamma, NaN)))
                    if isfinite(m)
                        r += w_mass * abs(m - seed_mass_ref)
                    end
                    if isfinite(g)
                        r += w_gamma * g
                    end
                    d = continuity_distance_from_candidate(c)
                    if isfinite(d)
                        r += w_cont * d
                    end
                end
                return r
            end

            candidate_cont_metric(c) = continuity_distance_from_candidate(c)

            best_i = search[1]
            for i in search[2:end]
                ci = candidates[i]
                cb = candidates[best_i]
                si = candidate_primary_metric(ci)
                sb = candidate_primary_metric(cb)
                di = candidate_cont_metric(ci)
                db = candidate_cont_metric(cb)
                ri = Float64(ci.residual_norm)
                rb = Float64(cb.residual_norm)
                if (isfinite(si) && isfinite(sb) && si < sb) ||
                   (isfinite(si) && !isfinite(sb)) ||
                   (si == sb && isfinite(di) && isfinite(db) && di < db) ||
                   (si == sb && di == db && ri < rb)
                    best_i = i
                end
            end
            (
                selected_index=best_i,
                selected_candidate=candidates[best_i],
                # Keep the existing diagnostic label for the mixed selector.
                selection_reason=(isempty(eligible) ? :no_candidate_passed_constraints : :mixed_branch_score_min),
            )
        end
    else
        select_residual_min_candidate
    end

    governance_selected = execute_governance_selector(
        selector_input;
        selector=selector_fn,
        residual_norm_max=Float64(policy.residual_norm_max),
        require_converged=Bool(policy.require_converged),
    )

    second_pass_triggered = false
    second_pass_candidate_count = 0
    nudged_restart_applied = false
    roi_rescue_attempted = false
    roi_rescue_applied = false
    roi_rescue_candidate_count = 0
    global_fallback_attempted = false
    global_fallback_applied = false
    global_fallback_candidate_count = 0
    b2_guard_applied = false

    if _is_mixed_meson(meson) && governance_selected.selection_reason === :no_candidate_passed_constraints
        second_pass_triggered = true
        extra2 = Vector{Vector{Float64}}()

        thr2 = mott_threshold_masses(meson, qp).min
        mbase = abs(selected_seed[1])
        gbase = abs(selected_seed[2])
        centers = Float64[]
        append!(centers, (mbase, mbase * 0.95, mbase * 1.05, thr2, thr2 * 0.95, thr2 * 1.05))
        if continuity_seed !== nothing
            mcont = abs(continuity_seed[1])
            append!(centers, (mcont, mcont * 0.95, mcont * 1.05))
        end
        gammas = Float64[0.0, max(gbase, 0.0), max(gbase * 0.6, 0.0), max(gbase * 1.2, 0.0), 0.05, 0.15]

        if meson === :eta_prime
            second_pass_eta_prime_fine_gamma = true
            append!(gammas, [
                0.8,
                1.0,
                1.2,
                1.4,
                1.6,
                1.8,
                2.0,
                2.2,
                2.4,
                2.6,
                2.8,
            ])
        end

        for mc in centers, gc in gammas
            push!(extra2, Float64[max(mc, 1e-6), max(gc, 0.0)])
        end

        uniq2 = Vector{Vector{Float64}}()
        seen2 = Set{String}()
        for s in extra2
            key = join(round.(s; digits=8), ",")
            key in seen2 && continue
            push!(uniq2, s)
            push!(seen2, key)
        end

        raw_candidates_2 = NamedTuple[]
        for s in uniq2
            for method in (:newton, :trust_region)
                r = run_once(method; m0=s[1], g0=max(s[2], 0.0))
                push!(raw_candidates_2, candidate_from_result(method, :governed_second_pass, s, r))
            end
        end

        second_pass_candidate_count = length(raw_candidates_2)
        if second_pass_candidate_count > 0
            append!(raw_candidates, raw_candidates_2)

            sel_resid = selected === nothing ? Inf : Float64(selected.residual_norm)
            if isfinite(sel_resid)
                continuity_weight_active = continuity_weight_base * (1.0 + clamp(sel_resid / Float64(policy.residual_norm_max), 0.0, 5.0))
            else
                continuity_weight_active = continuity_weight_base * 6.0
            end

            selector_input = map(enumerate(raw_candidates)) do (i, c)
                (
                    converged=c.converged,
                    pressure=c.pressure,
                    residual_norm=c.residual_norm,
                    hard_constraint_ok=c.hard_constraint_ok,
                    failed_constraints=c.failed_constraints,
                    seed_index=i,
                    selection_score=c.selection_score,
                    quality_tag=c.quality_tag,
                    method=c.method,
                    seed_source=c.seed_source,
                    mass=c.mass,
                    gamma=c.gamma,
                )
            end

            governance_selected = execute_governance_selector(
                selector_input;
                selector=selector_fn,
                residual_norm_max=Float64(policy.residual_norm_max),
                require_converged=Bool(policy.require_converged),
            )
        end

        # Minimal solver-side nudge restart to escape local attraction basin.
        # Keep this constrained to mixed/no-candidate scenario only.
        chosen_idx0 = Int(governance_selected.selected_index)
        chosen0 = raw_candidates[chosen_idx0]
        base_m = Float64(chosen0.mass)
        base_g = Float64(chosen0.gamma)
        if isfinite(base_m) && isfinite(base_g)
            nudges = (
                (0.15, 0.8),
                (0.20, 0.8),
                (0.25, 0.9),
                (0.25, 1.0),
            )
            nudge_candidates = NamedTuple[]
            for (dm, dg) in nudges
                m0n = max(base_m + dm, 1e-6)
                g0n = max(base_g + dg, 0.0)
                for method in (:trust_region, :newton)
                    rn = run_once(method; m0=m0n, g0=g0n)
                    push!(nudge_candidates, candidate_from_result(method, :nudge_restart, Float64[m0n, g0n], rn))
                end
            end
            if !isempty(nudge_candidates)
                append!(raw_candidates, nudge_candidates)
                selector_input = map(enumerate(raw_candidates)) do (i, c)
                    (
                        converged=c.converged,
                        pressure=c.pressure,
                        residual_norm=c.residual_norm,
                        hard_constraint_ok=c.hard_constraint_ok,
                        failed_constraints=c.failed_constraints,
                        seed_index=i,
                        selection_score=c.selection_score,
                        quality_tag=c.quality_tag,
                        method=c.method,
                        seed_source=c.seed_source,
                        mass=c.mass,
                        gamma=c.gamma,
                    )
                end
                governance_selected_2 = execute_governance_selector(
                    selector_input;
                    selector=selector_fn,
                    residual_norm_max=Float64(policy.residual_norm_max),
                    require_converged=Bool(policy.require_converged),
                )
                if governance_selected_2.selected_index != governance_selected.selected_index
                    nudged_restart_applied = true
                end
                governance_selected = governance_selected_2
            end
        end

        chosen_idx_roi_base = Int(governance_selected.selected_index)
        chosen_roi_base = raw_candidates[chosen_idx_roi_base]
        chosen_roi_resid = Float64(chosen_roi_base.residual_norm)
        if meson === :eta_prime && isfinite(chosen_roi_resid) && chosen_roi_resid >= 0.015
            roi_rescue_attempted = true
            roi_m_grid = range(2.82, 2.92; length=5)
            roi_g_grid = range(2.30, 2.50; length=5)
            roi_candidates = NamedTuple[]
            for m0n in roi_m_grid, g0n in roi_g_grid
                for method in (:trust_region, :newton)
                    rn = run_once(method; m0=Float64(m0n), g0=Float64(g0n))
                    push!(roi_candidates, candidate_from_result(method, :roi_rescue, Float64[m0n, g0n], rn))
                end
            end
            roi_rescue_candidate_count = length(roi_candidates)
            if roi_rescue_candidate_count > 0
                append!(raw_candidates, roi_candidates)
                old_c = raw_candidates[Int(governance_selected.selected_index)]
                old_score = Float64(old_c.selection_score)
                old_resid = Float64(old_c.residual_norm)
                old_cont = continuity_distance_from_candidate(old_c)
                best_roi_idx = 0
                best_roi_score = Inf
                for (i, c) in enumerate(raw_candidates)
                    get(c, :seed_source, :unknown) === :roi_rescue || continue
                    s = Float64(c.selection_score)
                    isfinite(s) || continue
                    if s < best_roi_score
                        best_roi_score = s
                        best_roi_idx = i
                    end
                end

                if best_roi_idx > 0
                    new_c = raw_candidates[best_roi_idx]
                    new_score = Float64(new_c.selection_score)
                    new_resid = Float64(new_c.residual_norm)
                    new_cont = continuity_distance_from_candidate(new_c)

                    better_score = isfinite(new_score) && (!isfinite(old_score) || new_score + 1e-12 < old_score)
                    continuity_ok = (!isfinite(old_cont) || !isfinite(new_cont) || new_cont <= 3.0 * old_cont || (isfinite(old_resid) && isfinite(new_resid) && new_resid <= 0.9 * old_resid))
                    residual_ok = !isfinite(new_resid) || !isfinite(old_resid) || new_resid <= old_resid + 0.01

                    if better_score && continuity_ok && residual_ok
                        if best_roi_idx != governance_selected.selected_index
                            roi_rescue_applied = true
                        end
                        governance_selected = (
                            selected_index=best_roi_idx,
                            selected_candidate=raw_candidates[best_roi_idx],
                            selection_reason=:roi_rescue_objective_min,
                        )
                    end
                end
            end
        end

        chosen_idx_global_base = Int(governance_selected.selected_index)
        chosen_global_base = raw_candidates[chosen_idx_global_base]
        chosen_global_resid = Float64(chosen_global_base.residual_norm)
        if meson === :eta_prime && ((isfinite(chosen_global_resid) && chosen_global_resid >= 0.03) || force_global_fallback)
            global_fallback_attempted = true
            global_candidates = NamedTuple[]
            # Keep the existing midpoint retry and its diagnostic source label.
            m0, g0 = 2.75, 1.5
            for method in (:trust_region, :newton)
                rn = run_once(method; m0=m0, g0=g0)
                push!(global_candidates, candidate_from_result(method, :global_fallback_bbo, Float64[m0, g0], rn))
            end
            global_fallback_candidate_count = length(global_candidates)
            if global_fallback_candidate_count > 0
                old_c = raw_candidates[Int(governance_selected.selected_index)]
                old_resid = Float64(old_c.residual_norm)
                old_cont = continuity_distance_from_candidate(old_c)
                best_idx = 0
                best_score = Inf
                for (i, c) in enumerate(global_candidates)
                    resid = Float64(c.selection_score)
                    isfinite(resid) || continue
                    cont = continuity_distance_from_candidate(c)
                    score = resid + (isfinite(cont) ? 0.01 * cont : 0.0)
                    if score < best_score
                        best_score = score
                        best_idx = i
                    end
                end
                if best_idx > 0
                    best_c = global_candidates[best_idx]
                    new_resid = Float64(best_c.residual_norm)
                    new_cont = continuity_distance_from_candidate(best_c)
                    better = isfinite(new_resid) && (!isfinite(old_resid) || new_resid + 1e-12 < old_resid)
                    continuity_ok = (!isfinite(old_cont) || !isfinite(new_cont) || new_cont <= 3.0 * old_cont || new_resid <= 0.8 * old_resid)
                    if better && continuity_ok
                        push!(raw_candidates, best_c)
                        governance_selected = (
                            selected_index=length(raw_candidates),
                            selected_candidate=best_c,
                            selection_reason=:global_fallback_min,
                        )
                        global_fallback_applied = true
                    end
                end
            end
        end
    end

    chosen_idx = Int(governance_selected.selected_index)
    chosen = raw_candidates[chosen_idx]

    if _is_mixed_meson(meson) && continuity_seed !== nothing
        chosen_dist = continuity_distance_from_candidate(chosen)
        if isfinite(chosen_dist)
            filtered = [(i, c) for (i, c) in enumerate(raw_candidates) if isfinite(continuity_distance_from_candidate(c))]
            if !isempty(filtered)
                dists = [(i=i, d=continuity_distance_from_candidate(c)) for (i, c) in filtered]
                best = dists[1]
                for t in dists[2:end]
                    if t.d < best.d
                        best = t
                    end
                end
                min_dist = best.d
                min_dist_idx = best.i
                dist_ratio = chosen_dist / max(min_dist, 1e-12)
                if dist_ratio > 3.0
                    alt = raw_candidates[min_dist_idx]
                    alt_resid = Float64(alt.residual_norm)
                    chosen_resid = Float64(chosen.residual_norm)
                    if isfinite(alt_resid) && isfinite(chosen_resid) && alt_resid <= 5.0 * chosen_resid
                        chosen = alt
                        chosen_idx = min_dist_idx
                        continuity_guard_applied = true
                    end
                end
            end
        end
    end

    if force_global_fallback && meson === :eta_prime && continuity_seed !== nothing
        prev_g = abs(Float64(continuity_seed[2]))
        chosen_g = abs(Float64(chosen.gamma))
        if isfinite(prev_g) && isfinite(chosen_g) && prev_g >= 2.3 && chosen_g < 2.0
            b2_candidates = NamedTuple[]
            seed_b2 = Float64[max(continuity_seed[1], 1e-6), max(continuity_seed[2], 0.0)]
            for method in (:trust_region, :newton)
                rb2 = run_once(method; m0=seed_b2[1], g0=seed_b2[2])
                push!(b2_candidates, candidate_from_result(method, :b2_continuity_guard, seed_b2, rb2))
            end

            best_i = 0
            best_resid = Inf
            for (i, c) in enumerate(b2_candidates)
                g = abs(Float64(c.gamma))
                r = Float64(c.residual_norm)
                (isfinite(g) && isfinite(r) && g >= 2.3) || continue
                if r < best_resid
                    best_resid = r
                    best_i = i
                end
            end

            if best_i > 0
                chosen_resid = Float64(chosen.residual_norm)
                if isfinite(best_resid) && (!isfinite(chosen_resid) || best_resid <= chosen_resid + 1e-6)
                    append!(raw_candidates, b2_candidates)
                    chosen_idx = length(raw_candidates) - length(b2_candidates) + best_i
                    chosen = raw_candidates[chosen_idx]
                    governance_selected = (
                        selected_index=chosen_idx,
                        selected_candidate=chosen,
                        selection_reason=:b2_continuity_guard,
                    )
                    b2_guard_applied = true
                end
            end
        end
    end

    chosen_result = run_once(chosen.method; m0=chosen.seed[1], g0=max(chosen.seed[2], 0.0))
    return (
        probe_selected_result=chosen_result,
        selected_method=chosen.method,
        selected_seed=chosen.seed,
        selection_reason=governance_selected.selection_reason,
        candidate_count=length(raw_candidates),
        second_pass_triggered=second_pass_triggered,
        second_pass_candidate_count=second_pass_candidate_count,
        nudged_restart_applied=nudged_restart_applied,
        roi_rescue_attempted=roi_rescue_attempted,
        roi_rescue_applied=roi_rescue_applied,
        roi_rescue_candidate_count=roi_rescue_candidate_count,
        global_fallback_attempted=global_fallback_attempted,
        global_fallback_applied=global_fallback_applied,
        global_fallback_candidate_count=global_fallback_candidate_count,
        b2_guard_applied=b2_guard_applied,
        continuity_penalty_weight=continuity_weight_active,
        continuity_penalty_distance=continuity_distance_from_seed(Float64(chosen.mass), Float64(chosen.gamma)),
        second_pass_eta_prime_fine_gamma=second_pass_eta_prime_fine_gamma,
        continuity_guard_applied=continuity_guard_applied,
    )
end
