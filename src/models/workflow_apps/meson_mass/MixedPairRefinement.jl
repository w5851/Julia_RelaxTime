@inline function _quality_from_residual_and_converged(residual::Float64, converged::Bool, policy)
    if converged && isfinite(residual) && residual <= Float64(policy.residual_norm_max)
        return :good
    elseif isfinite(residual)
        return :degraded
    end
    return :bad
end

function _collect_joint_mixed_candidates(
    meson::Symbol,
    current_entry,
    prev_seed::Union{Nothing,Vector{Float64}},
    qp::NamedTuple,
    tp::NamedTuple,
    k_norm::Float64,
    mass_kwargs::NamedTuple,
    policy::NamedTuple,
)
    seeds = Vector{Vector{Float64}}()
    if isfinite(Float64(current_entry.mass)) && isfinite(Float64(current_entry.gamma))
        push!(seeds, Float64[Float64(current_entry.mass), max(Float64(current_entry.gamma), 0.0)])
    end
    if prev_seed !== nothing
        push!(seeds, Float64[Float64(prev_seed[1]), max(Float64(prev_seed[2]), 0.0)])
    end

    thr = mott_threshold_masses(meson, qp).min
    for s in (0.9, 1.0, 1.1)
        push!(seeds, Float64[max(thr * s, 1e-6), 0.0])
    end

    if meson === :eta_prime
        xi = Float64(tp.ξ)
        T_MeV = Float64(tp.T) * ħc_MeV_fm
        resid0 = Float64(current_entry.residual)
        if xi <= -0.25 && 240.0 <= T_MeV <= 260.0 && isfinite(resid0) && resid0 >= 0.03
            for m0 in range(2.82, 2.92; length=5), g0 in range(2.30, 2.50; length=5)
                push!(seeds, Float64[m0, g0])
            end
        end
    end

    uniq = Vector{Vector{Float64}}()
    seen = Set{String}()
    for s in seeds
        key = join(round.(s; digits=8), ",")
        key in seen && continue
        push!(uniq, s)
        push!(seen, key)
    end

    candidates = NamedTuple[]

    push!(candidates, (
        mass=Float64(current_entry.mass),
        gamma=Float64(current_entry.gamma),
        residual=Float64(current_entry.residual),
        converged=Bool(current_entry.converged),
        quality=Symbol(current_entry.root_quality),
        method=:current,
        seed=nothing,
        score_plus=Float64(current_entry.branch_score_plus),
        score_minus=Float64(current_entry.branch_score_minus),
        source=:current,
    ))

    for s in uniq
        for method in (:newton, :trust_region)
            rr = try
                solve_meson_mass(
                    meson,
                    qp,
                    tp;
                    k_norm=k_norm,
                    initial_mass=s[1],
                    initial_gamma=max(s[2], 0.0),
                    merge(mass_kwargs, (method=method,))...,
                )
            catch err
                is_numerical_failure(err) || rethrow()
                nothing
            end
            rr === nothing && continue
            resid = Float64(rr.residual_norm)
            mass = Float64(rr.mass)
            gamma = Float64(rr.gamma)
            splus, sminus = _mixed_branch_scores(meson, mass, gamma, qp, tp, k_norm)
            push!(candidates, (
                mass=mass,
                gamma=gamma,
                residual=resid,
                converged=Bool(rr.converged),
                quality=_quality_from_residual_and_converged(resid, Bool(rr.converged), policy),
                method=method,
                seed=copy(s),
                score_plus=splus,
                score_minus=sminus,
                source=:joint_probe,
            ))
        end
    end

    return candidates
end

function _joint_refine_mixed_pairs!(
    meson_results::Dict{Symbol,NamedTuple},
    qp::NamedTuple,
    tp::NamedTuple,
    k_norm::Float64,
    tracking_seed_in::Dict{Symbol,Vector{Float64}},
    mass_kwargs::NamedTuple,
    policy::NamedTuple,
)
    for pair in ((:eta, :eta_prime), (:sigma, :sigma_prime))
        m_minus, m_plus = pair
        (haskey(meson_results, m_minus) && haskey(meson_results, m_plus)) || continue

        e_minus = meson_results[m_minus]
        e_plus = meson_results[m_plus]
        both_good = (e_minus.root_quality === :good) && (e_plus.root_quality === :good)
        both_good && continue

        minus_key, plus_key = _tracking_keys_for_mixed_pair(m_minus)
        prev_minus = get(tracking_seed_in, minus_key, nothing)
        prev_plus = get(tracking_seed_in, plus_key, nothing)

        cand_minus = _collect_joint_mixed_candidates(
            m_minus,
            e_minus,
            prev_minus,
            qp,
            tp,
            k_norm,
            mass_kwargs,
            policy,
        )
        cand_plus = _collect_joint_mixed_candidates(
            m_plus,
            e_plus,
            prev_plus,
            qp,
            tp,
            k_norm,
            mass_kwargs,
            policy,
        )

        if isempty(cand_minus) || isempty(cand_plus)
            continue
        end

        w_branch = 1.0
        w_cont = 0.05
        w_phys = 0.5

        xi_local = tp.ξ
        T_local_MeV = tp.T * ħc_MeV_fm
        roi_pair_mode = (m_minus === :eta && m_plus === :eta_prime && xi_local <= -0.25 && 240.0 <= T_local_MeV <= 260.0 && isfinite(Float64(e_plus.residual)) && Float64(e_plus.residual) >= 0.03)
        w_roi = 20.0

        combo_cost(cminus, cplus) = begin
            branch = w_branch * (Float64(cminus.score_minus) + Float64(cplus.score_plus))
            cont = 0.0
            if prev_minus !== nothing
                cont += hypot(Float64(cminus.mass) - prev_minus[1], Float64(cminus.gamma) - prev_minus[2])
            end
            if prev_plus !== nothing
                cont += hypot(Float64(cplus.mass) - prev_plus[1], Float64(cplus.gamma) - prev_plus[2])
            end
            cont *= w_cont
            pen = 0.0
            for c in (cminus, cplus)
                if c.quality !== :good
                    pen += 5.0 + min(max(Float64(c.residual), 0.0), 1.0) * 10.0
                end
                pen += 0.02 * abs(Float64(c.gamma))
            end
            if prev_plus !== nothing
                gprev = abs(prev_plus[2])
                gnow = abs(Float64(cplus.gamma))
                pen += 0.8 * abs(gnow - gprev)
            end
            if roi_pair_mode
                m = Float64(cplus.mass)
                g = Float64(cplus.gamma)
                roi_dist = _distance_to_box(m, 2.82, 2.92) + _distance_to_box(g, 2.30, 2.50)
                pen += w_roi * roi_dist
            end
            pen *= w_phys
            return branch + cont + pen
        end

        best = (J=Inf, cminus=nothing, cplus=nothing)
        total_combo = 0
        for cminus in cand_minus
            for cplus in cand_plus
                total_combo += 1
                J = combo_cost(cminus, cplus)
                if isfinite(J) && J < best.J
                    best = (J=J, cminus=cminus, cplus=cplus)
                end
            end
        end

        b2_guard_applied = false
        if m_minus === :eta && m_plus === :eta_prime && prev_plus !== nothing && !(best.cplus === nothing)
            prev_g = abs(Float64(prev_plus[2]))
            best_g = abs(Float64(best.cplus.gamma))
            if prev_g >= 2.3 && best_g < 2.0
                alt = (J=Inf, cminus=nothing, cplus=nothing)
                for cminus in cand_minus
                    for cplus in cand_plus
                        gnow = abs(Float64(cplus.gamma))
                        gnow >= 2.3 || continue
                        J = combo_cost(cminus, cplus)
                        if isfinite(J) && J < alt.J
                            alt = (J=J, cminus=cminus, cplus=cplus)
                        end
                    end
                end
                if !(alt.cplus === nothing) && isfinite(alt.J) && alt.J <= best.J + 5.0
                    best = alt
                    b2_guard_applied = true
                end
            end
        end

        current_J = combo_cost(cand_minus[1], cand_plus[1])
        if !(best.cminus === nothing || best.cplus === nothing) && isfinite(best.J) && best.J + 1e-12 < current_J
            cminus = best.cminus
            cplus = best.cplus

            thr_minus = mott_threshold_masses(m_minus, qp)
            gaps_minus = mott_gaps(m_minus, Float64(cminus.mass), qp)
            diag_minus = merge(e_minus.root_diagnostics, (
                selected_method=Symbol(cminus.method),
                governance_selection_reason=:joint_pair_objective_min,
                joint_pair_refine_applied=true,
                joint_pair_objective=Float64(best.J),
                joint_pair_candidate_count=total_combo,
                joint_pair_selection_reason=(roi_pair_mode ? :pair_min_roi : :pair_min),
                b2_guard_applied=b2_guard_applied,
            ))
            meson_results[m_minus] = merge(e_minus, (
                mass=Float64(cminus.mass),
                gamma=Float64(cminus.gamma),
                converged=Bool(cminus.converged),
                residual=Float64(cminus.residual),
                root_quality=Symbol(cminus.quality),
                root_diagnostics=diag_minus,
                threshold=thr_minus,
                gaps=gaps_minus,
            ))

            thr_plus = mott_threshold_masses(m_plus, qp)
            gaps_plus = mott_gaps(m_plus, Float64(cplus.mass), qp)
            diag_plus = merge(e_plus.root_diagnostics, (
                selected_method=Symbol(cplus.method),
                governance_selection_reason=:joint_pair_objective_min,
                joint_pair_refine_applied=true,
                joint_pair_objective=Float64(best.J),
                joint_pair_candidate_count=total_combo,
                joint_pair_selection_reason=(roi_pair_mode ? :pair_min_roi : :pair_min),
                b2_guard_applied=b2_guard_applied,
            ))
            meson_results[m_plus] = merge(e_plus, (
                mass=Float64(cplus.mass),
                gamma=Float64(cplus.gamma),
                converged=Bool(cplus.converged),
                residual=Float64(cplus.residual),
                root_quality=Symbol(cplus.quality),
                root_diagnostics=diag_plus,
                threshold=thr_plus,
                gaps=gaps_plus,
            ))
        end
    end
end

function _apply_eta_prime_b2_post_guard!(
    meson_results::Dict{Symbol,NamedTuple},
    tracking_seed_in::Dict{Symbol,Vector{Float64}},
    qp::NamedTuple,
    tp::NamedTuple,
    k_norm::Float64,
    mass_kwargs::NamedTuple,
    policy::NamedTuple,
)
    haskey(meson_results, :eta_prime) || return
    prev_plus = get(tracking_seed_in, :eta_plus, nothing)
    prev_plus === nothing && return

    e = meson_results[:eta_prime]
    cur_g = abs(Float64(e.gamma))
    prev_g = abs(Float64(prev_plus[2]))
    (isfinite(cur_g) && isfinite(prev_g)) || return

    # B2 guard condition: previous step stayed in high-gamma basin, but current
    # selected point drops into low-gamma basin.
    if !(prev_g >= 2.3 && cur_g < 2.0)
        return
    end

    seed_m = max(Float64(prev_plus[1]), 1e-6)
    seed_g = max(Float64(prev_plus[2]), 0.0)

    best = nothing
    for method in (:trust_region, :newton)
        rr = try
            solve_meson_mass(
                :eta_prime,
                qp,
                tp;
                k_norm=k_norm,
                initial_mass=seed_m,
                initial_gamma=seed_g,
                merge(mass_kwargs, (method=method,))...,
            )
        catch err
            is_numerical_failure(err) || rethrow()
            nothing
        end
        rr === nothing && continue

        mass = Float64(rr.mass)
        gamma = Float64(rr.gamma)
        resid = Float64(rr.residual_norm)
        if !(isfinite(mass) && isfinite(gamma) && isfinite(resid))
            continue
        end

        splus, sminus = _mixed_branch_scores(:eta_prime, mass, gamma, qp, tp, k_norm)
        score = _selected_branch_score_for_meson(:eta_prime, splus, sminus)
        cand = (
            mass=mass,
            gamma=gamma,
            residual=resid,
            converged=Bool(rr.converged),
            score=score,
            method=method,
        )

        if best === nothing || cand.residual < best.residual
            best = cand
        end
    end

    best === nothing && return
    best_g = abs(Float64(best.gamma))
    best_g >= 2.3 || return

    cur_resid = Float64(e.residual)
    if !(isfinite(best.residual) && (!isfinite(cur_resid) || best.residual <= cur_resid + 1e-6))
        return
    end

    thr = mott_threshold_masses(:eta_prime, qp)
    gaps = mott_gaps(:eta_prime, Float64(best.mass), qp)
    root_quality = _quality_from_residual_and_converged(Float64(best.residual), Bool(best.converged), policy)
    diag = merge(e.root_diagnostics, (
        selected_method=best.method,
        governance_selection_reason=:b2_post_guard,
        b2_guard_applied=true,
    ))

    meson_results[:eta_prime] = merge(e, (
        mass=Float64(best.mass),
        gamma=Float64(best.gamma),
        residual=Float64(best.residual),
        converged=Bool(best.converged),
        root_quality=root_quality,
        root_diagnostics=diag,
        threshold=thr,
        gaps=gaps,
    ))
end
