function _push_production_boundary!(rows::Vector{NamedTuple}, T::Float64, res)
    push!(rows, (
        T_MeV=Float64(T),
        mu_transition_MeV=Float64(something(res.mu_transition, NaN)),
        rho_hadron=Float64(something(res.rho_hadron, NaN)),
        rho_quark=Float64(something(res.rho_quark, NaN)),
        area_residual=Float64(something(res.area_residual, NaN)),
        converged=true,
    ))
end

function _push_production_spinodal!(rows::Vector{NamedTuple}, T::Float64, res)
    push!(rows, (
        T_MeV=Float64(T),
        mu_spinodal_hadron_MeV=Float64(something(res.sres.mu_spinodal_hadron, NaN)),
        mu_spinodal_quark_MeV=Float64(something(res.sres.mu_spinodal_quark, NaN)),
        rho_spinodal_hadron=Float64(something(res.sres.rho_spinodal_hadron, NaN)),
        rho_spinodal_quark=Float64(something(res.sres.rho_spinodal_quark, NaN)),
    ))
end

const _PRODUCTION_GEOMETRY_SCALAR_FIELDS = (
    :position_error_MeV,
    :density_error,
    :maxwell_area_gate,
)

"""Normalize optional geometry scalars for the production sweep summary.

Classification and convergence records deliberately use `nothing`/`null` when
two rho layers are not comparable.  The sweep summary, however, is a stable
numeric record consumed by CSV/JSON writers.  Keep the unresolved state
diagnostic (via `missing_fields`) while using the existing `Inf` sentinel for
the numeric summary; never turn it into a geometry pass.
"""
function _normalize_production_geometry_scalars(result)
    values = Dict{Symbol, Float64}()
    missing_fields = Symbol[]
    for field in _PRODUCTION_GEOMETRY_SCALAR_FIELDS
        if !hasproperty(result, field) || getproperty(result, field) === nothing
            values[field] = Inf
            push!(missing_fields, field)
            continue
        end
        value = getproperty(result, field)
        value isa Real || throw(ArgumentError(
            "production geometry scalar $(field) must be Real or nothing, got $(typeof(value))",
        ))
        values[field] = Float64(value)
    end
    return (
        position_error_MeV=values[:position_error_MeV],
        density_error=values[:density_error],
        maxwell_area_gate=values[:maxwell_area_gate],
        missing_fields=missing_fields,
        normalization_version=:nothing_to_inf_v1,
    )
end

function _materialize_sweep_result(records::AbstractVector{<:NamedTuple}, first_point_fallback::Bool, fallback_start_T_MeV::Float64,
        unknown_count::Int, forced_invalid_count::Int)
    return FirstOrderSweepResult(
        temperatures_MeV=[Float64(r.T_MeV) for r in records],
        statuses=[Symbol(r.status) for r in records],
        mu_transitions_MeV=[Float64(r.mu_transition_MeV) for r in records],
        area_residuals=[Float64(r.area_residual) for r in records],
        reasons=[String(r.reason) for r in records],
        first_point_fallback=first_point_fallback,
        fallback_start_T_MeV=fallback_start_T_MeV,
        unknown_count=unknown_count,
        forced_invalid_count=forced_invalid_count,
    )
end

function _find_production_bracket(records::AbstractVector{<:NamedTuple})
    prev_first_order = nothing
    for record in records
        status = if record.status == :valid
            :confirmed_first_order
        elseif record.status == :invalid
            :confirmed_monotone
        else
            record.status
        end
        if status == :confirmed_first_order
            prev_first_order = record
        elseif status == :confirmed_monotone && prev_first_order !== nothing
            return (T_low=prev_first_order.T_MeV, mu_low=prev_first_order.mu_transition_MeV, T_high=record.T_MeV)
        end
    end
    return nothing
end

function _refine_production_cep_frontiers(
        bracket,
        evaluate_temperature::Function,
        cfg::ProductionPipelineConfig;
        unknown_count_fn::Function=()->0)
    bracket === nothing && return nothing
    low = (T=Float64(bracket.T_low), mu=Float64(bracket.mu_low))
    high = (T=Float64(bracket.T_high),)
    low_search_hi = high
    high_search_lo = low
    budget_exhausted = false

    for _ in 1:cfg.cep_max_bisect_iter
        if unknown_count_fn() > cfg.unknown_budget
            budget_exhausted = true
            break
        end
        changed = false
        if low_search_hi.T - low.T > cfg.temperature_resolution_target_MeV
            T_mid = 0.5 * (low.T + low_search_hi.T)
            res = evaluate_temperature(T_mid)
            if res.slice_status == :confirmed_first_order
                low = (T=T_mid, mu=Float64(something(res.mu_transition, low.mu)))
            else
                low_search_hi = (T=T_mid,)
                res.slice_status == :confirmed_monotone && (high = (T=T_mid,))
            end
            changed = true
        end
        if unknown_count_fn() > cfg.unknown_budget
            budget_exhausted = true
            break
        end
        if high.T - high_search_lo.T > cfg.temperature_resolution_target_MeV
            T_mid = 0.5 * (high_search_lo.T + high.T)
            res = evaluate_temperature(T_mid)
            if res.slice_status == :confirmed_monotone
                high = (T=T_mid,)
            else
                high_search_lo = (T=T_mid,)
                res.slice_status == :confirmed_first_order &&
                    (low = (T=T_mid, mu=Float64(something(res.mu_transition, low.mu))))
            end
            changed = true
        end
        changed || break
        low_search_hi.T - low.T <= cfg.temperature_resolution_target_MeV && high.T - high_search_lo.T <= cfg.temperature_resolution_target_MeV && break
    end
    return (low=low, high=high, budget_exhausted=budget_exhausted, unknown_count=unknown_count_fn())
end

function _adaptive_production_temperature_refinement!(
        temperatures::Vector{Float64},
        evaluate_temperature::Function,
        cfg::ProductionPipelineConfig;
        stop_refinement::Function=()->false)
    cfg.adaptive_temperature || return sort(unique(copy(temperatures))), NamedTuple[]
    cfg.temperature_max_refine_level > 0 || return sort(unique(copy(temperatures))), NamedTuple[]

    tol = PhaseGeometryTolerances(
        position_MeV=cfg.temperature_position_tol_MeV,
        density=cfg.temperature_density_tol,
        maxwell_area=cfg.temperature_maxwell_area_tol,
    )
    resolved = sort(unique(copy(temperatures)))
    intervals = Tuple{Float64, Float64}[]
    for i in 1:(length(resolved) - 1)
        left = evaluate_temperature(resolved[i])
        right = evaluate_temperature(resolved[i + 1])
        if left.status == :valid && right.status == :valid
            push!(intervals, (resolved[i], resolved[i + 1]))
        end
    end

    records = NamedTuple[]
    for level in 1:cfg.temperature_max_refine_level
        stop_refinement() && break
        isempty(intervals) && break
        midpoints = sort(unique(Float64[0.5 * (left + right) for (left, right) in intervals]))
        for midpoint in midpoints
            evaluate_temperature(Float64(midpoint))
        end
        stop_refinement() && break

        next_intervals = Tuple{Float64, Float64}[]
        for (left_T, right_T) in intervals
            midpoint_T = 0.5 * (left_T + right_T)
            left = evaluate_temperature(left_T)
            midpoint = evaluate_temperature(midpoint_T)
            right = evaluate_temperature(right_T)
            error = _phase_geometry_midpoint_error(left, midpoint, right, tol)
            push!(records, (
                axis="temperature",
                level=level,
                left=left_T,
                right=right_T,
                midpoint=midpoint_T,
                position_error_MeV=isfinite(error.position_MeV) ? error.position_MeV : nothing,
                density_error=isfinite(error.density) ? error.density : nothing,
                maxwell_area=isfinite(error.maxwell_area) ? error.maxwell_area : nothing,
                response_rtol=isfinite(error.response_rtol) ? error.response_rtol : nothing,
                converged=error.converged,
                reason=error.reason,
            ))
            push!(resolved, midpoint_T)
            if !error.converged && midpoint.status == :valid
                push!(next_intervals, (left_T, midpoint_T))
                push!(next_intervals, (midpoint_T, right_T))
            end
        end
        sort!(resolved)
        unique!(resolved)
        intervals = next_intervals
    end
    return resolved, records
end

function _production_crossover_temperature_bounds(
        cfg::ProductionPipelineConfig,
        cep::CEPResult,
        boundary::AbstractVector{<:NamedTuple})
    T_max_mev = isfinite(cfg.crossover_T_max_MeV) ? cfg.crossover_T_max_MeV : cfg.T_end
    T_min_mev = cfg.T_start

    if !isempty(boundary)
        boundary_top = maximum(row.T_MeV for row in boundary if isfinite(row.T_MeV))
        T_min_mev = max(cfg.T_start, boundary_top)
    elseif cep.found && isfinite(cep.T_cep_MeV)
        T_min_mev = max(cfg.T_start, cep.T_cep_MeV - something(cep.uncertainty_T_MeV, 0.0))
    end

    return (T_min_MeV=T_min_mev, T_max_MeV=T_max_mev)
end

"""Select the deterministic previous-temperature rho-support prior.

Support metadata is optional because an unresolved or solver-failed slice may
not produce a usable cascade window.  Such records are skipped without
materializing nullable values.  The nearest cached temperature wins; the
temperature itself is the stable lower-temperature tie-break.
"""
function _select_rho_support_prior(eval_cache, T::Real)
    target_T = Float64(T)
    isfinite(target_T) || return nothing
    candidates = NamedTuple[]
    for (cached_T, record) in eval_cache
        center = get(record, :cascade_support_center, nothing)
        gap = get(record, :cascade_support_gap, nothing)
        (center isa Real && gap isa Real) || continue
        center_value = Float64(center)
        gap_value = Float64(gap)
        cached_value = Float64(cached_T)
        isfinite(center_value) && isfinite(gap_value) && gap_value > 0 || continue
        isfinite(cached_value) || continue
        push!(candidates, (
            distance=abs(cached_value - target_T),
            T=cached_value,
            center=center_value,
            gap=gap_value,
        ))
    end
    isempty(candidates) && return nothing
    sort!(candidates; by=item -> (item.distance, item.T))
    selected = first(candidates)
    return RhoSupportRefinement.RhoSupportPrior(
        selected.T, selected.center, selected.gap,
    )
end
