"""Return the declared support envelope for endpoint-local samples.

`hybrid_support_low/high` describe the support on which Stage C was allowed
to request endpoint-local samples.  They must therefore contain the initial
left-crossing cell and every anchor/midpoint that was actually sampled.  The
active convergence bracket is intentionally reported separately through
`hybrid_endpoint_lower/upper_bound`; those values are allowed to shrink
inside the declared support and must not be reused as its bounds.
"""
function _hybrid_endpoint_support_envelope(endpoint, anchor::Float64, additions)
    samples = Float64[anchor]
    append!(samples, Float64.(additions))
    left_bracket = get(endpoint, :left_bracket, (low=0.0, high=anchor))
    low = Float64(left_bracket.low)
    high = Float64(left_bracket.high)
    all(isfinite, samples) || throw(ArgumentError("endpoint-local samples must be finite"))
    isfinite(low) && isfinite(high) && low <= high || throw(ArgumentError(
        "endpoint-local initial bracket must be finite and ordered",
    ))
    return (low=min(low, minimum(samples)), high=max(high, maximum(samples)))
end

function _hybrid_endpoint_selected_points(anchor::Float64, additions)
    points = [(
        rho=anchor,
        feature="endpoint_anchor",
        rank=1,
        batch=0,
    )]
    append!(points, [(
        rho=Float64(rho),
        feature="endpoint_local_midpoint",
        rank=index + 1,
        batch=index,
    ) for (index, rho) in enumerate(additions)])
    points
end

function _hybrid_right_guard_available(stage_b, comparison_epsilon::Float64)
    points = _hybrid_curve_points(get(stage_b, :curve, nothing))
    sres = get(stage_b, :sres, SShapeResult())
    sres.has_s_shape || return false
    rho_spinodal = sort(Float64[
        something(sres.rho_spinodal_hadron, NaN),
        something(sres.rho_spinodal_quark, NaN),
    ])
    mu_spinodal = Float64[
        something(sres.mu_spinodal_hadron, NaN),
        something(sres.mu_spinodal_quark, NaN),
    ]
    all(isfinite, rho_spinodal) && all(isfinite, mu_spinodal) || return false
    mu_high = maximum(mu_spinodal)
    any(point -> point.rho > rho_spinodal[2] &&
        point.mu > mu_high + comparison_epsilon, points)
end

"""Return endpoint-limit eligibility from the complete Stage-B evidence.

The route is intentionally narrow: a unique public Maxwell candidate must be
endpoint-dependent and the right outer branch must already be observed.  It
never uses an oracle label to decide whether to add a point.
"""
function _hybrid_endpoint_candidate(stage_b, verification::RhoHybridVerificationConfig)
    verification.endpoint_policy in (:bounded_zero_density_v1, :three_crossing_endpoint_local_v2) || return nothing
    maxwell = get(stage_b, :maxwell, MaxwellResult())
    maxwell.converged || return nothing
    details = maxwell.details
    get(details, :candidate_count, 0) == 1 || return nothing
    get(details, :endpoint_dependent, false) || return nothing
    sres = get(stage_b, :sres, SShapeResult())
    sres.has_s_shape || return nothing
    crossings = sort!(Float64.(collect(get(details, :crossings, Float64[]))))
    length(crossings) == 3 || return nothing
    all(isfinite, crossings) || return nothing
    all(diff(crossings) .> verification.comparison_epsilon) || return nothing
    if verification.endpoint_policy === :bounded_zero_density_v1
        guard = _hybrid_extrema_guard(stage_b, verification.comparison_epsilon)
        guard.reason == "missing_left_strict_outer_sample" || return nothing
        _hybrid_right_guard_available(stage_b, verification.comparison_epsilon) || return nothing
        anchor = _HYBRID_ENDPOINT_ANCHOR_RHO
        left_crossing = Float64(first(crossings))
        left_crossing <= anchor + verification.comparison_epsilon || return nothing
        return (policy=:bounded_zero_density_v1, guard=guard, anchor=anchor,
            left_crossing=left_crossing)
    end
    left_crossing = Float64(first(crossings))
    points = _hybrid_curve_points(get(stage_b, :curve, nothing))
    isempty(points) && return nothing
    left_brackets = sort([
        (low=points[index].rho, high=points[index + 1].rho)
        for index in 1:(length(points) - 1)
        if points[index].rho <= left_crossing + verification.comparison_epsilon &&
           left_crossing <= points[index + 1].rho + verification.comparison_epsilon
    ]; by=item -> item.low)
    isempty(left_brackets) && return nothing
    rho_spinodal = sort(Float64[
        something(sres.rho_spinodal_hadron, NaN),
        something(sres.rho_spinodal_quark, NaN),
    ])
    all(isfinite, rho_spinodal) || return nothing
    mu_transition = something(get(stage_b, :mu_transition, nothing), NaN)
    isfinite(mu_transition) || return nothing
    right_brackets = [
        (low=points[index].rho, high=points[index + 1].rho,
         mu_low=points[index].mu, mu_high=points[index + 1].mu)
        for index in 1:(length(points) - 1)
        if points[index].rho >= rho_spinodal[2] - verification.comparison_epsilon &&
           points[index + 1].rho > points[index].rho &&
           (points[index].mu - mu_transition) * (points[index + 1].mu - mu_transition) <= 0.0
    ]
    isempty(right_brackets) && return nothing
    first_left_bracket = first(left_brackets)
    right_bracket = last(right_brackets)
    first_left_bracket.high > first_left_bracket.low + verification.comparison_epsilon || return nothing
    return (policy=:three_crossing_endpoint_local_v2,
        guard=(status=:endpoint_local, reason="right_maxwell_crossing_bracketed",
            mu_low=min(something(sres.mu_spinodal_hadron, NaN),
                something(sres.mu_spinodal_quark, NaN)),
            mu_high=max(something(sres.mu_spinodal_hadron, NaN),
                something(sres.mu_spinodal_quark, NaN))),
        anchor=_HYBRID_ENDPOINT_ANCHOR_RHO,
        left_crossing=left_crossing, left_bracket=first_left_bracket,
        right_bracket=right_bracket)
end

function _hybrid_endpoint_route(
        aggregate_csv::String,
        eval_dir::String,
        T_mid::Float64,
        base_rho_grid::Vector{Float64},
        xi::Float64,
        reverse_rho::Bool,
        p_num::Int,
        t_num::Int,
        thermo_quadrature_kwargs::NamedTuple,
        cfg::ProductionPipelineConfig,
        session,
        stage_a,
        stage_b,
        endpoint;
        stats_before=TrhoScan.rho_session_snapshot(session))
    verification = cfg.rho_hybrid_verification
    before = stats_before
    token = replace(@sprintf("%.6f", T_mid), "." => "p", "-" => "m")
    out_csv = joinpath(eval_dir, "prod_eval_T$(token)_hybrid_endpoint_limit.csv")
    io_mode = isfile(out_csv) ? "a" : "w"
    io_mode == "a" && TrhoScan.ScanCommon.ensure_convergence_header!(out_csv, TrhoScan.LEGACY_HEADER, TrhoScan.HEADER)
    written = Set{Tuple{Float64, Float64, Float64}}()
    io_mode == "a" && union!(written, _existing_session_keys(out_csv))
    stage_b_grid = _refine_rho_grid(base_rho_grid, 3)
    selected = Set{Float64}([Float64(endpoint.anchor)])
    additions = Float64[]
    trace = NamedTuple[]
    current = nothing
    failure_reason = nothing
    upper = endpoint.anchor

    open(out_csv, io_mode) do io
        io_mode == "w" && println(io, TrhoScan.HEADER)
        # The anchor is a required evidence point, even when a prior Stage-B
        # cache already contains the surrounding coarse/fine samples.
        _production_session_scan_hybrid!(session, io, written, T_mid, xi,
            [endpoint.anchor], selected, reverse_rho, p_num, t_num,
            thermo_quadrature_kwargs)
        verification_grid = sort!(unique(vcat(stage_b_grid, [endpoint.anchor])))
        curve, _ = _production_session_curve_for_grid(session, T_mid, xi, verification_grid)
        current = _classify_production_curve(curve, cfg, 4, out_csv)
        previous = stage_b
        geometry = _compare_phase_geometry(stage_b, current, PhaseGeometryTolerances(
            position_MeV=cfg.rho_position_tol_MeV,
            density=cfg.rho_density_tol,
            maxwell_area=cfg.rho_maxwell_area_tol))
        push!(trace, (
            level=0, rho_upper=upper, rho_midpoint=missing,
            status=current.status, reason=current.reason,
            candidate_count=get(current.maxwell.details, :candidate_count, 0),
            crossing_count=get(current.maxwell.details, :crossing_count, 0),
            rho_hadron=current.rho_hadron, rho_quark=current.rho_quark,
            area_residual=current.area_residual,
            position_error_MeV=geometry.position_MeV,
            density_error=geometry.density,
            maxwell_area=geometry.maxwell_area,
            geometry_converged=geometry.converged,
        ))
        if current.status != :valid || !geometry.converged
            failure_reason = current.status != :valid ?
                "endpoint_anchor_candidate_not_valid" : "endpoint_anchor_geometry_not_converged"
        end

        for level in 1:verification.targeted_cap
            failure_reason === nothing || break
            midpoint = upper / 2.0
            push!(additions, midpoint)
            push!(selected, midpoint)
            _production_session_scan_hybrid!(session, io, written, T_mid, xi,
                [midpoint], selected, reverse_rho, p_num, t_num,
                thermo_quadrature_kwargs)
            verification_grid = sort!(unique(vcat(stage_b_grid, [endpoint.anchor], additions)))
            curve, _ = _production_session_curve_for_grid(session, T_mid, xi, verification_grid)
            current = _classify_production_curve(curve, cfg, 4, out_csv)
            details = current.maxwell.details
            crossings = get(details, :crossings, Float64[])
            candidate_ok = current.status == :valid &&
                get(details, :candidate_count, 0) == 1 &&
                get(details, :endpoint_dependent, false) &&
                length(crossings) == 3 &&
                first(crossings) <= midpoint + verification.comparison_epsilon
            geometry = _compare_phase_geometry(previous, current, PhaseGeometryTolerances(
                position_MeV=cfg.rho_position_tol_MeV,
                density=cfg.rho_density_tol,
                maxwell_area=cfg.rho_maxwell_area_tol))
            push!(trace, (
                level=level, rho_upper=midpoint, rho_midpoint=midpoint,
                status=current.status, reason=current.reason,
                candidate_count=get(details, :candidate_count, 0),
                crossing_count=get(details, :crossing_count, 0),
                rho_hadron=current.rho_hadron, rho_quark=current.rho_quark,
                area_residual=current.area_residual,
                position_error_MeV=geometry.position_MeV,
                density_error=geometry.density,
                maxwell_area=geometry.maxwell_area,
                geometry_converged=geometry.converged,
            ))
            if !candidate_ok
                failure_reason = current.status != :valid ?
                    "endpoint_refinement_candidate_not_valid" :
                    (isempty(crossings) ? "endpoint_candidate_not_unique" :
                    first(crossings) > midpoint + verification.comparison_epsilon ?
                        "endpoint_bracket_not_halved" : "endpoint_candidate_not_unique")
            elseif !geometry.converged
                failure_reason = "endpoint_refinement_geometry_not_converged"
            else
                upper = midpoint
                previous = current
            end
        end
    end

    _append_scan_csv!(aggregate_csv, out_csv)
    after = TrhoScan.rho_session_snapshot(session)
    stats = _hybrid_stats(before, after)
    details = current === nothing ? Dict{Symbol, Any}() : current.maxwell.details
    success = failure_reason === nothing && current !== nothing &&
        length(additions) == verification.targeted_cap &&
        current.status == :valid && get(details, :endpoint_dependent, false)
    if success
        return merge(current, stats, (
            raw_status=:valid,
            slice_status=:confirmed_first_order,
            coarse_status=stage_a.raw_status,
            fine_status=:valid,
            coarse_reason=stage_a.reason,
            fine_reason=current.reason,
            geometry_converged=true,
            position_error_MeV=last(trace).position_error_MeV,
            density_error=last(trace).density_error,
            maxwell_area_gate=last(trace).maxwell_area,
            stage_a_status=stage_a.slice_status,
            stage_b_status=stage_b.slice_status,
            stage_c_status=:confirmed_first_order,
            stage_used=:stage_c_endpoint_limit,
            hybrid_upgrade_reason="endpoint_limit_certificate",
            hybrid_support_low=0.0,
            hybrid_support_high=endpoint.anchor,
            hybrid_support_mu_low=endpoint.guard.mu_low,
            hybrid_support_mu_high=endpoint.guard.mu_high,
            hybrid_guard_status=:endpoint_limit,
            hybrid_guard_reason="bounded_zero_density_v1",
            hybrid_guard_source=[:extrema_outer_samples_v1, :bounded_zero_density_v1],
            hybrid_targeted_point_count=length(additions),
            hybrid_actual_cap=length(additions),
            hybrid_point_ranking_version=String(verification.point_ranking_version),
            hybrid_selected_points=_hybrid_endpoint_selected_points(endpoint.anchor, additions),
            hybrid_stage_c_refinement_trace=trace,
            hybrid_component_geometry=_hybrid_density_component_geometry(stage_b, current, cfg.rho_density_tol),
            hybrid_stop_reason="geometry_certificate_closed",
            hybrid_support_source=[:extrema_outer_samples_v1, :bounded_zero_density_v1],
            hybrid_verification_point_count=length(stage_b_grid) + 1 + length(additions),
            hybrid_certificate_type=:endpoint_limited_first_order,
            hybrid_endpoint_lower_bound=0.0,
            hybrid_endpoint_upper_bound=upper,
            hybrid_endpoint_interpolated_rho_hadron=current.rho_hadron,
            hybrid_endpoint_anchor_rho=endpoint.anchor,
            hybrid_endpoint_refinement_count=length(additions),
            hybrid_endpoint_refinement_trace=trace,
            hybrid_endpoint_route_kind=:bounded_zero_density_v1,
            hybrid_endpoint_left_bracket=nothing,
            hybrid_endpoint_right_bracket=nothing,
            rho_hadron=0.0,
            rho_convergence_records=[(
                axis="rho", level=4, left=3.0, right=4.0, midpoint=4.0,
                position_error_MeV=last(trace).position_error_MeV,
                density_error=last(trace).density_error,
                maxwell_area=last(trace).maxwell_area,
                response_rtol=nothing, converged=true, reason="endpoint_limit_certificate",
            )],
        ))
    end
    return merge(current === nothing ? stage_b : current, stats, (
        raw_status=current === nothing ? :unknown : current.status,
        slice_status=:ambiguous_near_critical,
        coarse_status=stage_a.raw_status,
        fine_status=current === nothing ? :unknown : current.status,
        coarse_reason=stage_a.reason,
        fine_reason=failure_reason === nothing ? "endpoint_limit_inconclusive" : failure_reason,
        geometry_converged=false,
        stage_a_status=stage_a.slice_status,
        stage_b_status=stage_b.slice_status,
        stage_c_status=:ambiguous_near_critical,
        stage_used=:stage_c_endpoint_limit,
        hybrid_upgrade_reason=failure_reason === nothing ? "endpoint_limit_inconclusive" : failure_reason,
        hybrid_support_low=0.0,
        hybrid_support_high=upper,
        hybrid_support_mu_low=endpoint.guard.mu_low,
        hybrid_support_mu_high=endpoint.guard.mu_high,
        hybrid_guard_status=:endpoint_limit,
        hybrid_guard_reason=failure_reason === nothing ? "endpoint_limit_inconclusive" : failure_reason,
        hybrid_guard_source=[:extrema_outer_samples_v1, :bounded_zero_density_v1],
        hybrid_targeted_point_count=length(additions),
        hybrid_actual_cap=length(additions),
        hybrid_point_ranking_version=String(verification.point_ranking_version),
        hybrid_selected_points=_hybrid_endpoint_selected_points(endpoint.anchor, additions),
        hybrid_stage_c_refinement_trace=trace,
        hybrid_component_geometry=_hybrid_density_component_geometry(
            stage_b, current === nothing ? stage_b : current, cfg.rho_density_tol),
        hybrid_stop_reason=failure_reason === nothing ? "cap_exhausted" : failure_reason,
        hybrid_support_source=[:extrema_outer_samples_v1, :bounded_zero_density_v1],
        hybrid_verification_point_count=length(stage_b_grid) + 1 + length(additions),
        hybrid_certificate_type=:none,
        hybrid_endpoint_lower_bound=0.0,
        hybrid_endpoint_upper_bound=upper,
        hybrid_endpoint_interpolated_rho_hadron=current === nothing ? nothing : current.rho_hadron,
        hybrid_endpoint_anchor_rho=endpoint.anchor,
        hybrid_endpoint_refinement_count=length(additions),
        hybrid_endpoint_refinement_trace=trace,
        hybrid_endpoint_route_kind=:bounded_zero_density_v1,
        hybrid_endpoint_left_bracket=nothing,
        hybrid_endpoint_right_bracket=nothing,
    ))
end

"""Run the v2 endpoint-local route on the active left Maxwell bracket.

The complete Stage-B grid remains part of every classification.  The right
coexistence crossing is only required to be bracketed by actual outer-branch
Stage-B points; no spinodal-height overshoot is required.  The physical state
space remains the existing three-state contract; endpoint certificate kinds
are diagnostic details only.
"""
