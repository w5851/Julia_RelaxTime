function _hybrid_stats(before, after)
    unique_delta = after.unique_solves - before.unique_solves
    failure_delta = after.failed_points - before.failed_points
    return (
        stats=(total=unique_delta, success=unique_delta - failure_delta, failure=failure_delta),
        cache_stats=(
            point_requests=after.point_requests - before.point_requests,
            cache_hits=after.cache_hits - before.cache_hits,
            unique_solves=unique_delta,
            targeted_additions=after.targeted_additions - before.targeted_additions,
        ),
    )
end

"""Compare the four density components used by the hybrid certificate.

Each component is explicitly ``pass``/``fail``/``unresolved`` so a missing
spinodal or coexistence density cannot be serialized as a passing zero.
"""
function _hybrid_density_component_geometry(reference, current, density_tol::Float64)
    density_tol > 0.0 || throw(ArgumentError("hybrid density tolerance must be positive"))
    components = (
        (:rho_hadron, "rho_hadron"),
        (:rho_quark, "rho_quark"),
        (:rho_spinodal_hadron, "rho_spinodal_hadron"),
        (:rho_spinodal_quark, "rho_spinodal_quark"),
    )
    rows = NamedTuple[]
    for (field, label) in components
        ref = get(reference, field, nothing)
        cur = get(current, field, nothing)
        reference_value = ref isa Real ? Float64(ref) : NaN
        current_value = cur isa Real ? Float64(cur) : NaN
        comparable = isfinite(reference_value) && isfinite(current_value)
        error = comparable ? abs(current_value - reference_value) : NaN
        normalized = comparable ? error / density_tol : Inf
        push!(rows, (
            component=label,
            reference=reference_value,
            current=current_value,
            error=error,
            normalized_error=normalized,
            comparable=comparable,
            status=comparable ? (error <= density_tol ? "pass" : "fail") : "unresolved",
            pass=comparable && error <= density_tol,
        ))
    end
    rows
end

"""Recompute the hybrid certificate after each selected Stage-C point.

This uses already cached Stage-B/Stage-C rows and therefore adds no solver
work.  It makes the fact that every selected point participates in the
geometry certificate auditable in the sweep record.
"""
function _hybrid_stage_c_refinement_trace(
        session, T::Float64, xi::Float64, stage_b_grid, selected_points,
        stage_b, cfg::ProductionPipelineConfig, out_csv::String;
        final_result=nothing, final_geometry=nothing, final_component_geometry=nothing)
    trace = NamedTuple[]
    selected_rho = Float64[]
    for (item_index, item) in enumerate(selected_points)
        push!(selected_rho, Float64(item.rho))
        is_final = item_index == length(selected_points) &&
            final_result !== nothing && final_geometry !== nothing
        if is_final
            # The final cumulative grid is exactly the grid already classified
            # by the caller. Reuse that result for the last trace row instead
            # of repeating the 1024-point Maxwell candidate scan.
            current = final_result
            geometry = final_geometry
            component_geometry = final_component_geometry === nothing ?
                _hybrid_density_component_geometry(stage_b, current, cfg.rho_density_tol) :
                final_component_geometry
        else
            verification_grid = sort!(unique(vcat(Float64.(stage_b_grid), selected_rho)))
            curve, _ = _production_session_curve_for_grid(session, T, xi, verification_grid)
            current = _classify_production_curve(curve, cfg, 4, out_csv)
            geometry = _compare_phase_geometry(stage_b, current, PhaseGeometryTolerances(
                position_MeV=cfg.rho_position_tol_MeV,
                density=cfg.rho_density_tol,
                maxwell_area=cfg.rho_maxwell_area_tol,
            ))
            component_geometry = _hybrid_density_component_geometry(stage_b, current, cfg.rho_density_tol)
        end
        push!(trace, (
            rank=Int(item.rank), batch=Int(item.batch), rho=Float64(item.rho),
            feature=String(item.feature), status=current.status,
            geometry_converged=geometry.converged,
            position_error_MeV=geometry.position_MeV,
            density_error=geometry.density,
            maxwell_area=geometry.maxwell_area,
            component_geometry=component_geometry,
            reason=String(geometry.reason),
        ))
    end
    trace
end

"""Normalize endpoint-local trace rows to the pipeline convergence schema.

The endpoint-local route is entered only after the cascade/Stage-B records
have been produced, but its diagnostic result must still expose the same
``rho_convergence_records`` field as every other temperature classifier.  A
missing field here used to make the production sweep fail while materializing
the grid diagnostics, before any physical gate could be evaluated.
"""
function _endpoint_local_convergence_records(stage_a, stage_b, trace)
    records = NamedTuple[]
    append!(records, collect(get(stage_a, :rho_convergence_records, NamedTuple[])))
    append!(records, collect(get(stage_b, :rho_convergence_records, NamedTuple[])))
    for row in trace
        low = Float64(row.bracket_low)
        high = Float64(row.bracket_high)
        midpoint = row.rho_midpoint === missing ? 0.5 * (low + high) : Float64(row.rho_midpoint)
        push!(records, (
            axis="rho",
            level=Int(row.level),
            left=low,
            right=high,
            midpoint=midpoint,
            position_error_MeV=isfinite(row.position_error_MeV) ? row.position_error_MeV : nothing,
            density_error=isfinite(row.density_error) ? row.density_error : nothing,
            maxwell_area=isfinite(row.maxwell_area) ? row.maxwell_area : nothing,
            response_rtol=nothing,
            converged=Bool(row.geometry_converged),
            reason=String(row.reason),
        ))
    end
    return records
end

function _production_classify_temperature_hybrid(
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
        session;
        prior::Union{Nothing, RhoSupportRefinement.RhoSupportPrior}=nothing)
    before = TrhoScan.rho_session_snapshot(session)
    stage_a = _production_classify_temperature_cascade(
        aggregate_csv, eval_dir, T_mid, base_rho_grid, xi, reverse_rho,
        p_num, t_num, thermo_quadrature_kwargs, cfg, session; prior=prior)

    common = (
        stage_a_status=stage_a.slice_status,
        stage_b_status=:not_run,
        stage_c_status=:not_run,
        stage_used=:stage_a,
        hybrid_upgrade_reason="stage_a_certificate",
        hybrid_support_low=nothing,
        hybrid_support_high=nothing,
        hybrid_support_mu_low=nothing,
        hybrid_support_mu_high=nothing,
        hybrid_guard_status=:not_run,
        hybrid_guard_reason="stage_a_certificate",
        hybrid_guard_source=Symbol[],
        hybrid_targeted_point_count=0,
        hybrid_actual_cap=0,
        hybrid_point_ranking_version=String(cfg.rho_hybrid_verification.point_ranking_version),
        hybrid_selected_points=NamedTuple[],
        hybrid_stage_c_refinement_trace=NamedTuple[],
        hybrid_component_geometry=NamedTuple[],
        hybrid_stop_reason="stage_a_certificate",
        hybrid_support_source=Symbol[],
        hybrid_verification_point_count=0,
        hybrid_certificate_type=:none,
        hybrid_endpoint_lower_bound=nothing,
        hybrid_endpoint_upper_bound=nothing,
        hybrid_endpoint_interpolated_rho_hadron=nothing,
        hybrid_endpoint_anchor_rho=nothing,
        hybrid_endpoint_refinement_count=0,
        hybrid_endpoint_refinement_trace=NamedTuple[],
        hybrid_endpoint_route_kind=:none,
        hybrid_endpoint_left_bracket=nothing,
        hybrid_endpoint_right_bracket=nothing,
    )

    # Stage A is allowed to certify monotonicity because it already contains
    # both cascade rho layers.  A first-order result always continues to
    # Stage B; this prevents the cheaper support heuristic from publishing a
    # first-order certificate on its own.
    if stage_a.slice_status == :confirmed_monotone
        after = TrhoScan.rho_session_snapshot(session)
        return merge(stage_a, common, _hybrid_stats(before, after))
    end

    stage_b = _production_classify_temperature_memoized_uniform(
        aggregate_csv, eval_dir, T_mid, base_rho_grid, xi, reverse_rho,
        p_num, t_num, thermo_quadrature_kwargs, cfg, session;
        level_start=2, level_stop=3, output_suffix="hybrid_stage_b",
        require_final_level=true)
    stage_a_first = stage_a.slice_status == :confirmed_first_order && stage_a.raw_status == :valid
    # Stage C is specifically allowed to repair a Stage-B geometry mismatch;
    # it therefore needs a valid Maxwell curve, not a pre-existing Stage-B
    # semantic certificate.
    stage_b_first = stage_b.raw_status == :valid
    cross_ab = _compare_phase_geometry(stage_a, stage_b, PhaseGeometryTolerances(
        position_MeV=cfg.rho_position_tol_MeV,
        density=cfg.rho_density_tol,
        maxwell_area=cfg.rho_maxwell_area_tol,
    ))

    endpoint = _hybrid_endpoint_candidate(stage_b, cfg.rho_hybrid_verification)
    if endpoint !== nothing
        endpoint_result = endpoint.policy === :three_crossing_endpoint_local_v2 ?
            _hybrid_endpoint_local_route(
                aggregate_csv, eval_dir, T_mid, base_rho_grid, xi, reverse_rho,
                p_num, t_num, thermo_quadrature_kwargs, cfg, session,
                stage_a, stage_b, endpoint; stats_before=before) :
            _hybrid_endpoint_route(
                aggregate_csv, eval_dir, T_mid, base_rho_grid, xi, reverse_rho,
                p_num, t_num, thermo_quadrature_kwargs, cfg, session,
                stage_a, stage_b, endpoint; stats_before=before)
        after = TrhoScan.rho_session_snapshot(session)
        return endpoint_result
    end

    if stage_a_first && stage_b_first && cross_ab.converged
        after = TrhoScan.rho_session_snapshot(session)
        return merge(stage_b, (
            slice_status=:confirmed_first_order,
            geometry_converged=true,
            stage_a_status=stage_a.slice_status,
            position_error_MeV=cross_ab.position_MeV,
            density_error=cross_ab.density,
            maxwell_area_gate=cross_ab.maxwell_area,
            stage_b_status=stage_b.slice_status,
            stage_c_status=:not_run,
            stage_used=:stage_b,
            hybrid_upgrade_reason="stage_a_stage_b_first_order_geometry_pass",
            hybrid_support_low=nothing,
            hybrid_support_high=nothing,
            hybrid_support_mu_low=nothing,
            hybrid_support_mu_high=nothing,
            hybrid_guard_status=:not_run,
            hybrid_guard_reason="stage_b_certificate",
            hybrid_guard_source=Symbol[],
            hybrid_targeted_point_count=0,
            hybrid_actual_cap=0,
            hybrid_point_ranking_version=String(cfg.rho_hybrid_verification.point_ranking_version),
            hybrid_selected_points=NamedTuple[],
            hybrid_stage_c_refinement_trace=NamedTuple[],
            hybrid_component_geometry=NamedTuple[],
            hybrid_stop_reason="stage_b_certificate",
            hybrid_support_source=Symbol[],
            hybrid_verification_point_count=0,
        ), _hybrid_stats(before, after))
    end

    support = _hybrid_support_grid(base_rho_grid, stage_a, stage_b;
        verification=cfg.rho_hybrid_verification)
    if support.status != :ok
        after = TrhoScan.rho_session_snapshot(session)
        return merge(stage_b, (
            slice_status=:ambiguous_near_critical,
            geometry_converged=false,
            stage_a_status=stage_a.slice_status,
            stage_b_status=stage_b.slice_status,
            stage_c_status=:not_run,
            stage_used=:stage_b,
            hybrid_upgrade_reason="$(support.reason)",
            hybrid_support_low=nothing,
            hybrid_support_high=nothing,
            hybrid_support_mu_low=get(support, :mu_low, nothing),
            hybrid_support_mu_high=get(support, :mu_high, nothing),
            hybrid_guard_status=support.status,
            hybrid_guard_reason=support.reason,
            hybrid_guard_source=Symbol[],
            hybrid_targeted_point_count=0,
            hybrid_actual_cap=0,
            hybrid_point_ranking_version=String(cfg.rho_hybrid_verification.point_ranking_version),
            hybrid_selected_points=NamedTuple[],
            hybrid_stage_c_refinement_trace=NamedTuple[],
            hybrid_component_geometry=NamedTuple[],
            hybrid_stop_reason=support.reason,
            hybrid_support_source=Symbol[],
            hybrid_verification_point_count=0,
        ), _hybrid_stats(before, after))
    end

    token = replace(@sprintf("%.6f", T_mid), "." => "p", "-" => "m")
    out_csv = joinpath(eval_dir, "prod_eval_T$(token)_hybrid_stage_c.csv")
    io_mode = isfile(out_csv) ? "a" : "w"
    io_mode == "a" && TrhoScan.ScanCommon.ensure_convergence_header!(out_csv, TrhoScan.LEGACY_HEADER, TrhoScan.HEADER)
    written = Set{Tuple{Float64, Float64, Float64}}()
    io_mode == "a" && union!(written, _existing_session_keys(out_csv))
    # Stage C always retains the complete Stage-B curve and adds only the
    # selected local points inside the extrema guard.  The full Stage-B grid
    # is materialized before classification so the guard cannot truncate an
    # outer Maxwell crossing.
    stage_b_level = round(Int, log2(first(diff(base_rho_grid)) /
        cfg.rho_hybrid_verification.local_step)) - 1
    stage_b_grid = _refine_rho_grid(base_rho_grid, stage_b_level)
    verification_grid = sort!(unique(vcat(
        stage_b_grid,
        support.grid,
    )))
    open(out_csv, io_mode) do io
        io_mode == "w" && println(io, TrhoScan.HEADER)
        # Stage B is already present in the request-scoped cache. Only the
        # selected Stage-C keys need a rho-point request; the full union is
        # reconstructed from cache below without repeating cache-hit writes.
        stage_c_new_grid = _production_session_missing_grid(session, T_mid, xi, support.grid)
        _production_session_scan_hybrid!(session, io, written, T_mid, xi, stage_c_new_grid,
            Set(support.grid), reverse_rho, p_num, t_num, thermo_quadrature_kwargs)
    end
    # It never falls back to a global oracle: every point is either from the
    # complete Stage-B grid or one of the selected guard-local points.
    curve_c, _ = _production_session_curve_for_grid(session, T_mid, xi, verification_grid)
    stage_c = _classify_production_curve(curve_c, cfg, 4, out_csv)
    geometry_bc = _compare_phase_geometry(stage_b, stage_c, PhaseGeometryTolerances(
        position_MeV=cfg.rho_position_tol_MeV,
        density=cfg.rho_density_tol,
        maxwell_area=cfg.rho_maxwell_area_tol,
    ))
    component_geometry = _hybrid_density_component_geometry(stage_b, stage_c, cfg.rho_density_tol)
    selected_points = get(support, :selected_points, NamedTuple[])
    refinement_trace = _hybrid_stage_c_refinement_trace(
        session, T_mid, xi, stage_b_grid, selected_points, stage_b, cfg, out_csv;
        final_result=stage_c,
        final_geometry=geometry_bc,
        final_component_geometry=component_geometry)
    stage_c_valid = stage_c.status == :valid && stage_b_first && geometry_bc.converged
    _append_scan_csv!(aggregate_csv, out_csv)
    after = TrhoScan.rho_session_snapshot(session)
    stats = _hybrid_stats(before, after)
    return merge(stage_c, stats, (
        raw_status=stage_c.status,
        slice_status=stage_c_valid ? :confirmed_first_order : :ambiguous_near_critical,
        coarse_status=stage_a.raw_status,
        fine_status=stage_c.status,
        coarse_reason=stage_a.reason,
        fine_reason=stage_c.reason,
        geometry_converged=geometry_bc.converged && stage_c_valid,
        position_error_MeV=geometry_bc.position_MeV,
        density_error=geometry_bc.density,
        maxwell_area_gate=geometry_bc.maxwell_area,
        stage_a_status=stage_a.slice_status,
        stage_b_status=stage_b.slice_status,
        stage_c_status=stage_c_valid ? :confirmed_first_order : stage_c.status,
        stage_used=:stage_c,
        hybrid_upgrade_reason=stage_c_valid ?
            "extrema_guard_stage_c_first_order_geometry_pass" :
            "stage_c_geometry_did_not_close",
        hybrid_support_low=support.low,
        hybrid_support_high=support.high,
        hybrid_support_mu_low=support.mu_low,
        hybrid_support_mu_high=support.mu_high,
        hybrid_guard_status=support.status,
        hybrid_guard_reason=support.reason,
        hybrid_guard_source=support.source,
        hybrid_targeted_point_count=length(support.grid),
        hybrid_actual_cap=get(support, :actual_cap, length(support.grid)),
        hybrid_point_ranking_version=String(cfg.rho_hybrid_verification.point_ranking_version),
        hybrid_selected_points=selected_points,
        hybrid_stage_c_refinement_trace=refinement_trace,
        hybrid_component_geometry=component_geometry,
        hybrid_stop_reason=stage_c_valid ? "geometry_certificate_closed" :
            get(support, :stop_reason, "stage_c_geometry_did_not_close"),
        hybrid_support_source=support.source,
        hybrid_verification_point_count=length(verification_grid),
        rho_convergence_records=vcat(
            collect(get(stage_a, :rho_convergence_records, NamedTuple[])),
            collect(get(stage_b, :rho_convergence_records, NamedTuple[])),
            [(
                axis="rho", level=4, left=3.0, right=4.0, midpoint=4.0,
                position_error_MeV=isfinite(geometry_bc.position_MeV) ? geometry_bc.position_MeV : nothing,
                density_error=isfinite(geometry_bc.density) ? geometry_bc.density : nothing,
                maxwell_area=isfinite(geometry_bc.maxwell_area) ? geometry_bc.maxwell_area : nothing,
                response_rtol=nothing, converged=stage_c_valid,
                reason=stage_c_valid ? "ok" : "hybrid_stage_c_not_converged",
            )],
        ),
    ))
end
