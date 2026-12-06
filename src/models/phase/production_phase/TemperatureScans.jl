function _production_classify_temperature_cascade(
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
    token = replace(@sprintf("%.6f", T_mid), "." => "p", "-" => "m")
    out_csv = joinpath(eval_dir, "prod_eval_T$(token)_cascade.csv")
    io_mode = isfile(out_csv) ? "a" : "w"
    io_mode == "a" && TrhoScan.ScanCommon.ensure_convergence_header!(out_csv, TrhoScan.LEGACY_HEADER, TrhoScan.HEADER)
    written = Set{Tuple{Float64, Float64, Float64}}()
    if io_mode == "a"
        union!(written, _existing_session_keys(out_csv))
        for row in _production_session_rows(session, T_mid, xi)
            push!(written, (T_mid, xi, row.rho))
        end
    end

    result = open(out_csv, io_mode) do io
        io_mode == "w" && println(io, TrhoScan.HEADER)
        level_results = NamedTuple[]
        targeted_total = 0
        targeted_seen = Set{Float64}()
        rho_levels = (copy(base_rho_grid), _rho_support_fine_grid(base_rho_grid, cfg.rho_support_fine_step))
        before = TrhoScan.rho_session_snapshot(session)

        for (level, rho_grid) in zip(0:1, rho_levels)
            targeted_values = Float64[]
            remaining = max(cfg.rho_support_targeted_cap - targeted_total, 0)
            target_count = min(cfg.rho_support_config.target_point_count, remaining)
            iseven(target_count) && (target_count -= 1)
            support_cfg = if target_count >= 5
                RhoSupportRefinement.RhoSupportConfig(
                    support_slope_tol=cfg.rho_support_config.support_slope_tol,
                    positive_slope_margin=cfg.rho_support_config.positive_slope_margin,
                    negative_slope_margin=cfg.rho_support_config.negative_slope_margin,
                    minimum_negative_secant_run=cfg.rho_support_config.minimum_negative_secant_run,
                    target_point_count=target_count,
                    max_extra_points=max(target_count, min(cfg.rho_support_config.max_extra_points, remaining)),
                    support_expansion_gaps=cfg.rho_support_config.support_expansion_gaps,
                    local_fit_rmse_tol=cfg.rho_support_config.local_fit_rmse_tol,
                    near_critical_slope_tol=cfg.rho_support_config.near_critical_slope_tol,
                )
            else
                nothing
            end

            curve, _ = _production_session_scan!(session, io, written, T_mid, xi,
                rho_grid, reverse_rho, p_num, t_num, thermo_quadrature_kwargs)
            sample_mu = if support_cfg === nothing || curve === nothing
                nothing
            else
                value -> begin
                    value = Float64(value)
                    push!(targeted_values, value)
                    row = TrhoScan.rho_point!(session, T_mid, xi, value; targeted=true)
                    _write_session_row!(io, written, row, T_mid, xi, p_num, t_num, thermo_quadrature_kwargs)
                    row.muq_MeV
                end
            end
            assessment = if sample_mu === nothing
                nothing
            else
                RhoSupportRefinement.analyze_rho_support_cascade(
                    curve[2], curve[1]; sample_mu=sample_mu,
                    prior=prior,
                    config=support_cfg,
                )
            end
            for value in unique(targeted_values)
                value in targeted_seen && continue
                push!(targeted_seen, value)
                targeted_total += 1
            end
            final_curve, _ = _production_session_curve(session, T_mid, xi)

            current = if final_curve === nothing
                (
                    status=:invalid, mu_transition=nothing, area_residual=nothing,
                    sres=SShapeResult(), rho_hadron=nothing, rho_quark=nothing,
                    maxwell=MaxwellResult(),
                    reason="solver_or_curve_failure", level=level, curve=nothing,
                    out_csv=out_csv,
                )
            else
                mu_vals, rho_vals = final_curve
                cres = _classify_s_curve(mu_vals, rho_vals;
                    maxwell_options=_production_maxwell_options(cfg),
                    area_tol_good=cfg.area_tol_good, area_tol_bad=cfg.area_tol_bad)
                maxwell = _production_maxwell_or_empty(cres, cfg)
                (
                    status=maxwell.converged ? cres.status : :unknown,
                    mu_transition=cres.mu_transition,
                    area_residual=maxwell.converged ? cres.area_residual : maxwell.area_residual,
                    sres=cres.sres,
                    rho_hadron=maxwell.converged ? maxwell.rho_hadron : nothing,
                    rho_quark=maxwell.converged ? maxwell.rho_quark : nothing,
                    maxwell=maxwell,
                    reason=maxwell.converged ? String(cres.reason) : "maxwell_solver_tolerance_not_met",
                    level=level, curve=final_curve,
                    out_csv=out_csv,
                )
            end
            push!(level_results, merge(current, (
                cascade_status=assessment === nothing ? :not_run : assessment.status,
                cascade_support_center=assessment === nothing ? nothing : assessment.spinodal_rho_center,
                cascade_support_gap=assessment === nothing ? nothing : assessment.spinodal_rho_gap,
                cascade_support_low=assessment === nothing ? nothing : assessment.support_low,
                cascade_support_high=assessment === nothing ? nothing : assessment.support_high,
                cascade_support_origin=assessment === nothing ? :none : assessment.support_origin,
                targeted_count=targeted_total,
            )))
        end

        coarse, fine = level_results
        geometry = if coarse.status == :invalid && fine.status == :invalid &&
                         coarse.reason == "no_s_shape" && fine.reason == "no_s_shape"
            PhaseGeometryError(comparable=true, converged=true, position_MeV=0.0,
                density=0.0, maxwell_area=0.0, response_rtol=0.0, reason="stable_no_s_shape")
        else
            _compare_phase_geometry(coarse, fine, PhaseGeometryTolerances(
                position_MeV=cfg.rho_position_tol_MeV,
                density=cfg.rho_density_tol,
                maxwell_area=cfg.rho_maxwell_area_tol))
        end
        final = merge(fine, (
            geometry_converged=geometry.converged,
            position_error_MeV=geometry.position_MeV,
            density_error=geometry.density,
            maxwell_area_gate=geometry.maxwell_area,
        ))
        semantic_status = if coarse.status == :valid && fine.status == :valid && geometry.converged
            :confirmed_first_order
        elseif coarse.status == :invalid && fine.status == :invalid &&
               coarse.reason == "no_s_shape" && fine.reason == "no_s_shape" && geometry.converged
            :confirmed_monotone
        else
            :ambiguous_near_critical
        end
        after = TrhoScan.rho_session_snapshot(session)
        unique_delta = after.unique_solves - before.unique_solves
        failure_delta = after.failed_points - before.failed_points
        merge(final, (
            raw_status=final.status,
            slice_status=semantic_status,
            coarse_status=coarse.status,
            fine_status=fine.status,
            coarse_reason=coarse.reason,
            fine_reason=fine.reason,
            stats=(total=unique_delta, success=unique_delta - failure_delta, failure=failure_delta),
            cache_stats=(
                point_requests=after.point_requests - before.point_requests,
                cache_hits=after.cache_hits - before.cache_hits,
                unique_solves=unique_delta,
                targeted_additions=after.targeted_additions - before.targeted_additions,
            ),
            rho_convergence_records=[(
                axis="rho", level=1, left=0.0, right=1.0, midpoint=1.0,
                position_error_MeV=isfinite(geometry.position_MeV) ? geometry.position_MeV : nothing,
                density_error=isfinite(geometry.density) ? geometry.density : nothing,
                maxwell_area=isfinite(geometry.maxwell_area) ? geometry.maxwell_area : nothing,
                response_rtol=isfinite(geometry.response_rtol) ? geometry.response_rtol : nothing,
                converged=geometry.converged, reason=geometry.reason,
            )],
            cascade_targeted_count=targeted_total,
            cascade_coarse_point_count=length(base_rho_grid),
            cascade_fine_point_count=length(rho_levels[2]),
            cascade_support_low=get(fine, :cascade_support_low, nothing),
            cascade_support_high=get(fine, :cascade_support_high, nothing),
            cascade_support_origin=get(fine, :cascade_support_origin, :none),
        ))
    end
    _append_scan_csv!(aggregate_csv, out_csv)
    return result
end

function _production_classify_temperature_memoized_uniform(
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
        level_start::Int=0,
        level_stop::Int=cfg.max_refine_level_rho,
        output_suffix::AbstractString="memoized",
        require_final_level::Bool=false)
    0 <= level_start <= level_stop || throw(ArgumentError(
        "memoized rho refinement level range is invalid: $(level_start):$(level_stop)",
    ))
    token = replace(@sprintf("%.6f", T_mid), "." => "p", "-" => "m")
    out_csv = joinpath(eval_dir, "prod_eval_T$(token)_$(output_suffix).csv")
    io_mode = isfile(out_csv) ? "a" : "w"
    io_mode == "a" && TrhoScan.ScanCommon.ensure_convergence_header!(out_csv, TrhoScan.LEGACY_HEADER, TrhoScan.HEADER)
    written = Set{Tuple{Float64, Float64, Float64}}()
    if io_mode == "a"
        union!(written, _existing_session_keys(out_csv))
        foreach(row -> push!(written, (T_mid, xi, row.rho)), _production_session_rows(session, T_mid, xi))
    end
    result = open(out_csv, io_mode) do io
        io_mode == "w" && println(io, TrhoScan.HEADER)
        before = TrhoScan.rho_session_snapshot(session)
        level_results = NamedTuple[]
        previous = nothing
        for level in level_start:level_stop
            rho_grid = level == 0 ? copy(base_rho_grid) : _refine_rho_grid(base_rho_grid, level)
            _production_session_scan!(session, io, written, T_mid, xi, rho_grid, reverse_rho,
                p_num, t_num, thermo_quadrature_kwargs)
            curve, _ = _production_session_curve(session, T_mid, xi)
            current = if curve === nothing
                (status=:invalid, mu_transition=nothing, area_residual=nothing,
                 sres=SShapeResult(), rho_hadron=nothing, rho_quark=nothing,
                 maxwell=MaxwellResult(),
                 reason="solver_or_curve_failure", level=level, curve=nothing, out_csv=out_csv)
            else
                mu_vals, rho_vals = curve
                cres = _classify_s_curve(mu_vals, rho_vals;
                    maxwell_options=_production_maxwell_options(cfg),
                    area_tol_good=cfg.area_tol_good, area_tol_bad=cfg.area_tol_bad)
                maxwell = _production_maxwell_or_empty(cres, cfg)
                (status=maxwell.converged ? cres.status : :unknown,
                 mu_transition=cres.mu_transition,
                 area_residual=maxwell.converged ? cres.area_residual : maxwell.area_residual,
                 sres=cres.sres,
                 rho_hadron=maxwell.converged ? maxwell.rho_hadron : nothing,
                 rho_quark=maxwell.converged ? maxwell.rho_quark : nothing,
                 maxwell=maxwell,
                 reason=maxwell.converged ? String(cres.reason) : "maxwell_solver_tolerance_not_met",
                 level=level, curve=curve, out_csv=out_csv)
            end
            geometry = previous === nothing ? PhaseGeometryError(reason="coarse_level_only") :
                _compare_phase_geometry(previous, current, PhaseGeometryTolerances(
                    position_MeV=cfg.rho_position_tol_MeV,
                    density=cfg.rho_density_tol,
                    maxwell_area=cfg.rho_maxwell_area_tol))
            result = merge(current, (
                geometry_converged=geometry.converged,
                position_error_MeV=geometry.position_MeV,
                density_error=geometry.density,
                maxwell_area_gate=geometry.maxwell_area,
            ))
            push!(level_results, result)
            previous = current
            geometry.converged && level > level_start && !require_final_level && break
        end
        coarse = first(level_results)
        fine = last(level_results)
        geometry = get(fine, :geometry_converged, false)
        semantic_status = if coarse.status == :valid && fine.status == :valid && geometry
            :confirmed_first_order
        elseif coarse.status == :invalid && fine.status == :invalid &&
               coarse.reason == "no_s_shape" && fine.reason == "no_s_shape" && geometry
            :confirmed_monotone
        else
            :ambiguous_near_critical
        end
        after = TrhoScan.rho_session_snapshot(session)
        merge(fine, (
            raw_status=fine.status,
            slice_status=semantic_status,
            coarse_status=coarse.status,
            fine_status=fine.status,
            coarse_reason=coarse.reason,
            fine_reason=fine.reason,
            stats=(total=after.unique_solves - before.unique_solves,
                success=(after.unique_solves - before.unique_solves) - (after.failed_points - before.failed_points),
                failure=after.failed_points - before.failed_points),
            cache_stats=(
                point_requests=after.point_requests - before.point_requests,
                cache_hits=after.cache_hits - before.cache_hits,
                unique_solves=after.unique_solves - before.unique_solves,
                targeted_additions=after.targeted_additions - before.targeted_additions,
            ),
            rho_convergence_records=[(
                axis="rho", level=level_start == 0 ? 1 : Int(fine.level),
                left=level_start == 0 ? 0.0 : Float64(max(level_start, fine.level - 1)),
                right=level_start == 0 ? 1.0 : Float64(fine.level),
                midpoint=level_start == 0 ? 1.0 : Float64(fine.level),
                position_error_MeV=isfinite(fine.position_error_MeV) ? fine.position_error_MeV : nothing,
                density_error=isfinite(fine.density_error) ? fine.density_error : nothing,
                maxwell_area=isfinite(fine.maxwell_area_gate) ? fine.maxwell_area_gate : nothing,
                response_rtol=nothing, converged=geometry,
                reason=geometry ? "ok" : "rho_geometry_not_converged",
            )],
        ))
    end
    _append_scan_csv!(aggregate_csv, out_csv)
    return result
end

function _production_session_curve_for_grid(
        session,
        T::Float64,
        xi::Float64,
        rho_grid::AbstractVector)
    rows = NamedTuple[]
    for rho in sort(unique(Float64.(rho_grid)))
        key = (T, xi, rho)
        haskey(session.cache, key) || return nothing, rows
        push!(rows, session.cache[key])
    end
    isempty(rows) && return nothing, rows
    all(row -> row.converged && row.finite, rows) || return nothing, rows
    return ([row.muq_MeV for row in rows], [row.rho for row in rows]), rows
end

"""Return only the rho keys not already materialized in a session slice."""
function _production_session_missing_grid(session, T::Real, xi::Real, rho_grid::AbstractVector)
    T_value = Float64(T)
    xi_value = Float64(xi)
    sort!(unique(Float64[rho for rho in rho_grid if
        !haskey(session.cache, (T_value, xi_value, Float64(rho)))]))
end

function _classify_production_curve(curve, cfg::ProductionPipelineConfig,
        level::Int, out_csv::String)
    curve === nothing && return (
        status=:invalid,
        mu_transition=nothing,
        area_residual=nothing,
        sres=SShapeResult(),
        rho_hadron=nothing,
        rho_quark=nothing,
        maxwell=MaxwellResult(),
        reason="solver_or_curve_failure",
        level=level,
        curve=nothing,
        out_csv=out_csv,
    )
    mu_vals, rho_vals = curve
    cres = _classify_s_curve(mu_vals, rho_vals;
        maxwell_options=_production_maxwell_options(cfg),
        area_tol_good=cfg.area_tol_good, area_tol_bad=cfg.area_tol_bad)
    maxwell = _production_maxwell_or_empty(cres, cfg)
    return (
        status=maxwell.converged ? cres.status : :unknown,
        mu_transition=cres.mu_transition,
        area_residual=maxwell.converged ? cres.area_residual : maxwell.area_residual,
        sres=cres.sres,
        rho_hadron=maxwell.converged ? maxwell.rho_hadron : nothing,
        rho_quark=maxwell.converged ? maxwell.rho_quark : nothing,
        maxwell=maxwell,
        reason=maxwell.converged ? String(cres.reason) : "maxwell_solver_tolerance_not_met",
        level=level,
        curve=curve,
        out_csv=out_csv,
    )
end
