function _production_classify_temperature(
        aggregate_csv::String,
        eval_dir::String,
        T_mid::Float64,
        base_rho_grid::Vector{Float64},
        xi::Float64,
        reverse_rho::Bool,
        seed_policy::Symbol,
        solver_backend::Symbol,
        model_kind::Symbol,
        p_num::Int,
        t_num::Int,
        thermo_quadrature_kwargs::NamedTuple,
        iterations::Int,
        cfg::ProductionPipelineConfig;
        rho_session=nothing,
        rho_prior::Union{Nothing, RhoSupportRefinement.RhoSupportPrior}=nothing,
        work_telemetry::Union{Nothing, SolverWorkTelemetry}=nothing,
        continuation::Symbol=:auto)
    if cfg.rho_refinement_policy === :rho_support_hybrid
        return _production_classify_temperature_hybrid(
            aggregate_csv, eval_dir, T_mid, base_rho_grid, xi, reverse_rho,
            p_num, t_num, thermo_quadrature_kwargs, cfg, rho_session;
            prior=rho_prior,
        )
    elseif cfg.rho_refinement_policy === :rho_support_cascade
        return _production_classify_temperature_cascade(
            aggregate_csv, eval_dir, T_mid, base_rho_grid, xi, reverse_rho,
            p_num, t_num, thermo_quadrature_kwargs, cfg, rho_session;
            prior=rho_prior,
        )
    elseif rho_session !== nothing
        return _production_classify_temperature_memoized_uniform(
            aggregate_csv, eval_dir, T_mid, base_rho_grid, xi, reverse_rho,
            p_num, t_num, thermo_quadrature_kwargs, cfg, rho_session,
        )
    end
    adaptive_cfg = AdaptiveRhoRefinement.AdaptiveRhoConfig(
        slope_tol=cfg.adaptive_slope_tol,
        min_gap=cfg.adaptive_min_gap,
        max_points=cfg.adaptive_max_points,
        digits=cfg.adaptive_digits,
    )

    rho_eval = copy(base_rho_grid)
    last_result = nothing
    previous_result = nothing
    convergence_records = NamedTuple[]
    pass = 1
    scan_total = 0
    scan_success = 0
    scan_failure = 0
    geometry_tol = PhaseGeometryTolerances(
        position_MeV=cfg.rho_position_tol_MeV,
        density=cfg.rho_density_tol,
        maxwell_area=cfg.rho_maxwell_area_tol,
    )

    for level in 0:cfg.max_refine_level_rho
        scan = _run_single_temperature_production_scan(
            aggregate_csv,
            eval_dir,
            T_mid,
            rho_eval,
            xi,
            reverse_rho,
            seed_policy,
            solver_backend,
            model_kind,
            p_num,
            t_num,
            thermo_quadrature_kwargs,
            iterations,
            level,
            pass,
            work_telemetry;
            continuation=continuation,
        )
        pass += 1
        scan_total += scan.stats.total
        scan_success += scan.stats.success
        scan_failure += scan.stats.failure
        if scan.curve === nothing
            last_result = (
                status=:invalid,
                mu_transition=nothing,
                area_residual=nothing,
                sres=SShapeResult(),
                rho_hadron=nothing,
                rho_quark=nothing,
                maxwell=MaxwellResult(),
                reason="no_curve",
                level=level,
                curve=nothing,
                geometry_converged=false,
                position_error_MeV=Inf,
                density_error=Inf,
                maxwell_area_gate=Inf,
                out_csv=scan.out_csv,
            )
            break
        end

        mu_vals, rho_vals = scan.curve
        cres = _classify_s_curve(
            mu_vals,
            rho_vals;
            maxwell_options=_production_maxwell_options(cfg),
            area_tol_good=cfg.area_tol_good,
            area_tol_bad=cfg.area_tol_bad,
        )
        maxwell = _production_maxwell_or_empty(cres, cfg)
        current_result = (
            status=maxwell.converged ? cres.status : :unknown,
            mu_transition=cres.mu_transition,
            area_residual=maxwell.converged ? cres.area_residual : maxwell.area_residual,
            sres=cres.sres,
            rho_hadron=maxwell.converged ? maxwell.rho_hadron : nothing,
            rho_quark=maxwell.converged ? maxwell.rho_quark : nothing,
            maxwell=maxwell,
            reason=maxwell.converged ? String(cres.reason) : "maxwell_solver_tolerance_not_met",
            level=level,
            curve=scan.curve,
            out_csv=scan.out_csv,
        )

        geometry_error = previous_result === nothing ? PhaseGeometryError(reason="coarse_level_only") :
            _compare_phase_geometry(previous_result, current_result, geometry_tol)
        if previous_result !== nothing
            push!(convergence_records, (
                axis="rho",
                level=level,
                left=Float64(level - 1),
                right=Float64(level),
                midpoint=Float64(level),
                position_error_MeV=isfinite(geometry_error.position_MeV) ? geometry_error.position_MeV : nothing,
                density_error=isfinite(geometry_error.density) ? geometry_error.density : nothing,
                maxwell_area=isfinite(geometry_error.maxwell_area) ? geometry_error.maxwell_area : nothing,
                response_rtol=isfinite(geometry_error.response_rtol) ? geometry_error.response_rtol : nothing,
                converged=geometry_error.converged,
                reason=geometry_error.reason,
            ))
        end

        last_result = merge(current_result, (
            geometry_converged=geometry_error.converged,
            position_error_MeV=geometry_error.position_MeV,
            density_error=geometry_error.density,
            maxwell_area_gate=geometry_error.maxwell_area,
        ))

        if cfg.rho_geometry_convergence
            geometry_error.converged && break
            if level == cfg.max_refine_level_rho
                if last_result.status == :valid
                    last_result = merge(last_result, (
                        status=:unknown,
                        reason="rho_geometry_not_converged:$(geometry_error.reason)",
                    ))
                end
                break
            end
            previous_result = current_result
            rho_eval = _refine_rho_grid(base_rho_grid, level + 1)
            continue
        end

        if cres.status != :unknown || !cfg.adaptive_rho || level == cfg.max_refine_level_rho
            break
        end

        additions = AdaptiveRhoRefinement.suggest_refinement_points(rho_vals, mu_vals; config=adaptive_cfg)
        isempty(additions) && break
        previous_result = current_result
        rho_eval = AdaptiveRhoRefinement.merge_rho_values(rho_eval, additions; digits=adaptive_cfg.digits)
    end

    last_result === nothing && error("production rho refinement produced no classification at T=$(T_mid)")
    _append_scan_csv!(aggregate_csv, last_result.out_csv)
    # `rho_geometry_convergence=false` is an explicit legacy/diagnostic
    # opt-out.  In that mode a valid Maxwell slice may remain a confirmed
    # first-order candidate for backwards-compatible boundary consumers, but
    # a monotone certificate is never manufactured from the single rho layer.
    # The default production path keeps the strict two-layer geometry gate.
    geometry_gate_satisfied = !cfg.rho_geometry_convergence || last_result.geometry_converged
    semantic_status = if last_result.status == :valid && geometry_gate_satisfied
        :confirmed_first_order
    elseif last_result.status == :invalid &&
           last_result.reason == "no_s_shape" &&
           last_result.geometry_converged &&
           any(record -> record.reason == "stable_no_s_shape", convergence_records)
        :confirmed_monotone
    else
        :ambiguous_near_critical
    end
    return merge(last_result, (
        raw_status=last_result.status,
        slice_status=semantic_status,
        stats=(total=scan_total, success=scan_success, failure=scan_failure),
        rho_convergence_records=convergence_records,
    ))
end
