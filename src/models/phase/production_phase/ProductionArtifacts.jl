function _write_production_phase_result(
    model_kind, profile, continuation, xi, rho_base, cfg;
    solver_backend, p_num, t_num, iterations,
    thermo_quadrature_policy, thermo_quadrature_rtol, thermo_quadrature_atol, thermo_quadrature_maxevals,
    crossover_mu0_only, maxwell_solver_tol, active_maxwell_acceptance_tolerances,
    eval_cache, temperature_convergence_records, rho_session,
    cep, boundary, spinodal, crossover, sweep_result, sweep_records,
    unknown_count, unknown_budget_exhausted, forced_invalid_count, frontier_budget_exhausted,
    run_dir, effective_run_id, target, promote_reference, promotion_gate_options,
)
    scan_total = sum((res.stats.total for res in values(eval_cache)); init=0)
    scan_success = sum((res.stats.success for res in values(eval_cache)); init=0)
    scan_failure = sum((res.stats.failure for res in values(eval_cache)); init=0)
    grid_convergence_records = NamedTuple[]
    for record in temperature_convergence_records
        push!(grid_convergence_records, merge((T_MeV=Float64(record.midpoint), xi=Float64(xi)), record))
    end
    for T in sort(collect(keys(eval_cache)))
        res = eval_cache[T]
        for record in res.rho_convergence_records
            push!(grid_convergence_records, merge((T_MeV=Float64(T), xi=Float64(xi)), record))
        end
    end
    rho_unconverged_count = count(record -> record.axis == "rho" && !record.converged, grid_convergence_records)
    temperature_unconverged_count = count(record -> record.axis == "temperature" && !record.converged, grid_convergence_records)

    config_snapshot = Dict(
        "model_kind" => String(model_kind),
        "profile" => String(profile),
        "mode" => "production",
        "continuation" => String(continuation),
        "xi" => Float64(xi),
        "T_start" => cfg.T_start,
        "T_end" => cfg.T_end,
        "dT_initial" => cfg.dT_initial,
        "rho_grid" => rho_base,
        "solver_backend" => String(solver_backend),
        "p_num" => p_num,
        "t_num" => t_num,
        "iterations" => iterations,
        "thermo_quadrature_policy" => String(thermo_quadrature_policy),
        "thermo_quadrature_rtol" => thermo_quadrature_rtol,
        "thermo_quadrature_atol" => thermo_quadrature_atol,
        "thermo_quadrature_maxevals" => thermo_quadrature_maxevals,
        "unknown_budget" => cfg.unknown_budget,
        "temperature_resolution_target_MeV" => cfg.temperature_resolution_target_MeV,
        "cep_tol_MeV" => cfg.cep_tol_MeV,
        "max_refine_level_rho" => cfg.max_refine_level_rho,
        "adaptive_rho" => cfg.adaptive_rho,
        "rho_geometry_convergence" => cfg.rho_geometry_convergence,
        "rho_position_tol_MeV" => cfg.rho_position_tol_MeV,
        "rho_density_tol" => cfg.rho_density_tol,
        "rho_maxwell_area_tol" => cfg.rho_maxwell_area_tol,
        "maxwell_solver_tol" => maxwell_solver_tol,
        "maxwell_solver_tol_factor" => DEFAULT_MAXWELL_SOLVER_TOL_FACTOR,
        "active_maxwell_acceptance_tolerances" => active_maxwell_acceptance_tolerances,
        "rho_refinement_policy" => String(cfg.rho_refinement_policy),
        "rho_support_fine_step" => cfg.rho_support_fine_step,
        "rho_support_targeted_cap" => cfg.rho_support_targeted_cap,
        "rho_hybrid_verification" => Dict(
            "local_step" => cfg.rho_hybrid_verification.local_step,
            "targeted_cap" => cfg.rho_hybrid_verification.targeted_cap,
            "guard_rule" => String(cfg.rho_hybrid_verification.guard_rule),
            "comparison_epsilon" => cfg.rho_hybrid_verification.comparison_epsilon,
            "point_ranking_version" => String(cfg.rho_hybrid_verification.point_ranking_version),
            "candidate_policy" => String(cfg.rho_hybrid_verification.candidate_policy),
            "endpoint_policy" => String(cfg.rho_hybrid_verification.endpoint_policy),
        ),
        "rho_support_config" => Dict(
            "support_slope_tol" => cfg.rho_support_config.support_slope_tol,
            "positive_slope_margin" => cfg.rho_support_config.positive_slope_margin,
            "negative_slope_margin" => cfg.rho_support_config.negative_slope_margin,
            "minimum_negative_secant_run" => cfg.rho_support_config.minimum_negative_secant_run,
            "target_point_count" => cfg.rho_support_config.target_point_count,
            "max_extra_points" => cfg.rho_support_config.max_extra_points,
            "support_expansion_gaps" => cfg.rho_support_config.support_expansion_gaps,
            "local_fit_rmse_tol" => cfg.rho_support_config.local_fit_rmse_tol,
            "near_critical_slope_tol" => cfg.rho_support_config.near_critical_slope_tol,
        ),
        "adaptive_temperature" => cfg.adaptive_temperature,
        "temperature_max_refine_level" => cfg.temperature_max_refine_level,
        "temperature_position_tol_MeV" => cfg.temperature_position_tol_MeV,
        "temperature_density_tol" => cfg.temperature_density_tol,
        "temperature_maxwell_area_tol" => cfg.temperature_maxwell_area_tol,
        "crossover_mu0_only" => crossover_mu0_only,
        "crossover_T_max_MeV" => (isfinite(cfg.crossover_T_max_MeV) ? cfg.crossover_T_max_MeV : cfg.T_end),
    )
    hash_options = (
        mode=:production,
        profile=profile,
        xi=xi,
        T_start=cfg.T_start,
        T_end=cfg.T_end,
        dT=cfg.dT_initial,
        rho_grid=join(rho_base, ","),
        solver_backend=solver_backend,
        continuation=continuation,
        p_num=p_num,
        t_num=t_num,
        iterations=iterations,
        thermo_quadrature_policy=thermo_quadrature_policy,
        thermo_quadrature_rtol=thermo_quadrature_rtol,
        thermo_quadrature_atol=thermo_quadrature_atol,
        thermo_quadrature_maxevals=thermo_quadrature_maxevals,
        temperature_resolution_target_MeV=cfg.temperature_resolution_target_MeV,
        unknown_budget=cfg.unknown_budget,
        rho_geometry_convergence=cfg.rho_geometry_convergence,
        rho_position_tol_MeV=cfg.rho_position_tol_MeV,
        rho_density_tol=cfg.rho_density_tol,
        rho_maxwell_area_tol=cfg.rho_maxwell_area_tol,
        maxwell_solver_tol=maxwell_solver_tol,
        maxwell_solver_tol_factor=DEFAULT_MAXWELL_SOLVER_TOL_FACTOR,
        active_maxwell_acceptance_tolerances=join(active_maxwell_acceptance_tolerances, ","),
        rho_refinement_policy=cfg.rho_refinement_policy,
        rho_support_fine_step=cfg.rho_support_fine_step,
        rho_support_targeted_cap=cfg.rho_support_targeted_cap,
        rho_hybrid_verification_local_step=cfg.rho_hybrid_verification.local_step,
        rho_hybrid_verification_targeted_cap=cfg.rho_hybrid_verification.targeted_cap,
        rho_hybrid_verification_guard_rule=cfg.rho_hybrid_verification.guard_rule,
        rho_hybrid_verification_comparison_epsilon=cfg.rho_hybrid_verification.comparison_epsilon,
        rho_hybrid_verification_point_ranking_version=cfg.rho_hybrid_verification.point_ranking_version,
        rho_hybrid_verification_candidate_policy=cfg.rho_hybrid_verification.candidate_policy,
        rho_hybrid_verification_endpoint_policy=cfg.rho_hybrid_verification.endpoint_policy,
        rho_support_config=join(string(getproperty(cfg.rho_support_config, field)) for field in fieldnames(typeof(cfg.rho_support_config))),
        adaptive_temperature=cfg.adaptive_temperature,
        temperature_max_refine_level=cfg.temperature_max_refine_level,
        temperature_position_tol_MeV=cfg.temperature_position_tol_MeV,
        temperature_density_tol=cfg.temperature_density_tol,
        temperature_maxwell_area_tol=cfg.temperature_maxwell_area_tol,
        crossover_mu0_only=crossover_mu0_only,
        crossover_T_max_MeV=(isfinite(cfg.crossover_T_max_MeV) ? cfg.crossover_T_max_MeV : cfg.T_end),
    )
    if cfg.rho_refinement_policy === :rho_support_hybrid
        config_snapshot["rho_hybrid_local_step"] = cfg.rho_hybrid_verification.local_step
        config_snapshot["rho_hybrid_targeted_cap"] = cfg.rho_hybrid_verification.targeted_cap
        config_snapshot["rho_hybrid_guard_rule"] = String(cfg.rho_hybrid_verification.guard_rule)
        config_snapshot["rho_hybrid_comparison_epsilon"] = cfg.rho_hybrid_verification.comparison_epsilon
        config_snapshot["rho_hybrid_point_ranking_version"] = String(cfg.rho_hybrid_verification.point_ranking_version)
        config_snapshot["rho_hybrid_stage_chain"] = ["stage_a_cascade", "stage_b_dense", "stage_c_local_oracle"]
        hash_options = merge(hash_options, (
            rho_hybrid_local_step=cfg.rho_hybrid_verification.local_step,
            rho_hybrid_targeted_cap=cfg.rho_hybrid_verification.targeted_cap,
            rho_hybrid_guard_rule=cfg.rho_hybrid_verification.guard_rule,
            rho_hybrid_comparison_epsilon=cfg.rho_hybrid_verification.comparison_epsilon,
            rho_hybrid_point_ranking_version=cfg.rho_hybrid_verification.point_ranking_version,
            rho_hybrid_candidate_policy=cfg.rho_hybrid_verification.candidate_policy,
            rho_hybrid_endpoint_policy=cfg.rho_hybrid_verification.endpoint_policy,
        ))
    end
    config_snapshot["config_hash"] = _config_hash(model_kind; hash_options...)

    session_snapshot = rho_session === nothing ? nothing : TrhoScan.rho_session_snapshot(rho_session)
    diagnostics = Dict{String, Any}(
        "mode" => "production",
        "scan_total" => scan_total,
        "scan_success" => scan_success,
        "scan_failure" => scan_failure,
        "curve_count" => length(eval_cache),
        "boundary_count" => length(boundary),
        "spinodal_count" => length(spinodal),
        "crossover_count" => length(crossover),
        "cep_method" => String(cep.method),
        "cep_result_status" => String(cep.result_status),
        "cep_eval_count" => cep.eval_count,
        "cep_unknown_count" => cep.unknown_count,
        "cep_temperature_resolution_target_MeV" => (isfinite(cep.temperature_resolution_target_MeV) ? cep.temperature_resolution_target_MeV : nothing),
        "cep_T_last_first_order_MeV" => (isfinite(cep.T_last_first_order_MeV) ? cep.T_last_first_order_MeV : nothing),
        "cep_T_first_monotone_MeV" => (isfinite(cep.T_first_monotone_MeV) ? cep.T_first_monotone_MeV : nothing),
        "unknown_budget" => cfg.unknown_budget,
        "unknown_budget_observed" => unknown_count,
        "unknown_budget_exhausted" => unknown_budget_exhausted() || frontier_budget_exhausted,
        "first_point_fallback" => sweep_result.first_point_fallback,
        "fallback_start_T_MeV" => (isfinite(sweep_result.fallback_start_T_MeV) ? sweep_result.fallback_start_T_MeV : nothing),
        "forced_invalid_count" => forced_invalid_count,
        "sweep_temperatures_MeV" => sweep_result.temperatures_MeV,
        "sweep_statuses" => String.(sweep_result.statuses),
        "sweep_reasons" => sweep_result.reasons,
        "sweep_records" => sweep_records,
        "rho_unconverged_count" => rho_unconverged_count,
        "temperature_unconverged_count" => temperature_unconverged_count,
        "grid_convergence_records" => grid_convergence_records,
        "rho_refinement_policy" => String(cfg.rho_refinement_policy),
        "rho_support_fine_step" => cfg.rho_support_fine_step,
        "rho_support_targeted_cap" => cfg.rho_support_targeted_cap,
        "rho_hybrid_verification" => Dict(
            "local_step" => cfg.rho_hybrid_verification.local_step,
            "targeted_cap" => cfg.rho_hybrid_verification.targeted_cap,
            "guard_rule" => String(cfg.rho_hybrid_verification.guard_rule),
            "comparison_epsilon" => cfg.rho_hybrid_verification.comparison_epsilon,
            "point_ranking_version" => String(cfg.rho_hybrid_verification.point_ranking_version),
            "candidate_policy" => String(cfg.rho_hybrid_verification.candidate_policy),
            "endpoint_policy" => String(cfg.rho_hybrid_verification.endpoint_policy),
        ),
        "maxwell_solver_tol" => maxwell_solver_tol,
        "maxwell_solver_tol_factor" => DEFAULT_MAXWELL_SOLVER_TOL_FACTOR,
        "active_maxwell_acceptance_tolerances" => active_maxwell_acceptance_tolerances,
        "rho_support_cache" => session_snapshot === nothing ? nothing : Dict(
            "point_requests" => session_snapshot.point_requests,
            "cache_hits" => session_snapshot.cache_hits,
            "unique_solves" => session_snapshot.unique_solves,
            "targeted_additions" => session_snapshot.targeted_additions,
            "failed_points" => session_snapshot.failed_points,
        ),
    )
    if cfg.rho_refinement_policy === :rho_support_hybrid
        diagnostics["rho_hybrid_local_step"] = cfg.rho_hybrid_verification.local_step
        diagnostics["rho_hybrid_targeted_cap"] = cfg.rho_hybrid_verification.targeted_cap
        diagnostics["rho_hybrid_guard_rule"] = String(cfg.rho_hybrid_verification.guard_rule)
        diagnostics["rho_hybrid_comparison_epsilon"] = cfg.rho_hybrid_verification.comparison_epsilon
        diagnostics["rho_hybrid_point_ranking_version"] = String(cfg.rho_hybrid_verification.point_ranking_version)
        diagnostics["rho_hybrid_candidate_policy"] = String(cfg.rho_hybrid_verification.candidate_policy)
        diagnostics["rho_hybrid_endpoint_policy"] = String(cfg.rho_hybrid_verification.endpoint_policy)
        diagnostics["rho_hybrid_stage_counts"] = Dict(
            String(stage) => count(row -> row.stage_used == stage, sweep_records)
            for stage in unique(row.stage_used for row in sweep_records)
        )
    end

    base_result = PhasePipelineResult(
        model_kind=model_kind,
        model_variant="default",
        xi=Float64(xi),
        run_id=effective_run_id,
        cep=cep,
        first_order_boundary=boundary,
        spinodal=spinodal,
        crossover_line=crossover,
        diagnostics=diagnostics,
        config_snapshot=config_snapshot,
    )

    artifact_paths = build_phase_artifacts(base_result; output_dir=run_dir)

    promotion_status = if promote_reference
        promote_phase_artifacts(run_dir;
            reference_root=target.reference_root,
            gate_options=merge((; profile=String(profile)), promotion_gate_options),
            write_reference=true)
    else
        PromotionResult()
    end

    return PhasePipelineResult(
        model_kind=base_result.model_kind,
        model_variant=base_result.model_variant,
        xi=base_result.xi,
        run_id=base_result.run_id,
        cep=base_result.cep,
        first_order_boundary=base_result.first_order_boundary,
        spinodal=base_result.spinodal,
        crossover_line=base_result.crossover_line,
        diagnostics=base_result.diagnostics,
        config_snapshot=base_result.config_snapshot,
        artifact_paths=artifact_paths,
        promotion_status=promotion_status,
    )
end
