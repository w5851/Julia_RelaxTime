include("production_phase/DensityScans.jl")
include("production_phase/TemperatureScans.jl")
include("production_phase/HybridDensitySupport.jl")
include("production_phase/HybridEndpointVerification.jl")
include("production_phase/HybridEndpointLocalRoute.jl")
include("production_phase/HybridTemperatureClassification.jl")
include("production_phase/TemperatureClassification.jl")
include("production_phase/TemperatureSweep.jl")
include("production_phase/ProductionArtifacts.jl")

function run_production_phase_pipeline(model_kind::Symbol=:PNJL;
        T_start::Float64,
        T_end::Float64,
        dT::Float64=5.0,
        rho_grid::AbstractVector=[0.2],
        xi::Real=0.0,
        output_dir::Union{Nothing, String}=nothing,
        profile=:default,
        run_id::Union{Nothing, String}=nothing,
        policy::Symbol=:processed_first,
        solver_backend::Symbol=:models,
        reverse_rho::Bool=true,
        seed_policy::Symbol=:hybrid_continuity,
        continuation::Symbol=:auto,
        p_num::Int=12,
        t_num::Int=4,
        thermo_quadrature_policy::Symbol=:tensor_gauss,
        thermo_quadrature_rtol::Float64=1e-8,
        thermo_quadrature_atol::Float64=1e-10,
        thermo_quadrature_maxevals::Int=10^7,
        iterations::Int=80,
        compute_crossover::Bool=false,
        crossover_method::Symbol=:peak,
        crossover_variable::Symbol=:phi_u,
        crossover_n_mu::Int=12,
        crossover_mu0_only::Bool=false,
        crossover_T_max_MeV::Float64=NaN,
        cep_tol::Float64=0.1,
        temperature_resolution_target_MeV::Float64=NaN,
        cep_max_bisect_iter::Int=20,
        area_tol_good::Float64=1e-4,
        area_tol_bad::Float64=5e-4,
        unknown_budget::Int=5,
        promote_reference::Bool=false,
        promotion_gate_options::NamedTuple=(;),
        cep_adaptive_rho::Bool=true,
        cep_adaptive_slope_tol::Float64=5.0,
        cep_adaptive_min_gap::Float64=0.002,
        cep_adaptive_max_points::Int=32,
        cep_adaptive_digits::Int=6,
        cep_max_refine_level_rho::Int=2,
        rho_geometry_convergence::Bool=true,
        rho_position_tol_MeV::Float64=0.05,
        rho_density_tol::Float64=0.005,
        rho_maxwell_area_tol::Float64=1e-4,
        rho_refinement_policy::Symbol=:uniform_nested,
        rho_support_fine_step::Float64=0.025,
        rho_support_targeted_cap::Int=12,
        rho_support_config::RhoSupportRefinement.RhoSupportConfig=RhoSupportRefinement.RhoSupportConfig(),
        rho_hybrid_verification::RhoHybridVerificationConfig=RhoHybridVerificationConfig(),
        work_telemetry::Union{Nothing, SolverWorkTelemetry}=nothing,
        memoize_uniform::Bool=false,
        adaptive_temperature::Bool=false,
        temperature_max_refine_level::Int=2,
        temperature_position_tol_MeV::Float64=0.10,
        temperature_density_tol::Float64=0.01,
        temperature_maxwell_area_tol::Float64=1e-4)

    _reject_magnetic_phase_route(model_kind)

    thermo_quadrature_kwargs = _phase_thermo_quadrature_kwargs(
        thermo_quadrature_policy,
        thermo_quadrature_rtol,
        thermo_quadrature_atol,
        thermo_quadrature_maxevals,
    )
    model_kind === :PNJL && PNJLIntegrals.validate_rs_anisotropy(xi)
    if thermo_quadrature_policy === :rs_reduced_adaptive && model_kind !== :PNJL
        throw(ArgumentError("rs_reduced_adaptive thermal quadrature is supported only for model_kind=:PNJL"))
    end
    T_start > 0.0 || throw(ArgumentError(
        "production phase pipeline requires T_start > 0 MeV; strict T=0 PNJL five-field solves are Polyakov-degenerate",
    ))
    T_end >= T_start || throw(ArgumentError("T_end must be >= T_start, got $(T_end) < $(T_start)"))
    resolution_target = isfinite(temperature_resolution_target_MeV) ? temperature_resolution_target_MeV : cep_tol
    resolution_target > 0 || throw(ArgumentError("temperature_resolution_target_MeV must be positive, got $(resolution_target)"))
    cep_max_bisect_iter > 0 || throw(ArgumentError("cep_max_bisect_iter must be positive"))
    isfinite(area_tol_good) && area_tol_good > 0 || throw(ArgumentError(
        "area_tol_good must be finite and positive, got $(area_tol_good)",
    ))
    isfinite(area_tol_bad) && area_tol_bad > 0 || throw(ArgumentError(
        "area_tol_bad must be finite and positive, got $(area_tol_bad)",
    ))
    unknown_budget >= 0 || throw(ArgumentError("unknown_budget must be nonnegative, got $(unknown_budget)"))
    cep_max_refine_level_rho >= 0 || throw(ArgumentError("cep_max_refine_level_rho must be nonnegative"))
    rho_refinement_policy in (:uniform_nested, :rho_support_cascade, :rho_support_hybrid) || throw(ArgumentError(
        "rho_refinement_policy must be :uniform_nested, :rho_support_cascade, or :rho_support_hybrid, got $(rho_refinement_policy)",
    ))
    if rho_refinement_policy in (:rho_support_cascade, :rho_support_hybrid)
        rho_support_targeted_cap >= rho_support_config.target_point_count || throw(ArgumentError(
            "rho_support_targeted_cap must cover rho_support_config.target_point_count",
        ))
    end
    rho_support_fine_step > 0 || throw(ArgumentError("rho_support_fine_step must be positive"))
    if rho_refinement_policy in (:rho_support_cascade, :rho_support_hybrid)
        model_kind === :PNJL || throw(ArgumentError("$(rho_refinement_policy) is currently supported only for model_kind=:PNJL"))
        rho_geometry_convergence || throw(ArgumentError("$(rho_refinement_policy) requires rho_geometry_convergence=true"))
        required_level = rho_refinement_policy === :rho_support_hybrid ? 4 : 1
        cep_max_refine_level_rho == required_level || throw(ArgumentError(
            "$(rho_refinement_policy) requires cep_max_refine_level_rho=$(required_level)",
        ))
        if rho_refinement_policy === :rho_support_hybrid
            rho_support_targeted_cap <= 12 || throw(ArgumentError(
                "rho_support_hybrid Stage A targeted cap must be <= 12",
            ))
            rho_hybrid_verification.guard_rule === :extrema_outer_samples_v1 || throw(ArgumentError(
                "rho_support_hybrid requires guard_rule=:extrema_outer_samples_v1",
            ))
            rho_hybrid_verification.point_ranking_version === :stage_b_features_v1 || throw(ArgumentError(
                "rho_support_hybrid requires point_ranking_version=:stage_b_features_v1",
            ))
            rho_hybrid_verification.candidate_policy in MAXWELL_CANDIDATE_POLICIES || throw(ArgumentError(
                "rho_support_hybrid requires a supported Maxwell candidate policy; got $(rho_hybrid_verification.candidate_policy)",
            ))
            rho_hybrid_verification.endpoint_policy in (:bounded_zero_density_v1, :three_crossing_endpoint_local_v2) || throw(ArgumentError(
                "rho_support_hybrid requires endpoint_policy=:bounded_zero_density_v1 or :three_crossing_endpoint_local_v2",
            ))
            rho_hybrid_verification.targeted_cap == rho_support_targeted_cap || throw(ArgumentError(
                "rho_hybrid_verification.targeted_cap must equal rho_support_targeted_cap",
            ))
            rho_hybrid_verification.local_step < rho_support_fine_step || throw(ArgumentError(
                "rho_hybrid_verification.local_step must be finer than rho_support_fine_step",
            ))
            isfinite(rho_hybrid_verification.comparison_epsilon) &&
                rho_hybrid_verification.comparison_epsilon > 0 || throw(ArgumentError(
                    "rho_hybrid_verification.comparison_epsilon must be finite and positive",
                ))
        end
    end
    if rho_geometry_convergence && cep_max_refine_level_rho < 1
        throw(ArgumentError("rho geometry convergence requires cep_max_refine_level_rho >= 1"))
    end
    temperature_max_refine_level >= 0 || throw(ArgumentError("temperature_max_refine_level must be nonnegative"))
    if isfinite(crossover_T_max_MeV)
        crossover_T_max_MeV >= T_start || throw(ArgumentError(
            "crossover_T_max_MeV must be >= T_start, got $(crossover_T_max_MeV)",
        ))
    elseif !isnan(crossover_T_max_MeV)
        throw(ArgumentError("crossover_T_max_MeV must be finite or NaN (use NaN to inherit T_end)"))
    end

    target = resolve_phase_output_target(model_kind; profile=profile, run_id=run_id, policy=policy)
    run_dir = isnothing(output_dir) ? target.run_dir : output_dir
    effective_run_id = isnothing(run_id) ? target.run_id : run_id
    mkpath(run_dir)

    cfg = ProductionPipelineConfig(
        T_start=Float64(T_start),
        T_end=Float64(T_end),
        dT_initial=Float64(dT),
        temperature_resolution_target_MeV=Float64(resolution_target),
        cep_tol_MeV=Float64(resolution_target),
        cep_max_bisect_iter=Int(cep_max_bisect_iter),
        area_tol_good=Float64(area_tol_good),
        area_tol_bad=Float64(area_tol_bad),
        unknown_budget=Int(unknown_budget),
        max_refine_level_rho=Int(cep_max_refine_level_rho),
        adaptive_rho=Bool(cep_adaptive_rho),
        adaptive_slope_tol=Float64(cep_adaptive_slope_tol),
        adaptive_min_gap=Float64(cep_adaptive_min_gap),
        adaptive_max_points=Int(cep_adaptive_max_points),
        adaptive_digits=Int(cep_adaptive_digits),
        rho_geometry_convergence=Bool(rho_geometry_convergence),
        rho_position_tol_MeV=Float64(rho_position_tol_MeV),
        rho_density_tol=Float64(rho_density_tol),
        rho_maxwell_area_tol=Float64(rho_maxwell_area_tol),
        rho_refinement_policy=rho_refinement_policy,
        rho_support_fine_step=Float64(rho_support_fine_step),
        rho_support_targeted_cap=Int(rho_support_targeted_cap),
        rho_support_config=rho_support_config,
        rho_hybrid_verification=rho_hybrid_verification,
        adaptive_temperature=Bool(adaptive_temperature),
        temperature_max_refine_level=Int(temperature_max_refine_level),
        temperature_position_tol_MeV=Float64(temperature_position_tol_MeV),
        temperature_density_tol=Float64(temperature_density_tol),
        temperature_maxwell_area_tol=Float64(temperature_maxwell_area_tol),
        crossover_T_max_MeV=Float64(crossover_T_max_MeV),
    )
    _validate_phase_geometry_tolerances(PhaseGeometryTolerances(
        position_MeV=cfg.rho_position_tol_MeV,
        density=cfg.rho_density_tol,
        maxwell_area=cfg.rho_maxwell_area_tol,
    ))
    _validate_phase_geometry_tolerances(PhaseGeometryTolerances(
        position_MeV=cfg.temperature_position_tol_MeV,
        density=cfg.temperature_density_tol,
        maxwell_area=cfg.temperature_maxwell_area_tol,
    ))
    maxwell_solver_tol = _production_maxwell_solver_tol(cfg)
    active_maxwell_acceptance_tolerances = Float64[cfg.area_tol_good]
    cfg.rho_geometry_convergence && push!(active_maxwell_acceptance_tolerances, cfg.rho_maxwell_area_tol)
    cfg.adaptive_temperature && push!(active_maxwell_acceptance_tolerances, cfg.temperature_maxwell_area_tol)

    temps = _production_temperature_grid(cfg.T_start, cfg.T_end, cfg.dT_initial)
    rho_base = collect(Float64.(rho_grid))
    if cfg.rho_refinement_policy in (:rho_support_cascade, :rho_support_hybrid)
        sort!(rho_base)
        unique!(rho_base)
        length(rho_base) >= 2 || throw(ArgumentError("rho_grid must contain at least two unique values"))
        _validate_rho_support_grid(rho_base, cfg.rho_support_fine_step)
    end
    eval_dir = joinpath(run_dir, "production_eval")
    aggregate_csv = joinpath(run_dir, "trho_scan.csv")
    mkpath(eval_dir)

    rho_session = (cfg.rho_refinement_policy in (:rho_support_cascade, :rho_support_hybrid) || memoize_uniform) ?
        TrhoScan.new_rho_point_session(
            model_kind=model_kind,
            reverse_rho=reverse_rho,
            seed_policy=seed_policy,
            continuation=continuation,
            solver_backend=solver_backend,
            p_num=p_num,
            t_num=t_num,
            iterations=iterations,
            thermo_quadrature_policy=thermo_quadrature_policy,
            thermo_quadrature_rtol=thermo_quadrature_rtol,
            thermo_quadrature_atol=thermo_quadrature_atol,
            thermo_quadrature_maxevals=thermo_quadrature_maxevals,
            telemetry=work_telemetry,
        ) : nothing
    eval_cache = Dict{Float64, NamedTuple}()
    function evaluate_temperature(T::Float64)
        key = round(Float64(T); digits=8)
        if haskey(eval_cache, key)
            return eval_cache[key]
        end
        value = _production_classify_temperature(
            aggregate_csv,
            eval_dir,
            Float64(T),
            rho_base,
            Float64(xi),
            reverse_rho,
            seed_policy,
            solver_backend,
            model_kind,
            p_num,
            t_num,
            thermo_quadrature_kwargs,
            iterations,
            cfg,
            rho_session=rho_session,
            rho_prior=cfg.rho_refinement_policy in (:rho_support_cascade, :rho_support_hybrid) ?
                _select_rho_support_prior(eval_cache, Float64(T)) : nothing,
            work_telemetry=work_telemetry,
            continuation=continuation,
        )
        eval_cache[key] = value
        return value
    end

    unknown_count_fn() = count(res -> get(res, :status, :unknown) == :unknown, values(eval_cache))
    unknown_budget_exhausted() = unknown_count_fn() > cfg.unknown_budget

    first_point_fallback = false
    fallback_start_T_MeV = NaN
    start_idx = 1
    first_eval = evaluate_temperature(temps[1])
    if first_eval.reason == "no_curve"
        for idx in 2:length(temps)
            probe = evaluate_temperature(temps[idx])
            if probe.reason != "no_curve"
                first_point_fallback = true
                fallback_start_T_MeV = temps[idx]
                start_idx = idx
                break
            end
        end
    end

    sweep_order = vcat(temps[start_idx:end], reverse(temps[1:(start_idx - 1)]))
    for T in sweep_order
        evaluate_temperature(Float64(T))
    end
    resolved_temps, temperature_convergence_records =
        _adaptive_production_temperature_refinement!(temps, evaluate_temperature, cfg;
            stop_refinement=unknown_budget_exhausted)

    sweep_records = NamedTuple[]
    boundary = NamedTuple[]
    spinodal = NamedTuple[]
    unknown_count = 0
    forced_invalid_count = 0

    for T in sort(resolved_temps)
        res = evaluate_temperature(Float64(T))
        status = get(res, :slice_status, :ambiguous_near_critical)
        raw_status = res.status
        reason = res.reason
        if raw_status == :unknown
            unknown_count += 1
        end

        if status == :confirmed_first_order && raw_status == :valid
            _push_production_boundary!(boundary, T, res)
            _push_production_spinodal!(spinodal, T, res)
        end

        geometry_scalars = _normalize_production_geometry_scalars(res)

        push!(sweep_records, (
            T_MeV=Float64(T),
            status=status,
            raw_status=raw_status,
            coarse_status=Symbol(get(res, :coarse_status, raw_status)),
            fine_status=Symbol(get(res, :fine_status, raw_status)),
            coarse_reason=String(get(res, :coarse_reason, reason)),
            fine_reason=String(get(res, :fine_reason, reason)),
            cascade_status=Symbol(get(res, :cascade_status, :not_run)),
            cascade_targeted_count=Int(get(res, :cascade_targeted_count, 0)),
            stage_used=Symbol(get(res, :stage_used, :uniform_nested)),
            hybrid_upgrade_reason=String(get(res, :hybrid_upgrade_reason, "not_applicable")),
            hybrid_stage_a_status=Symbol(get(res, :stage_a_status, :not_run)),
            hybrid_stage_b_status=Symbol(get(res, :stage_b_status, :not_run)),
            hybrid_stage_c_status=Symbol(get(res, :stage_c_status, :not_run)),
            hybrid_support_low=Float64(something(get(res, :hybrid_support_low, nothing), NaN)),
            hybrid_support_high=Float64(something(get(res, :hybrid_support_high, nothing), NaN)),
            hybrid_support_mu_low=Float64(something(get(res, :hybrid_support_mu_low, nothing), NaN)),
            hybrid_support_mu_high=Float64(something(get(res, :hybrid_support_mu_high, nothing), NaN)),
            hybrid_guard_status=Symbol(get(res, :hybrid_guard_status, :not_run)),
            hybrid_guard_reason=String(get(res, :hybrid_guard_reason, "not_applicable")),
            hybrid_guard_source=String.(get(res, :hybrid_guard_source, Symbol[])),
            hybrid_targeted_point_count=Int(get(res, :hybrid_targeted_point_count, 0)),
            hybrid_actual_cap=Int(get(res, :hybrid_actual_cap, get(res, :hybrid_targeted_point_count, 0))),
            hybrid_point_ranking_version=String(get(res, :hybrid_point_ranking_version,
                cfg.rho_hybrid_verification.point_ranking_version)),
            hybrid_selected_points=get(res, :hybrid_selected_points, NamedTuple[]),
            hybrid_stage_c_refinement_trace=get(res, :hybrid_stage_c_refinement_trace, NamedTuple[]),
            hybrid_component_geometry=get(res, :hybrid_component_geometry, NamedTuple[]),
            hybrid_stop_reason=String(get(res, :hybrid_stop_reason,
                get(res, :hybrid_upgrade_reason, "not_applicable"))),
            hybrid_support_source=String.(get(res, :hybrid_support_source, Symbol[])),
            hybrid_verification_point_count=Int(get(res, :hybrid_verification_point_count, 0)),
            hybrid_certificate_type=Symbol(get(res, :hybrid_certificate_type, :none)),
            hybrid_endpoint_lower_bound=Float64(something(get(res, :hybrid_endpoint_lower_bound, nothing), NaN)),
            hybrid_endpoint_upper_bound=Float64(something(get(res, :hybrid_endpoint_upper_bound, nothing), NaN)),
            hybrid_endpoint_interpolated_rho_hadron=Float64(something(get(res, :hybrid_endpoint_interpolated_rho_hadron, nothing), NaN)),
            hybrid_endpoint_anchor_rho=Float64(something(get(res, :hybrid_endpoint_anchor_rho, nothing), NaN)),
            hybrid_endpoint_refinement_count=Int(get(res, :hybrid_endpoint_refinement_count, 0)),
            hybrid_endpoint_refinement_trace=get(res, :hybrid_endpoint_refinement_trace, NamedTuple[]),
            hybrid_endpoint_route_kind=Symbol(get(res, :hybrid_endpoint_route_kind, :none)),
            hybrid_endpoint_left_bracket=get(res, :hybrid_endpoint_left_bracket, nothing),
            hybrid_endpoint_right_bracket=get(res, :hybrid_endpoint_right_bracket, nothing),
            maxwell_candidate_count=Int(get(get(res, :maxwell, MaxwellResult()).details, :candidate_count, 0)),
            maxwell_crossing_count=Int(get(get(res, :maxwell, MaxwellResult()).details, :crossing_count, 0)),
            maxwell_near_zero_grid_probe_count=Int(get(get(res, :maxwell, MaxwellResult()).details, :near_zero_grid_probe_count, 0)),
            maxwell_endpoint_dependent=Bool(get(get(res, :maxwell, MaxwellResult()).details, :endpoint_dependent, false)),
            geometry_converged=Bool(get(res, :geometry_converged, false)),
            position_error_MeV=geometry_scalars.position_error_MeV,
            density_error=geometry_scalars.density_error,
            maxwell_area_gate=geometry_scalars.maxwell_area_gate,
            geometry_missing_fields=String.(geometry_scalars.missing_fields),
            geometry_normalization_version=String(geometry_scalars.normalization_version),
            area_residual=Float64(something(res.area_residual, NaN)),
            rho_hadron=Float64(something(res.rho_hadron, NaN)),
            rho_quark=Float64(something(res.rho_quark, NaN)),
            mu_spinodal_hadron_MeV=Float64(something(res.sres.mu_spinodal_hadron, NaN)),
            mu_spinodal_quark_MeV=Float64(something(res.sres.mu_spinodal_quark, NaN)),
            rho_spinodal_hadron=Float64(something(res.sres.rho_spinodal_hadron, NaN)),
            rho_spinodal_quark=Float64(something(res.sres.rho_spinodal_quark, NaN)),
            stats_total=Int(get(res.stats, :total, 0)),
            stats_success=Int(get(res.stats, :success, 0)),
            stats_failure=Int(get(res.stats, :failure, 0)),
            cache_stats=get(res, :cache_stats, (point_requests=0, cache_hits=0, unique_solves=0, targeted_additions=0)),
            mu_transition_MeV=Float64(something(res.mu_transition, NaN)),
            reason=String(reason),
            level=Int(res.level),
        ))
    end

    sort!(sweep_records; by=r -> r.T_MeV)
    sort!(boundary; by=r -> r.T_MeV)
    sort!(spinodal; by=r -> r.T_MeV)
    bracket = _find_production_bracket(sweep_records)
    frontiers = _refine_production_cep_frontiers(
        bracket,
        evaluate_temperature,
        cfg;
        unknown_count_fn=unknown_count_fn,
    )
    frontier_budget_exhausted = frontiers !== nothing && frontiers.budget_exhausted
    unknown_count = unknown_count_fn()
    sweep_result = _materialize_sweep_result(
        sweep_records,
        first_point_fallback,
        fallback_start_T_MeV,
        unknown_count,
        forced_invalid_count,
    )
    cep = if frontiers === nothing
        has_first_order = any(row -> row.status == :confirmed_first_order, sweep_records)
        has_monotone = any(row -> row.status == :confirmed_monotone, sweep_records)
        last_first_order = findlast(row -> row.status == :confirmed_first_order, sweep_records)
        low_T = last_first_order === nothing ? NaN : Float64(sweep_records[last_first_order].T_MeV)
        low_mu = last_first_order === nothing ? NaN : Float64(sweep_records[last_first_order].mu_transition_MeV)
        base_reason = if has_first_order
            "confirmed_first_order_without_monotone_anchor"
        elseif has_monotone
            "no_confirmed_first_order"
        else
            "no_confirmed_phase_anchor"
        end
        CEPResult(
            result_status=has_first_order ? :ambiguous : (has_monotone ? :not_found : :ambiguous),
            T_last_first_order_MeV=low_T,
            mu_last_first_order_MeV=low_mu,
            eval_count=length(eval_cache),
            unknown_count=unknown_count,
            reason=unknown_budget_exhausted() ? "unknown_budget_exceeded:$(base_reason)" : base_reason,
            method=:production_three_state_frontier,
            temperature_resolution_target_MeV=cfg.temperature_resolution_target_MeV,
        )
    else
        low = frontiers.low
        high = frontiers.high
        CEPResult(
            result_status=:ambiguous,
            T_bracket_low_MeV=low.T,
            T_bracket_high_MeV=high.T,
            bracket_width_T_MeV=high.T - low.T,
            T_last_first_order_MeV=low.T,
            mu_last_first_order_MeV=low.mu,
            T_first_monotone_MeV=high.T,
            ambiguity_width_T_MeV=high.T - low.T,
            eval_count=length(eval_cache),
            unknown_count=unknown_count,
            reason=(frontier_budget_exhausted || unknown_budget_exhausted()) ?
                "unknown_budget_exceeded:ambiguous_interval_between_confirmed_first_order_and_monotone" :
                "ambiguous_interval_between_confirmed_first_order_and_monotone",
            method=:production_three_state_frontier,
            temperature_resolution_target_MeV=cfg.temperature_resolution_target_MeV,
        )
    end

    crossover = if compute_crossover
        mu_max = if cep.found && isfinite(cep.mu_cep_MeV)
            cep.mu_cep_MeV
        elseif !isempty(boundary)
            maximum(row.mu_transition_MeV for row in boundary if isfinite(row.mu_transition_MeV))
        else
            300.0
        end
        crossover_bounds = _production_crossover_temperature_bounds(cfg, cep, boundary)
        T_min_mev = crossover_bounds.T_min_MeV
        T_max_mev = crossover_bounds.T_max_MeV
        if T_min_mev < T_max_mev
            build_crossover_line(;
                mu_max_MeV=mu_max,
                T_min_MeV=T_min_mev,
                T_max_MeV=T_max_mev,
                xi=Float64(xi),
                n_mu=crossover_n_mu,
                mu0_only=crossover_mu0_only,
                method=crossover_method,
                variable=crossover_variable,
                model_kind=model_kind,
                solver_backend=solver_backend,
                p_num=p_num,
                t_num=t_num,
                thermo_quadrature_kwargs...,
            )
        else
            NamedTuple[]
        end
    else
        NamedTuple[]
    end

    return _write_production_phase_result(
        model_kind, profile, continuation, xi, rho_base, cfg;
        solver_backend, p_num, t_num, iterations,
        thermo_quadrature_policy, thermo_quadrature_rtol, thermo_quadrature_atol, thermo_quadrature_maxevals,
        crossover_mu0_only, maxwell_solver_tol, active_maxwell_acceptance_tolerances,
        eval_cache, temperature_convergence_records, rho_session,
        cep, boundary, spinodal, crossover, sweep_result, sweep_records,
        unknown_count, unknown_budget_exhausted, forced_invalid_count, frontier_budget_exhausted,
        run_dir, effective_run_id, target, promote_reference, promotion_gate_options,
    )
end
