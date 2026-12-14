function _solve_constraint_fixedmu(
    model::AbstractQCDModel,
    T_fm::Real,
    μ_fm::Real;
    seed_guess::AbstractVector,
    solver::AbstractGapSolver=NLsolveGapSolver(method=:newton, jacobian=:forward, xtol=1e-9, ftol=1e-9),
    xi::Real=0.0,
    p_num::Int=24,
    t_num::Int=8,
    thermo_quadrature_policy::Symbol=_default_finite_policy(model),
    thermo_quadrature_rtol::Float64=1e-8,
    thermo_quadrature_atol::Float64=1e-10,
    thermo_quadrature_maxevals::Int=10^7,
    residual_norm_max::Real=1e-6,
    iterations::Int=1000,
    physicality_check::Function=((_, _) -> true),
    seed_candidates::Union{Nothing, AbstractVector}=nothing,
    hard_constraints::Union{Nothing, AbstractVector{<:HardConstraintRule}}=nothing,
    nlsolve_kwargs...,
)
    iterations > 0 || throw(ArgumentError("iterations must be positive"))
    seed_pool = if seed_candidates === nothing
        _build_default_seed_candidates(seed_guess)
    else
        [Float64.(s) for s in seed_candidates]
    end

    rules = hard_constraints === nothing ? default_hard_constraint_rules(; physicality_check=physicality_check) : hard_constraints

    _ = nlsolve_kwargs

    candidates = NamedTuple[]
    for (seed_index, seed) in enumerate(seed_pool)
        solver_pool = if solver isa NLsolveGapSolver && solver.method != :trust_region
            (
                solver,
                NLsolveGapSolver(
                    method=:trust_region,
                    xtol=solver.xtol,
                    ftol=solver.ftol,
                    jacobian=solver.jacobian,
                ),
            )
        else
            (solver,)
        end

        accepted = false
        # Rescue a stalled Newton search early. If the trust region fails
        # too, allow the original Newton budget for this seed.
        early_rescue = model isa PNJLModel && solver isa NLsolveGapSolver &&
            solver.method === :newton && iterations > 32
        attempts = early_rescue ? (solver_pool...,solver) : solver_pool
        for (index,local_solver) in enumerate(attempts)
            try
                convergence_ref = Ref{Union{Nothing,Bool}}(nothing)
                st = solve_gap(
                    model,
                    T_fm,
                    μ_fm;
                    solver_backend=:models,
                    solver=local_solver,
                    initial_guess=seed,
                    residual_norm_max=residual_norm_max,
                    iterations=early_rescue && index == 1 ? 32 : iterations,
                    xi=xi,
                    p_num=p_num,
                    t_num=t_num,
                    thermo_quadrature_policy=thermo_quadrature_policy,
                    thermo_quadrature_rtol=thermo_quadrature_rtol,
                    thermo_quadrature_atol=thermo_quadrature_atol,
                    thermo_quadrature_maxevals=thermo_quadrature_maxevals,
                    _convergence_ref=convergence_ref,
                )

                raw = _compute_fixedmu_candidate(
                    model,
                    T_fm,
                    μ_fm,
                    st,
                    residual_norm_max;
                    xi=xi,
                    p_num=p_num,
                    t_num=t_num,
                    thermo_quadrature_policy=thermo_quadrature_policy,
                    thermo_quadrature_rtol=thermo_quadrature_rtol,
                    thermo_quadrature_atol=thermo_quadrature_atol,
                    thermo_quadrature_maxevals=thermo_quadrature_maxevals,
                )
                ok, failed = evaluate_hard_constraints(raw, rules)
                convergence = _convergence_from_candidate(raw;
                    solver_converged=convergence_ref[], residual_norm_max,
                    source=convergence_ref[] === nothing ? :gap_postprocess : :gap_nlsolve)
                candidate = (; raw..., hard_constraint_ok=ok, failed_constraints=failed,
                    converged=ok, seed_index=Int(seed_index), convergence)
                push!(candidates, candidate)
                accepted = true
                break
            catch err
                is_numerical_failure(err) || rethrow()
            end
        end

        if !accepted
            push!(candidates, _build_mode_failure_candidate(; state_n=5, mu_n=3, solution_n=5, residual_norm_max=residual_norm_max, seed_index=Int(seed_index)))
        end
    end
    selected = select_pressure_max_candidate(candidates)
    s = selected.selected_candidate

    return (
        converged=s.converged,
        solution=s.solution,
        x_state=s.x_state,
        mu_vec=s.mu_vec,
        omega=s.omega,
        pressure=s.pressure,
        rho_norm=s.rho_norm,
        entropy=s.entropy,
        energy=s.energy,
        masses=s.masses,
        iterations=s.iterations,
        residual_norm=s.residual_norm,
        convergence=_result_convergence(s),
        hard_constraint_ok=s.hard_constraint_ok,
        failed_constraints=s.failed_constraints,
        selection_reason=selected.selection_reason,
        selected_index=selected.selected_index,
        candidate_count=length(candidates),
    )
end
