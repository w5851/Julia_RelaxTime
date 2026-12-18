# Opt-in PNJL branch checks for the BQS freeze-out workflow. All comparisons
# of grand potentials use ONE T and ONE triplet of chemical potentials.
using LinearAlgebra: Symmetric, eigmin, svdvals

# For the KMT mean field dΩ/dφ = Jᵀ (∂Ω_quark/∂M - φ), J = ∂M/∂φ.
# At a singular J, stationarity can hold with an O(1) condensate error.
# Differentiate the regulated vacuum and thermal terms in independent masses.
function _bqs_condensate_error(model::PNJLModel, x, mu, T, settings)
    masses = _mass_from_state(model, x)
    loop = ForwardDiff.gradient(m -> vacuum_contribution(model, m) +
        thermal_contribution(model, m, x[4], x[5], mu, T; settings...), masses)
    return maximum(abs, loop - _to_chiral_triplet(x)) # fm^-3
end

function _bqs_distinct(candidates, tol)
    roots = Int[]
    for (i, c) in pairs(candidates)
        c.converged && c.hard_constraint_ok || continue
        j = findfirst(k -> maximum(abs, candidates[k].solution - c.solution) <= tol, roots)
        if j === nothing
            push!(roots, i)
        elseif c.residual_norm < candidates[roots[j]].residual_norm
            roots[j] = i # only compare residuals of the same root
        end
    end
    return roots
end

# Eliminate both real Polyakov variables along their stationarity equations
# before testing homogeneous chiral stability. The raw 5x5 Hessian need not
# be positive at real μ; holding the loops fixed instead can conceal a saddle.
# At a singular loop block the implicit elimination is unresolved.
function _bqs_chiral_curvature(model, x, mu, params)
    fn = y -> -Conditions._gap_conditions_with_model(model, y, mu, params)
    H = Symmetric(Matrix(ForwardDiff.jacobian(fn, SVector{5}(x)))) # gap = ∇P
    all(isfinite, H) || return NaN
    L = H[4:5, 4:5]
    singular = svdvals(L)
    last(singular) > sqrt(eps(Float64)) * max(1.0, first(singular)) || return NaN
    cross = H[4:5, 1:3]
    effective = H[1:3, 1:3] - transpose(cross) * (L \ cross)
    return eigmin(Symmetric(effective))
end

# For each candidate independently, test for a competing homogeneous phase
# at ITS OWN chemical potentials. Competing fixed-μ solutions need not meet
# the density constraints. A finite seed catalogue is not a global proof.
function _bqs_phase_check(model, candidate, params, settings, seeds, tol, root_tol, iterations)
    x, mu, T = candidate.x_state, candidate.mu_vec, params.T_fm
    curvature = _bqs_chiral_curvature(model, x, mu, params)
    competitors = NamedTuple[]
    state = :accepted
    stationary_trials = 0
    if !(isfinite(curvature) && curvature > 0)
        state = isfinite(curvature) ? :nonpositive_chiral_curvature : :unresolved_curvature
        return (; state, curvature, competitors, stationary_trials)
    end
    f! = Conditions.build_residual!(FixedMu(), mu, params, model)
    for seed in seeds
        trial = try
            nlsolve(f!, Float64.(seed[1:5]); autodiff=:forward, method=:trust_region,
                xtol=1e-13, ftol=1e-12, iterations=iterations)
        catch err
            is_numerical_failure(err) || rethrow()
            nothing
        end
        trial === nothing && continue
        trial.f_converged && trial.residual_norm <= tol || continue
        stationary_trials += 1
        y = SVector{5}(trial.zero)
        maximum(abs, y - x) <= root_tol && continue
        any(c -> maximum(abs, y - c.x) <= root_tol, competitors) && continue
        _is_phi_in_range(y) && _is_mass_positive(_mass_from_state(model, y)) || continue
        _bqs_condensate_error(model, y, mu, T, settings) <= tol || continue
        curv = _bqs_chiral_curvature(model, y, mu, params)
        if !isfinite(curv)
            state = :unresolved_curvature
            break
        end
        curv > 0 || continue
        om = omega(model, y, T, mu; settings...)
        isfinite(om) || continue
        push!(competitors, (; x=y, omega=om, curvature=curv))
        # Fail closed at unresolved coexistence instead of tying by seed order.
        δ = om - candidate.omega
        margin = 1e-9 * max(1.0, abs(om), abs(candidate.omega))
        if δ < -margin
            state = :metastable
        elseif abs(δ) <= margin && state !== :metastable
            state = :possible_coexistence
        end
    end
    stationary_trials == 0 && (state = :unresolved_fixed_mu)
    return (; state, curvature, competitors, stationary_trials)
end

function _select_bqs_phase(model, candidates, params, settings, tol, iterations, trace)
    root_tol = 1e-7
    roots = _bqs_distinct(candidates, root_tol)
    seeds = default_multiseed_candidates_5()
    append!(seeds, [Vector(candidates[i].x_state) for i in roots])
    checks = [_bqs_phase_check(model, candidates[i], params, settings, seeds, tol,
        root_tol, iterations) for i in roots]
    eligible = [i for (i, check) in zip(roots, checks) if check.state === :accepted]
    selected_index = isempty(eligible) ? (isempty(roots) ? 1 : first(roots)) : first(eligible)
    reason = if any(c -> c.state in (:possible_coexistence, :unresolved_fixed_mu, :unresolved_curvature), checks) || length(eligible) > 1
        :ambiguous_bqs_phase
    elseif isempty(eligible)
        :no_physical_bqs_phase
    else
        :unique_bqs_phase
    end
    selected = candidates[selected_index]
    if reason !== :unique_bqs_phase
        selected = (; selected..., converged=false, hard_constraint_ok=false,
            failed_constraints=vcat(selected.failed_constraints, [reason]))
    end
    trace === nothing || trace((; candidates, roots, checks, eligible, selected_index, reason))
    return (; selected_index, selected_candidate=selected, selection_reason=reason,
        eligible_indices=eligible)
end

function _configure_bqs_phase!(kwargs, model, mode, T)
    policy = pop!(kwargs, :bqs_branch_policy, :legacy)
    trace = pop!(kwargs, :bqs_branch_trace, nothing)
    policy in (:legacy, :verified) || throw(ArgumentError("invalid bqs_branch_policy"))
    if policy === :legacy
        trace === nothing || throw(ArgumentError("bqs_branch_trace requires :verified"))
        return false
    end
    model isa PNJLModel || throw(ArgumentError(":verified BQS requires the PNJL model"))
    get(kwargs, :selector, nothing) === nothing &&
        get(kwargs, :semantic_mode, :ground_state) === :ground_state ||
        throw(ArgumentError(":verified BQS requires the built-in ground-state selector"))
    seed = get(kwargs, :seed_guess, nothing)
    seed === nothing && throw(ArgumentError("seed_guess required for BQS"))
    pool = _resolve_optional_seed_candidates(kwargs)
    push!(pool, Float64[seed[1:5]..., kwargs[:mu0][1:3]...])
    append!(pool, seed_catalog(mode, [T]))
    kwargs[:seed_candidates] = pool
    kwargs[:evaluate_all_attempts] = true
    settings = (; xi=get(kwargs, :xi, 0.), p_num=get(kwargs, :p_num, 24),
        t_num=get(kwargs, :t_num, 8),
        thermo_quadrature_policy=get(kwargs, :thermo_quadrature_policy, _default_finite_policy(model)))
    params = GapParams(Float64(T), cached_nodes(settings.p_num, settings.t_num), settings.xi;
        p_num=settings.p_num, t_num=settings.t_num, model_kind=:PNJL,
        thermo_quadrature_policy=settings.thermo_quadrature_policy)
    tol = Float64(get(kwargs, :residual_norm_max, 1e-6))
    iterations = get(kwargs, :iterations, 600)
    kwargs[:selector] = cs -> _select_bqs_phase(model, cs, params, settings, tol, iterations, trace)
    return true
end

