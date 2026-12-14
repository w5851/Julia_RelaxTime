module TransportSamplingProfiles

using TOML, SHA
using ..Models: create_model, PNJLModel, solve_multi, FixedMu, HADRON_SEED_5, QUARK_SEED_5
using ..Models: _gap_norm_from_state
using ..TransportWorkflow: WorkflowCache, build_equilibrium_params
import ..TransportWorkflow: solve_gap_and_transport, solve_transport_from_equilibrium

const RT = Main.RelaxTime
const AS = Main.AverageScatteringRate
const PROFILE_ROOT = normpath(joinpath(@__DIR__, "..", "..", "..", "config", "models", "pnjl", "transport_sampling"))

struct SamplingProfile{B,A,Q,T}
    id::String
    source_path::String
    source_sha256::String
    background::B
    a_integral::A
    tau_integral::Q
    terminal_integral::T
    sampling::AS.InvariantMassSamplingConfig
    physics::NamedTuple{(:a_method, :b0_direction),Tuple{Symbol,Symbol}}
    algorithm::Symbol
end

function _section(data, name, int_keys, real_keys)
    raw = data[name]
    Set(keys(raw)) == Set(String.((int_keys..., real_keys...))) ||
        throw(ArgumentError("unsupported or missing fields in sampling profile section $name"))
    integers = map(int_keys) do key
        value = raw[String(key)]
        value isa Integer && !(value isa Bool) && value > 0 ||
            throw(ArgumentError("$name.$key must be a positive integer"))
        Int(value)
    end
    reals = map(real_keys) do key
        value = Float64(raw[String(key)])
        isfinite(value) && value > 0 || throw(ArgumentError("$name.$key must be finite and positive"))
        value
    end
    return NamedTuple{(int_keys..., real_keys...)}((integers..., reals...))
end

const DEFAULT_PROFILE = "invariant_mass_v1"

function load_profile(name_or_path::AbstractString=DEFAULT_PROFILE)
    path = isfile(name_or_path) ? abspath(name_or_path) : joinpath(PROFILE_ROOT, String(name_or_path) * ".toml")
    isfile(path) || throw(ArgumentError("transport sampling profile does not exist: $name_or_path"))
    bytes = read(path)
    data = TOML.parse(String(copy(bytes)))
    required = Set(("schema_version", "id", "algorithm", "background", "a_integral",
        "tau_integral", "terminal_integral", "sampling"))
    fields = Set(keys(data))
    required ⊆ fields && fields ⊆ union(required, Set(("physics",))) ||
        throw(ArgumentError("unsupported sampling profile fields"))
    data["schema_version"] == 1 || throw(ArgumentError("unsupported sampling profile schema"))
    algorithm = Symbol(data["algorithm"])
    algorithm === :invariant_mass ||
        throw(ArgumentError("unknown transport sampling algorithm: $algorithm; expected :invariant_mass"))
    id = String(data["id"])
    isempty(strip(id)) && throw(ArgumentError("sampling profile id must not be empty"))
    # Omitted fields in archived profiles always mean the historical tensor/affine rules.
    rule = pop!(data["background"], "finite_rs_rule", "tensor_gauss")
    rule in ("tensor_gauss", "rs_finite_c2") || throw(ArgumentError("invalid finite_rs_rule: $rule"))
    bg = _section(data, "background", (:p_nodes, :cos_nodes), (:thermal_p_max_inv_fm, :residual_norm_max))
    background = merge(bg, (finite_rs_rule=Symbol(rule),))
    a = _section(data, "a_integral", (:p_nodes, :cos_nodes), (:scale_inv_fm,))
    q = _section(data, "tau_integral", (:p_nodes, :cos_nodes, :phi_nodes, :t_nodes), (:scale_inv_fm,))
    terminal = _section(data, "terminal_integral", (:p_nodes, :cos_nodes), (:scale_inv_fm,))
    sampling_values = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in data["sampling"])
    allowed_sampling = Set(fieldnames(AS.InvariantMassSamplingConfig))
    Set(keys(sampling_values)) ⊆ allowed_sampling ||
        throw(ArgumentError("unsupported fields in sampling section: $(setdiff(Set(keys(sampling_values)), allowed_sampling))"))
    if haskey(sampling_values, :relative_velocity)
        sampling_values[:relative_velocity] = Symbol(sampling_values[:relative_velocity])
    end
    if haskey(sampling_values, :transfer_map)
        value = sampling_values[:transfer_map]
        value isa AbstractString || throw(ArgumentError("transfer_map must be a string"))
        sampling_values[:transfer_map] = Symbol(value)
    end
    sampling = AS.InvariantMassSamplingConfig(; sampling_values...)
    raw_physics = get(data, "physics", Dict("a_method" => "quadrature", "b0_direction" => "aligned"))
    Set(keys(raw_physics)) == Set(("a_method", "b0_direction")) ||
        throw(ArgumentError("physics requires a_method and b0_direction"))
    a_method = RT.AFieldBuilder._normalize_a_build_method(Symbol(raw_physics["a_method"]))
    a_method in (:quadrature, :ward_matched) ||
        throw(ArgumentError("sampling profile requires quadrature or ward_matched A"))
    b0_direction = RT.OneLoopIntegralsCorrection.normalize_b0_direction(Symbol(raw_physics["b0_direction"]))
    physics = (; a_method, b0_direction)
    return SamplingProfile(id, abspath(path), bytes2hex(sha256(bytes)), background, a, q, terminal, sampling, physics, algorithm)
end

function profile_model(profile::SamplingProfile; template=create_model(:PNJL),
    thermal_p_max_inv_fm::Real=profile.background.thermal_p_max_inv_fm)
    isfinite(thermal_p_max_inv_fm) && thermal_p_max_inv_fm > 0 ||
        throw(ArgumentError("thermal_p_max_inv_fm must be positive and finite"))
    p = template.params
    values = NamedTuple{fieldnames(typeof(p))}(Tuple(getfield(p, k) for k in fieldnames(typeof(p))))
    params = typeof(p)(; merge(values, (thermal_p_max_inv_fm=Float64(thermal_p_max_inv_fm),))...)
    rule = profile.background.finite_rs_rule
    if !hasfield(PNJLModel, :finite_rs_rule)
        rule === :tensor_gauss || throw(ArgumentError("finite RS quadrature not available in this model"))
        return PNJLModel(params)
    end
    return PNJLModel(params; finite_rs_rule=rule)
end

function effective_config(profile::SamplingProfile)
    return (
        id=profile.id,
        source_path=profile.source_path,
        source_sha256=profile.source_sha256,
        algorithm=String(profile.algorithm),
        background=profile.background,
        a_integral=profile.a_integral,
        tau_integral=profile.tau_integral,
        terminal_integral=profile.terminal_integral,
        sampling=AS._invariant_sampling_identity(profile.sampling),
        shape_tol=AS._shape_tolerance(profile.sampling),
        a_polarization=profile.physics.a_method === :ward_matched ? "ward_matched_RS" : "full_RS",
        a_coupling=profile.physics.a_method === :ward_matched ? "ward_matched_RS" : "full_RS",
        b0_direction=String(profile.physics.b0_direction),
        sigma_cutoff_inv_fm=Main.Constants_PNJL.Λ_inv_fm,
        internal_density=(p_nodes=max(64, profile.tau_integral.p_nodes), scale_inv_fm=5.0, angular=:exact_RS_Jacobian),
        external_density=(p_nodes=64, cos_nodes=8, p_max_inv_fm=profile.background.thermal_p_max_inv_fm),
        cache_lifecycle="one bounded scattering context per point; 17 diagnostics in REQUIRED_RATE_KEYS_FOR_TAU order",
    )
end

function build_runtime(profile::SamplingProfile=load_profile())
    model = profile_model(profile)
    cache = WorkflowCache()
    cache.model_cache[:PNJL] = model
    q = profile.tau_integral
    p, pw = AS._cached_semi_infinite_momentum_grid(q.p_nodes, q.scale_inv_fm)
    c, cw = AS._cached_interval_grid(-1.0, 1.0, q.cos_nodes)
    phi, phiw = AS._cached_interval_grid(0.0, 2pi, q.phi_nodes)
    t = profile.terminal_integral
    tp, tw = AS._cached_semi_infinite_momentum_grid(t.p_nodes, t.scale_inv_fm)
    tc, tcw = AS._cached_interval_grid(-1.0, 1.0, t.cos_nodes)
    integration = RT.TransportCoefficients.TransportIntegrationConfig(p_grid=tp, p_w=tw, cos_grid=tc, cos_w=tcw)
    tau = (
        p_nodes=q.p_nodes,
        angle_nodes=q.cos_nodes,
        phi_nodes=q.phi_nodes,
        n_sigma_points=q.t_nodes,
        p_grid=p, p_w=pw,
        cos_grid=c, cos_w=cw,
        phi_grid=phi, phi_w=phiw,
        sigma_cutoff=Main.Constants_PNJL.Λ_inv_fm,
        sigma_cache_policy=:invariant_mass,
        sampling_config=profile.sampling,
    )
    return (
        profile=profile,
        model=model,
        workflow_cache=cache,
        tau_kwargs=tau,
        transport_config=integration,
        p_grid=p, p_w=pw,
        cos_grid=c, cos_w=cw,
        phi_grid=phi, phi_w=phiw,
        sigma_cutoff=Main.Constants_PNJL.Λ_inv_fm,
    )
end

function point_state(profile::SamplingProfile, equilibrium, T_inv_fm, mu_inv_fm; xi=0.0,
    propagator_xi_policy::Symbol=:match_thermo)
    propagator_xi_policy in (:match_thermo, :isotropic) || throw(ArgumentError("invalid propagator_xi_policy"))
    parameters = build_equilibrium_params(equilibrium, T_inv_fm, mu_inv_fm; xi=xi)
    masses = NamedTuple{(:u, :d, :s)}(Tuple(Float64.(equilibrium.masses)))
    all(m -> isfinite(m) && m > 0, masses) || throw(ArgumentError("equilibrium masses must be positive and finite"))
    qp = merge(Main.ParameterAdapters.normalize_quark_input(parameters.quark_params), (m=masses,))
    tp = Main.ParameterAdapters.normalize_thermo_input(parameters.thermo_params)
    return fixed_point_state(profile, qp, tp; propagator_xi_policy)
end

"""Construct loop inputs on a supplied background without solving mean field."""
function fixed_point_state(profile::SamplingProfile, qp::NamedTuple, tp::NamedTuple;
    propagator_xi_policy::Symbol=:match_thermo)
    AS._normalize_propagator_xi_policy(propagator_xi_policy)
    if profile.physics.b0_direction !== :aligned
        tp = merge(tp, (b0_direction=profile.physics.b0_direction,))
    end
    a = profile.a_integral
    p, w = AS._cached_semi_infinite_momentum_grid(a.p_nodes, a.scale_inv_fm)
    av = RT.AFieldBuilder.build_A_triplet(qp, tp, p, w; cos_nodes=a.cos_nodes, use_aniso=true,
        a_method=profile.physics.a_method)
    prop_A = propagator_xi_policy === :isotropic ?
        RT.AFieldBuilder.build_A_triplet(qp, tp, p, w; cos_nodes=a.cos_nodes, use_aniso=false) : av
    gu = RT.EffectiveCouplings.calculate_G_from_A(av.u, qp.m.u)
    gs = RT.EffectiveCouplings.calculate_G_from_A(av.s, qp.m.s)
    kc = RT.EffectiveCouplings.calculate_effective_couplings(
        Main.Constants_PNJL.G_fm2, Main.Constants_PNJL.K_fm5, gu, gs)
    return (
        quark_params=merge(qp, (A=av,)),
        thermo_params=tp,
        K_coeffs=kc,
        propagator_quark_params=merge(qp, (A=prop_A,)),
    )
end

function _equivalent_rate(process, qp, tp, pq=qp)
    if process === :dubar_to_dubar && qp.m.u == qp.m.d && qp.μ.u == qp.μ.d &&
       qp.A.u == qp.A.d && pq.A.u == pq.A.d
        return :udbar_to_udbar
    end
    if all(iszero, qp.μ) && tp.Φ == tp.Φbar && all(iszero, pq.μ)
        process === :ubardbar_to_ubardbar && return :ud_to_ud
        process === :ubarubar_to_ubarubar && return :uu_to_uu
        process === :ubarsbar_to_ubarsbar && return :us_to_us
        process === :sbarsbar_to_sbarsbar && return :ss_to_ss
    end
    return process
end

function _profile_rates_parallel(runtime, state, options, on_cache, existing_rates, nworkers)
    keys17 = RT.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU
    resumed = Dict{Symbol,Float64}()
    for k in keys17
        haskey(existing_rates, k) || continue
        v = Float64(existing_rates[k])
        isfinite(v) && v >= 0 || throw(ArgumentError("invalid resumed channel rate: $k"))
        resumed[k] = v
    end
    qp, tp = state.quark_params, state.thermo_params
    pq = state.propagator_quark_params
    unique_processes = Symbol[]
    aliases = Dict{Symbol,Symbol}()
    for k in keys17
        haskey(resumed, k) && continue
        a = _equivalent_rate(k, qp, tp, pq)
        # A resumed scalar has no cross-section table for the callback.
        aliases[k] = haskey(resumed, a) ? k : a
        aliases[k] in unique_processes || push!(unique_processes, aliases[k])
    end
    jobs = Dict(k => i for (i, k) in enumerate(unique_processes))
    output = Vector{Any}(undef, length(jobs))
    cursor = Threads.Atomic{Int}(1)
    @sync for _ in 1:min(nworkers, length(jobs), Threads.nthreads())
        Threads.@spawn begin
            # Mutable last-kinematics slots and quadrature scratch belong to
            # this task. Workers only share the point inputs and job schedule.
            point = RT.PolarizationCache.PointScatteringContext(interpolate_static=true)
            shapes = Dict{Tuple{Float64,Float64,Bool,Float64,Float64,Bool},AS.PairShapeTable}()
            while true
                i = Threads.atomic_add!(cursor, 1)
                i > length(unique_processes) && break
                k = unique_processes[i]
                output[i] = @timed begin
                    prob = AS._prepare_rate_problem(k, qp, tp, state.K_coeffs; options...)
                    AS._build_invariant_mass_cache(k, prob; point_context=point, shapes=shapes)
                end
            end
        end
    end
    rows = NamedTuple[]
    for k in keys17
        haskey(resumed, k) && continue
        a = aliases[k]
        m = output[jobs[a]]
        cache = m.value
        if k !== a
            prob = AS._prepare_rate_problem(k, qp, tp, state.K_coeffs; options...)
            cache = AS.InvariantMassRateCache(
                k, cache.table, cache.rate, cache.estimated_error,
                merge(cache.identity, (process=k,)), prob.context,
                merge(cache.statistics, (evaluations=0, reason="exact_symmetry:" * String(a))),
            )
        end
        row = merge((channel=String(k), seconds=k === a ? m.time : 0.0, allocated_bytes=k === a ? m.bytes : 0,
            rate=cache.rate, estimated_error=cache.estimated_error), cache.statistics)
        resumed[k] = cache.rate
        push!(rows, row)
        isnothing(on_cache) || on_cache(row, cache)
    end
    return resumed, rows
end

function _profile_rates(runtime, state, options, on_cache, existing_rates, channel_workers)
    1 <= channel_workers <= Threads.nthreads() ||
        throw(ArgumentError("channel_workers must be between 1 and the Julia thread count"))
    channel_workers > 1 && return _profile_rates_parallel(runtime, state, options, on_cache, existing_rates, channel_workers)
    # Only the serial pair shares a context. Skip the extra workspace when a
    # channel was resumed or the entire conjugate rate is already an alias.
    pair = !haskey(existing_rates,:us_to_us) && !haskey(existing_rates,:ubarsbar_to_ubarsbar) &&
        _equivalent_rate(:ubarsbar_to_ubarsbar,state.quark_params,state.thermo_params,
            state.propagator_quark_params) !== :us_to_us
    point = RT.PolarizationCache.PointScatteringContext(interpolate_static=true)
    us_amplitudes = pair ? RT.TotalCrossSection._us_amplitudes() : nothing
    rates = Dict{Symbol,Float64}()
    caches = Dict{Symbol,AS.InvariantMassRateCache}()
    diagnostics = NamedTuple[]
    shapes = Dict{Tuple{Float64,Float64,Bool,Float64,Float64,Bool},AS.PairShapeTable}()
    qp, tp = state.quark_params, state.thermo_params
    pq = state.propagator_quark_params
    for process in RT.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU
        if haskey(existing_rates, process)
            value = Float64(existing_rates[process])
            isfinite(value) && value >= 0 || throw(ArgumentError("invalid resumed channel rate: $process"))
            rates[process] = value
            continue
        end
        measured = @timed begin
            prob = AS._prepare_rate_problem(process, qp, tp, state.K_coeffs; options...)
            alias = _equivalent_rate(process, qp, tp, pq)
            if haskey(caches, alias)
                c = caches[alias]
                AS.InvariantMassRateCache(
                    process, c.table, c.rate, c.estimated_error,
                    merge(c.identity, (process=process,)), prob.context,
                    merge(c.statistics, (evaluations=0, reason="exact_symmetry:" * String(alias))),
                )
            else
                AS._build_invariant_mass_cache(process, prob; point_context=point, shapes=shapes,
                    us_amplitudes=us_amplitudes)
            end
        end
        cache = measured.value
        caches[process] = cache
        rates[process] = cache.rate
        row = merge((channel=String(process), seconds=measured.time, allocated_bytes=measured.bytes,
            rate=cache.rate, estimated_error=cache.estimated_error), cache.statistics)
        push!(diagnostics, row)
        on_cache === nothing || on_cache(row, cache)
    end
    return rates, diagnostics
end

"""Run the same named sampling profile as the scan, with both fixed-μ seeds."""
function solve_gap_and_transport(profile::SamplingProfile, T_fm::Real, mu_fm::Real; xi::Real=0.0,
    compute_bulk::Bool=true, channel_workers::Int=1, propagator_xi_policy::Symbol=:match_thermo)
    runtime = build_runtime(profile)
    bg = profile.background
    tol = min(bg.residual_norm_max, 1e-9)
    eq = solve_multi(runtime.model, FixedMu(), T_fm, mu_fm; xi, p_num=bg.p_nodes, t_num=bg.cos_nodes,
        residual_norm_max=tol, seeds=[Float64.(HADRON_SEED_5), Float64.(QUARK_SEED_5)],
        evaluate_all_attempts=true, iterations=40)
    eq.converged && eq.residual_norm <= tol || error("no acceptable equilibrium for profile $(profile.id)")
    return solve_profile_transport(runtime, eq, T_fm, mu_fm; xi, compute_bulk, channel_workers, propagator_xi_policy)
end

function solve_transport_from_equilibrium(profile::SamplingProfile, eq, T_fm::Real, mu_fm::Real; kwargs...)
    return solve_profile_transport(build_runtime(profile), eq, T_fm, mu_fm; kwargs...)
end

"""
    solve_frozen_transport(runtime, qp, tp, densities, entropy; bulk_coeffs, on_channel)

Recompute all 17 scattering channels and terminal transport at a frozen
background. Densities, entropy and isentropic derivatives are supplied by the
caller and never replaced by a new phase or mean-field solve.
"""
function solve_frozen_transport(runtime, qp::NamedTuple, tp::NamedTuple,
    densities::NamedTuple, entropy::Real; bulk_coeffs=nothing, on_channel=nothing,
    existing_rates::AbstractDict=Dict{Symbol,Float64}(), channel_workers::Int=1)
    all(v -> isfinite(v) && v > 0, values(densities)) ||
        throw(ArgumentError("frozen species densities must be positive and finite"))
    isfinite(entropy) && entropy > 0 || throw(ArgumentError("frozen entropy must be positive and finite"))
    state = fixed_point_state(runtime.profile, qp, tp)
    rates, diagnostics = _profile_rates(runtime, state, runtime.tau_kwargs, on_channel, existing_rates, channel_workers)
    inverse = RT.RelaxationTime.relaxation_rates(densities, rates)
    tau = map(inv, inverse)
    config = runtime.transport_config
    tc = RT.TransportCoefficients
    eta, sigma, zeta = tc._terminal_triplet(qp, tp, tau, bulk_coeffs, tc.default_charges(),
        tc.degeneracy_default(), tc.DEFAULT_TRANSPORT_PROVIDER, config)
    all(v -> isfinite(v) && v > 0, (values(tau)..., eta, sigma)) ||
        error("frozen transport returned invalid observables")
    bulk_coeffs === nothing || (isfinite(zeta) && zeta >= 0) ||
        error("frozen transport returned invalid bulk viscosity")
    return (;
        tau,
        tau_inv=inverse,
        rates,
        transport=(; eta, sigma, zeta),
        entropy=Float64(entropy),
        sampling_diagnostics=diagnostics,
        sampling_profile=effective_config(runtime.profile),
        loop_state=state,
    )
end

function solve_profile_transport(runtime, equilibrium, T_inv_fm, mu_inv_fm; xi=0.0,
    compute_bulk::Bool=true, propagator_xi_policy::Symbol=:match_thermo, on_channel=nothing,
    channel_workers::Int=1)
    profile = runtime.profile
    # A residual recorded on a different grid is not evidence that this state
    # solves the requested equations. Validate the supplied branch, never reselect it.
    bg = profile.background
    rule = hasproperty(runtime.model, :finite_rs_rule) ? runtime.model.finite_rs_rule : :tensor_gauss
    rule === bg.finite_rs_rule || throw(ArgumentError("runtime model does not match background rule"))
    limit = min(1e-9, bg.residual_norm_max)
    valid(x) = x isa Real && isfinite(x) && 0 <= x <= limit
    if hasproperty(equilibrium, :residual_norm) && !valid(equilibrium.residual_norm)
        throw(ArgumentError("invariant mass transport requires an equilibrium residual ≤ $limit"))
    end
    residual = _gap_norm_from_state(runtime.model, equilibrium.x_state, equilibrium.mu_vec, T_inv_fm;
        xi, p_num=bg.p_nodes, t_num=bg.cos_nodes)
    valid(residual) || throw(ArgumentError("state fails the profile background equations: $residual > $limit"))
    state_time = @timed point_state(profile, equilibrium, T_inv_fm, mu_inv_fm; xi=xi, propagator_xi_policy=propagator_xi_policy)
    state = state_time.value
    options = merge(runtime.tau_kwargs, (propagator_xi_policy=propagator_xi_policy,
        propagator_quark_params=state.propagator_quark_params))
    callback = isnothing(on_channel) ? nothing : (row, cache) -> on_channel(row)
    measured = @timed _profile_rates(runtime, state, options, callback, (;), channel_workers)
    rates, diagnostics = measured.value
    post = @timed solve_transport_from_equilibrium(equilibrium, T_inv_fm, mu_inv_fm; xi=xi,
        compute_tau=true, compute_bulk, p_num=profile.background.p_nodes, t_num=profile.background.cos_nodes,
        K_coeffs=state.K_coeffs, tau_kwargs=(existing_rates=rates,),
        transport_config=runtime.transport_config, workflow_cache=runtime.workflow_cache,
        bulk_residual_tol=1e-10)
    result = post.value
    compute_bulk && result.bulk_coeffs === nothing && error("profile transport requires converged bulk derivatives")
    values = (Tuple(result.tau)..., result.transport.eta, result.transport.sigma, result.thermo_background.entropy)
    all(v -> isfinite(v) && v > 0, values) || error("profile transport returned invalid observables")
    compute_bulk && !(isfinite(result.transport.zeta) && result.transport.zeta >= 0) &&
        error("profile transport returned invalid bulk viscosity")
    rate_values = NamedTuple{RT.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU}(
        Tuple(rates[k] for k in RT.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU))
    return merge(result, (
        rates=rate_values,
        sampling_diagnostics=diagnostics,
        sampling_profile=effective_config(profile),
        stage_profile=(
            a_couplings=(seconds=state_time.time, bytes=state_time.bytes),
            rates=(seconds=measured.time, bytes=measured.bytes),
            post=(seconds=post.time, bytes=post.bytes),
            bulk=result.bulk_profile,
        ),
    ))
end

end # module TransportSamplingProfiles
