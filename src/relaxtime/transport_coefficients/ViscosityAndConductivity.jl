# One common distribution pass when the kinetic and derivative masses agree.
# A custom provider may deliberately give the bulk kernel a different mass or
# chemical potential; retain the separate formulas in that case.
function _terminal_triplet(q,tp,tau,bulk,charges,degeneracy,provider,config)
    caps=_provider_caps(provider)
    T,xi=tp.T,get(tp,:ξ,0.0)
    if bulk!==nothing && any(_SPECIES_ALL) do sp
        fl=_FLAVORS[_flavor_index(sp)]
        _mass_for_species(provider,caps,sp,q,tp)!=bulk.masses[_flavor_index(sp)] ||
            _mu_for_species(provider,caps,sp,q,tp)!=_mu_for_species(provider,caps,fl,q,tp)
    end
        return (shear_viscosity(q,tp;tau,degeneracy,provider,config),
            electric_conductivity(q,tp;tau,charges,degeneracy,provider,config),
            bulk_viscosity_isentropic(q,tp;tau,bulk_coeffs_isentropic=bulk,provider,config))
    end
    _validate_transport_inputs(q,tp,tau,config;provider,charges,bulk_coeffs_isentropic=bulk)
    p,pw=_p_quadrature(config)
    c,cw=iszero(xi) ? ((0.0,),(2.0,)) : _cos_quadrature(config)
    eta=sigma=zeta=0.0
    for i in eachindex(p), j in eachindex(c)
        p2=p[i]^2
        weight=pw[i]*cw[j]/2
        for sp in _SPECIES_ALL
            E,_,_,ff,t=_species_transport_state(provider,caps,sp,p[i],c[j],xi,q,tp,tau)
            base=weight*p2/(E*E)*t*ff
            eta+=base*p2^2
            sigma+=base*p2*_q2_for_species(sp,charges)
            if bulk!==nothing
                idx=_flavor_index(sp)
                mu=_mu_for_species(provider,caps,sp,q,tp)
                B=_bulk_isentropic_B(p[i],bulk.masses[idx],mu,T,bulk.v_n_sq,
                    bulk.dμB_dT_sigma,bulk.dM_dT[idx],bulk.dM_dμB[idx],!_is_quark_species(sp),E)
                zeta+=base*B^2
            end
        end
    end
    return eta*degeneracy/(30π^2*T),sigma*degeneracy/(6π^2*T),
        bulk===nothing ? NaN : zeta*N_color/(9π^2*T)
end

"""Unified bulk viscosity entry. Currently supports `formula=:isentropic`."""
function bulk_viscosity(
    quark_params::Union{NamedTuple,QuarkParams},
    thermo_params::Union{NamedTuple,ThermoParams};
    formula::Symbol=:isentropic,
    bulk_coeffs_isentropic::Union{Nothing,NamedTuple}=nothing,
    bulk_coeffs::Union{Nothing,NamedTuple}=nothing,
    kwargs...
)::Float64
    formula === :isentropic || error("Unsupported bulk viscosity formula: $formula. Supported formulas: (:isentropic,)")
    coeffs = bulk_coeffs_isentropic === nothing ? bulk_coeffs : bulk_coeffs_isentropic
    coeffs === nothing && throw(ArgumentError(
        "bulk_viscosity requires bulk_coeffs_isentropic (or legacy alias bulk_coeffs) when formula=:isentropic",
    ))
    return bulk_viscosity_isentropic(quark_params, thermo_params; bulk_coeffs_isentropic=coeffs, kwargs...)
end
"""
    shear_viscosity(quark_params, thermo_params; tau, ...)

剪切粘滞系数 η（RTA）。

积分公式：
- 各向同性 (ξ=0): η = (1/15T) × (1/2π²) × ∫ dp p⁶/E_kin² × g × τ × f(1-f)
- 各向异性 (ξ≠0): η = (1/15T) × (1/4π²) × ∫ dp ∫ d(cosθ) p⁶/E_kin² × g × τ × f_ξ(1-f_ξ)
"""
function shear_viscosity(
    quark_params::Union{NamedTuple,QuarkParams},
    thermo_params::Union{NamedTuple,ThermoParams};
    tau::NamedTuple,
    degeneracy::Float64=degeneracy_default(),
    provider=DEFAULT_TRANSPORT_PROVIDER,
    config::Union{Nothing,TransportIntegrationConfig}=nothing,
    kwargs...
)::Float64
    quark_params = normalize_quark_input(quark_params)
    thermo_params = normalize_thermo_input(thermo_params)
    T = thermo_params.T

    effective_config = _effective_transport_config(config, kwargs)
    _validate_transport_inputs(quark_params, thermo_params, tau, effective_config; provider=provider)

    integral = _integrate_species_sum(quark_params, thermo_params, tau, provider, effective_config) do p, sp, E_kin, E_dist, f, ff, τ
        p2 = p * p
        p6 = p2 * p2 * p2
        return p6 / (E_kin * E_kin) * (degeneracy * τ * ff)
    end

    return (1.0 / (15.0 * T)) * integral
end

"""
    electric_conductivity(quark_params, thermo_params; tau, charges, ...)

电导率 σ（RTA）。

积分公式：
- 各向同性 (ξ=0): σ = (1/3T) × (1/2π²) × ∫ dp p⁴q²/E_kin² × g × τ × f(1-f)
- 各向异性 (ξ≠0): σ = (1/3T) × (1/4π²) × ∫ dp ∫ d(cosθ) p⁴q²/E_kin² × g × τ × f_ξ(1-f_ξ)
"""
function electric_conductivity(
    quark_params::Union{NamedTuple,QuarkParams},
    thermo_params::Union{NamedTuple,ThermoParams};
    tau::NamedTuple,
    charges::NamedTuple=default_charges(),
    degeneracy::Float64=degeneracy_default(),
    provider=DEFAULT_TRANSPORT_PROVIDER,
    config::Union{Nothing,TransportIntegrationConfig}=nothing,
    kwargs...
)::Float64
    quark_params = normalize_quark_input(quark_params)
    thermo_params = normalize_thermo_input(thermo_params)
    T = thermo_params.T

    effective_config = _effective_transport_config(config, kwargs)
    _validate_transport_inputs(quark_params, thermo_params, tau, effective_config; provider=provider, charges=charges)

    integral = _integrate_species_sum(quark_params, thermo_params, tau, provider, effective_config) do p, sp, E_kin, E_dist, f, ff, τ
        p2 = p * p
        p4 = p2 * p2
        return p4 * _q2_for_species(sp, charges) / (E_kin * E_kin) * (degeneracy * τ * ff)
    end

    return (1.0 / (3.0 * T)) * integral
end

@inline function _bulk_isentropic_B(
    p::Float64,
    m::Float64,
    μ::Float64,
    T::Float64,
    v_n_sq::Float64,
    dμB_dT_sigma::Float64,
    dM_dT::Float64,
    dM_dμB::Float64,
    is_antiquark::Bool,
    E_kin::Float64,
)::Float64
    dE_dT = (m / E_kin) * dM_dT
    dE_dμB = (m / E_kin) * dM_dμB
    b_q = 1.0 / 3.0

    if is_antiquark
        x = E_kin + μ
        dx_dT_sigma = dE_dT + (dE_dμB + b_q) * dμB_dT_sigma
    else
        x = E_kin - μ
        dx_dT_sigma = dE_dT + (dE_dμB - b_q) * dμB_dT_sigma
    end

    dxt_dT_sigma = dx_dT_sigma / T - x / T^2
    return p * p + 3.0 * v_n_sq * T^2 * E_kin * dxt_dT_sigma
end

"""
    bulk_viscosity_isentropic(quark_params, thermo_params; tau, bulk_coeffs_isentropic, ...)

体粘滞系数 ζ（RTA，等熵声速形式）。

使用 Albright and Kapusta (2016) Eq. (138) 的量子统计形式（经典统计版本为 Eq. (111)）：
    ζ = (N_c)/(9π²T) Σ_a ∫dp (p²/E_kin²)·[τ_a·f_a·(1-f_a)·B_a² + τ_ā·f_ā·(1-f_ā)·B_ā²]

其中 B = p² + 3·v_n²·T²·E_kin·∂[(E_kin∓μ)/T]/∂T|_σ，分布 f_a 使用 E_dist 作为 RS 自变量。

输入 `bulk_coeffs_isentropic` 应使用 `Models.bulk_viscosity_coefficients` 的返回值。
"""
function bulk_viscosity_isentropic(
    quark_params::Union{NamedTuple,QuarkParams},
    thermo_params::Union{NamedTuple,ThermoParams};
    tau::NamedTuple,
    bulk_coeffs_isentropic::NamedTuple,
    provider=DEFAULT_TRANSPORT_PROVIDER,
    config::Union{Nothing,TransportIntegrationConfig}=nothing,
    kwargs...
)::Float64
    quark_params = normalize_quark_input(quark_params)
    thermo_params = normalize_thermo_input(thermo_params)
    T = thermo_params.T
    Φ = thermo_params.Φ
    Φbar = thermo_params.Φbar
    ξ = get(thermo_params, :ξ, 0.0)

    # 从 bulk_coeffs_isentropic 提取系数
    v_n_sq = bulk_coeffs_isentropic.v_n_sq
    dμB_dT_sigma = bulk_coeffs_isentropic.dμB_dT_sigma
    masses = bulk_coeffs_isentropic.masses  # 使用模型给出的质量（可能为负，物理上保留）
    dM_dT = bulk_coeffs_isentropic.dM_dT
    dM_dμB = bulk_coeffs_isentropic.dM_dμB

    effective_config = _effective_transport_config(config, kwargs)
    caps = _provider_caps(provider)
    _validate_transport_inputs(
        quark_params,
        thermo_params,
        tau,
        effective_config;
        provider=provider,
        bulk_coeffs_isentropic=bulk_coeffs_isentropic,
    )
    nodes_p, weights_p = _p_quadrature(effective_config)

    # 系数：N_c / (9π²T)
    # 注意：Fortran 公式中的积分是直接对 p 积分，没有额外的相空间测度因子
    # 所以这里不需要乘 1/(2π²)
    prefactor = Float64(N_color) / (9.0 * π^2 * T)

    flavors = _FLAVORS

    function one_flavor_pair_contrib(flavor::Symbol, p::Float64, cosθ::Float64)
        sp_q = flavor
        sp_aq = _anti_species(flavor)

        idx = _flavor_index(sp_q)
        m = masses[idx]
        μ = _mu_for_species(provider, caps, sp_q, quark_params, thermo_params)
        E_kin = _energy_for_kinematics(provider, p, m)
        E_dist = (ξ == 0.0 || !caps.has_energy_from_p_aniso) ? E_kin : _energy_for_distribution(provider, caps, p, m, ξ, cosθ)

        f_q = distribution_for_species_from_E(provider, caps, sp_q, E_dist, p, m, μ, T, Φ, Φbar, ξ, cosθ)
        f_aq = distribution_for_species_from_E(provider, caps, sp_aq, E_dist, p, m, μ, T, Φ, Φbar, ξ, cosθ)

        ff_q = fermi_factor(f_q)
        ff_aq = fermi_factor(f_aq)

        τ_q = tau_for_species(sp_q, tau)
        τ_aq = tau_for_species(sp_aq, tau)

        B_q = _bulk_isentropic_B(p, m, μ, T, v_n_sq, dμB_dT_sigma, dM_dT[idx], dM_dμB[idx], false, E_kin)
        B_aq = _bulk_isentropic_B(p, m, μ, T, v_n_sq, dμB_dT_sigma, dM_dT[idx], dM_dμB[idx], true, E_kin)

        # 积分核：(p²/E²) × τ × f(1-f) × B²
        kernel_q = (p * p / (E_kin * E_kin)) * τ_q * ff_q * B_q^2
        kernel_aq = (p * p / (E_kin * E_kin)) * τ_aq * ff_aq * B_aq^2

        return kernel_q + kernel_aq
    end

    if ξ == 0.0
        acc = integrate_p(nodes_p, weights_p) do p
            inner = 0.0
            for fl in flavors
                inner += one_flavor_pair_contrib(fl, p, 0.0)
            end
            return inner
        end
        return prefactor * acc
    else
        nodes_cos, weights_cos = _cos_quadrature(effective_config)
        acc = integrate_p_cos(nodes_p, weights_p, nodes_cos, weights_cos) do p, c
            inner = 0.0
            for fl in flavors
                inner += one_flavor_pair_contrib(fl, p, c)
            end
            return inner
        end
        # 各向异性情况下需要除以角度积分的归一化因子 2
        return prefactor * acc / 2.0
    end
end
