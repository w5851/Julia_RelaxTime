const TWO_PI = 2.0 * π
const ENERGY_FLOOR = sqrt(eps(Float64))

const _SPECIES_ALL = (:u, :d, :s, :ubar, :dbar, :sbar)
const _FLAVORS = (:u, :d, :s)
const _CONSERVED_CHARGES = (:B, :Q, :S)

# 自然单位制中的元电荷: e = sqrt(4πα)
const e_natural = sqrt(4.0 * π * α)

const _TRANSPORT_INTEGRATION_KEYS = (
    :p_nodes,
    :p_max,
    :p_grid,
    :p_w,
    :cos_nodes,
    :cos_grid,
    :cos_w,
)

struct TransportIntegrationConfig
    p_nodes::Int
    p_max::Float64
    p_grid::Union{Nothing,Vector{Float64}}
    p_w::Union{Nothing,Vector{Float64}}
    cos_nodes::Int
    cos_grid::Union{Nothing,Vector{Float64}}
    cos_w::Union{Nothing,Vector{Float64}}
end

function TransportIntegrationConfig(;
    p_nodes::Int=length(DEFAULT_MOMENTUM_NODES),
    p_max::Float64=10.0,
    p_grid::Union{Nothing,Vector{Float64}}=nothing,
    p_w::Union{Nothing,Vector{Float64}}=nothing,
    cos_nodes::Int=length(DEFAULT_COSΘ_NODES),
    cos_grid::Union{Nothing,Vector{Float64}}=nothing,
    cos_w::Union{Nothing,Vector{Float64}}=nothing,
)
    require_positive_integer("TransportIntegrationConfig.p_nodes", p_nodes)
    require_positive_integer("TransportIntegrationConfig.cos_nodes", cos_nodes)
    require_positive_finite("TransportIntegrationConfig.p_max", p_max)
    validate_grid_weight_pair("TransportIntegrationConfig", "p_grid", p_grid, "p_w", p_w)
    validate_grid_weight_pair("TransportIntegrationConfig", "cos_grid", cos_grid, "cos_w", cos_w)
    return TransportIntegrationConfig(p_nodes, p_max, p_grid, p_w, cos_nodes, cos_grid, cos_w)
end

const DEFAULT_TRANSPORT_CONFIG = TransportIntegrationConfig()

@inline function _merge_transport_integration_config(
    base::TransportIntegrationConfig,
    overrides::Base.Pairs,
)::TransportIntegrationConfig
    unknown = Symbol[]
    for k in keys(overrides)
        k in _TRANSPORT_INTEGRATION_KEYS || push!(unknown, k)
    end
    isempty(unknown) || error(
        "Unknown integration keyword(s): $(unknown). Allowed keys: $(_TRANSPORT_INTEGRATION_KEYS)"
    )

    return TransportIntegrationConfig(
        p_nodes=get(overrides, :p_nodes, base.p_nodes),
        p_max=get(overrides, :p_max, base.p_max),
        p_grid=get(overrides, :p_grid, base.p_grid),
        p_w=get(overrides, :p_w, base.p_w),
        cos_nodes=get(overrides, :cos_nodes, base.cos_nodes),
        cos_grid=get(overrides, :cos_grid, base.cos_grid),
        cos_w=get(overrides, :cos_w, base.cos_w),
    )
end

@inline energy_from_p(p::Float64, m::Float64) = sqrt(p * p + m * m)

@inline function energy_from_p_aniso(p::Float64, m::Float64, ξ::Float64, cosθ::Float64)
    return sqrt(p * p + m * m + ξ * (p * cosθ)^2)
end

const DEFAULT_TRANSPORT_PROVIDER = (
    energy_from_p=energy_from_p,
    energy_from_p_aniso=energy_from_p_aniso,
    quark_distribution=quark_distribution,
    antiquark_distribution=antiquark_distribution,
    quark_distribution_aniso=quark_distribution_aniso,
    antiquark_distribution_aniso=antiquark_distribution_aniso,
    prefer_energy_aniso=true,
)

@inline default_transport_provider() = DEFAULT_TRANSPORT_PROVIDER

@inline function degeneracy_default()::Float64
    return 2.0 * Float64(N_color)
end

"""
    default_charges()

返回夸克电荷（自然单位制）。

在自然单位制中，元电荷 e = √(4πα)，其中 α ≈ 1/137 是精细结构常数。
夸克电荷为：
- u夸克: q_u = (2/3)e
- d夸克: q_d = (-1/3)e
- s夸克: q_s = (-1/3)e
"""
@inline function default_charges()
    return (u = (2.0 / 3.0) * e_natural, d = (-1.0 / 3.0) * e_natural, s = (-1.0 / 3.0) * e_natural)
end


@inline function fermi_factor(f::Float64)
    return f * (1.0 - f)
end

@inline function _is_quark_species(species::Symbol)::Bool
    return species === :u || species === :d || species === :s
end

@inline function _flavor_index(species::Symbol)::Int
    if species === :u || species === :ubar
        return 1
    elseif species === :d || species === :dbar
        return 2
    elseif species === :s || species === :sbar
        return 3
    end
    error("Unknown species: $species")
end

@inline function _anti_species(flavor::Symbol)::Symbol
    if flavor === :u
        return :ubar
    elseif flavor === :d
        return :dbar
    elseif flavor === :s
        return :sbar
    end
    error("Unknown flavor: $flavor")
end

@inline function _q2_for_species(species::Symbol, charges::NamedTuple)::Float64
    idx = _flavor_index(species)
    if idx == 1
        return charges.u^2
    elseif idx == 2
        return charges.d^2
    end
    return charges.s^2
end

@inline function _provider_caps(provider)
    return (
        has_energy_from_p_aniso=hasproperty(provider, :energy_from_p_aniso),
        has_quark_distribution_aniso=hasproperty(provider, :quark_distribution_aniso),
        has_antiquark_distribution_aniso=hasproperty(provider, :antiquark_distribution_aniso),
        has_mass_for_species=hasproperty(provider, :mass_for_species),
        has_mu_for_species=hasproperty(provider, :mu_for_species),
        prefer_energy_aniso=(hasproperty(provider, :prefer_energy_aniso) && provider.prefer_energy_aniso === true),
    )
end

@inline function _energy_for_kinematics(provider, p::Float64, m::Float64)::Float64
    return max(provider.energy_from_p(p, m), ENERGY_FLOOR)
end

@inline function _energy_for_distribution(
    provider,
    caps::NamedTuple,
    p::Float64,
    m::Float64,
    ξ::Float64,
    cosθ::Float64,
)::Float64
    raw_E_dist = if ξ == 0.0 || !caps.has_energy_from_p_aniso
        provider.energy_from_p(p, m)
    else
        provider.energy_from_p_aniso(p, m, ξ, cosθ)
    end
    return max(raw_E_dist, ENERGY_FLOOR)
end

@inline function distribution_for_species_from_E(
    provider,
    caps::NamedTuple,
    species::Symbol,
    E_dist::Float64,
    p::Float64,
    m::Float64,
    μ::Float64,
    T::Float64,
    Φ::Float64,
    Φbar::Float64,
    ξ::Float64,
    cosθ::Float64
)
    if ξ == 0.0
        if _is_quark_species(species)
            return provider.quark_distribution(E_dist, μ, T, Φ, Φbar)
        else
            return provider.antiquark_distribution(E_dist, μ, T, Φ, Φbar)
        end
    else
        is_quark = _is_quark_species(species)

        has_energy_passthrough = caps.has_energy_from_p_aniso
        has_aniso_distribution = is_quark ? caps.has_quark_distribution_aniso : caps.has_antiquark_distribution_aniso

        if has_energy_passthrough && (caps.prefer_energy_aniso || !has_aniso_distribution)
            return is_quark ? provider.quark_distribution(E_dist, μ, T, Φ, Φbar) : provider.antiquark_distribution(E_dist, μ, T, Φ, Φbar)
        end

        if has_aniso_distribution
            return is_quark ? provider.quark_distribution_aniso(p, m, μ, T, Φ, Φbar, ξ, cosθ) : provider.antiquark_distribution_aniso(p, m, μ, T, Φ, Φbar, ξ, cosθ)
        end

        error(
            "provider does not support anisotropic distribution: missing $(is_quark ? :quark_distribution_aniso : :antiquark_distribution_aniso) and no energy passthrough available (need :energy_from_p_aniso + :quark_distribution/:antiquark_distribution)"
        )
    end
end

@inline function distribution_for_species_from_E(
    provider,
    species::Symbol,
    E_dist::Float64,
    p::Float64,
    m::Float64,
    μ::Float64,
    T::Float64,
    Φ::Float64,
    Φbar::Float64,
    ξ::Float64,
    cosθ::Float64
)
    caps = _provider_caps(provider)
    return distribution_for_species_from_E(provider, caps, species, E_dist, p, m, μ, T, Φ, Φbar, ξ, cosθ)
end

@inline function distribution_for_species(
    provider,
    species::Symbol,
    p::Float64,
    m::Float64,
    μ::Float64,
    T::Float64,
    Φ::Float64,
    Φbar::Float64,
    ξ::Float64,
    cosθ::Float64
)
    caps = _provider_caps(provider)
    E_dist = _energy_for_distribution(provider, caps, p, m, ξ, cosθ)
    return distribution_for_species_from_E(provider, caps, species, E_dist, p, m, μ, T, Φ, Φbar, ξ, cosθ)
end

@inline function _energy_for_distribution(provider, p::Float64, m::Float64, ξ::Float64, cosθ::Float64)::Float64
    caps = _provider_caps(provider)
    return _energy_for_distribution(provider, caps, p, m, ξ, cosθ)
end

@inline function mass_for_species(species::Symbol, quark_params::Union{NamedTuple,QuarkParams})::Float64
    idx = _flavor_index(species)
    if idx == 1
        return quark_params.m.u
    elseif idx == 2
        return quark_params.m.d
    else
        return quark_params.m.s
    end
end

@inline function mu_for_species(species::Symbol, quark_params::Union{NamedTuple,QuarkParams})::Float64
    idx = _flavor_index(species)
    if idx == 1
        return quark_params.μ.u
    elseif idx == 2
        return quark_params.μ.d
    elseif idx == 3
        return quark_params.μ.s
    end
    error("Unknown species: $species")
end

@inline function _mass_for_species(provider, species::Symbol, quark_params, thermo_params)::Float64
    if hasproperty(provider, :mass_for_species)
        return provider.mass_for_species(species, quark_params, thermo_params)
    end
    return mass_for_species(species, quark_params)
end

@inline function _mass_for_species(provider, caps::NamedTuple, species::Symbol, quark_params, thermo_params)::Float64
    if caps.has_mass_for_species
        return provider.mass_for_species(species, quark_params, thermo_params)
    end
    return mass_for_species(species, quark_params)
end

@inline function _mu_for_species(provider, species::Symbol, quark_params, thermo_params)::Float64
    if hasproperty(provider, :mu_for_species)
        return provider.mu_for_species(species, quark_params, thermo_params)
    end
    return mu_for_species(species, quark_params)
end

@inline function _mu_for_species(provider, caps::NamedTuple, species::Symbol, quark_params, thermo_params)::Float64
    if caps.has_mu_for_species
        return provider.mu_for_species(species, quark_params, thermo_params)
    end
    return mu_for_species(species, quark_params)
end

@inline tau_for_species(species::Symbol, tau::NamedTuple)::Float64 = getproperty(tau, species)

@inline function _species_transport_state(
    provider,
    caps::NamedTuple,
    sp::Symbol,
    p::Float64,
    c::Float64,
    ξ::Float64,
    quark_params::NamedTuple,
    thermo_params::NamedTuple,
    tau::NamedTuple,
)::NTuple{5,Float64}
    T = thermo_params.T
    Φ = thermo_params.Φ
    Φbar = thermo_params.Φbar

    m = _mass_for_species(provider, caps, sp, quark_params, thermo_params)
    μ = _mu_for_species(provider, caps, sp, quark_params, thermo_params)
    E_kin = _energy_for_kinematics(provider, p, m)
    E_dist = (ξ == 0.0 || !caps.has_energy_from_p_aniso) ? E_kin : _energy_for_distribution(provider, caps, p, m, ξ, c)
    f = distribution_for_species_from_E(provider, caps, sp, E_dist, p, m, μ, T, Φ, Φbar, ξ, c)
    ff = fermi_factor(f)
    τ = tau_for_species(sp, tau)
    return (E_kin, E_dist, f, ff, τ)
end

@inline _p_nodes_weights(p_nodes::Int, p_max::Float64, p_grid, p_w) = p_nodes_weights(p_nodes, p_max, p_grid, p_w)
@inline _cos_nodes_weights(cos_nodes::Int, cos_grid, cos_w) = cos_nodes_weights(cos_nodes, cos_grid, cos_w)

@inline function _effective_transport_config(
    config::Union{Nothing,TransportIntegrationConfig},
    kwargs::Base.Pairs,
)::TransportIntegrationConfig
    base_config = something(config, DEFAULT_TRANSPORT_CONFIG)
    return _merge_transport_integration_config(base_config, kwargs)
end

@inline function _integrate_species_sum(
    term_for_species,
    quark_params::NamedTuple,
    thermo_params::NamedTuple,
    tau::NamedTuple,
    provider,
    config::TransportIntegrationConfig,
)::Float64
    ξ = get(thermo_params, :ξ, 0.0)
    caps = _provider_caps(provider)

    nodes_p, weights_p = _p_quadrature(config)
    pref_measure_iso = 1.0 / (2.0 * π^2)
    pref_measure_aniso = 1.0 / (4.0 * π^2)

    if ξ == 0.0
        acc = integrate_p(nodes_p, weights_p) do p
            inner = 0.0
            for sp in _SPECIES_ALL
                E_kin, E_dist, f, ff, τ = _species_transport_state(provider, caps, sp, p, 0.0, 0.0, quark_params, thermo_params, tau)
                inner += term_for_species(p, sp, E_kin, E_dist, f, ff, τ)
            end
            return inner
        end
        return pref_measure_iso * acc
    end

    nodes_cos, weights_cos = _cos_quadrature(config)
    acc = integrate_p_cos(nodes_p, weights_p, nodes_cos, weights_cos) do p, c
        inner = 0.0
        for sp in _SPECIES_ALL
            E_kin, E_dist, f, ff, τ = _species_transport_state(provider, caps, sp, p, c, ξ, quark_params, thermo_params, tau)
            inner += term_for_species(p, sp, E_kin, E_dist, f, ff, τ)
        end
        return inner
    end
    return pref_measure_aniso * acc
end

@inline function _integrate_species_sum(
    quark_params::NamedTuple,
    thermo_params::NamedTuple,
    tau::NamedTuple,
    provider,
    config::TransportIntegrationConfig,
    term_for_species,
)::Float64
    return _integrate_species_sum(term_for_species, quark_params, thermo_params, tau, provider, config)
end

@inline function _p_quadrature(effective_config::TransportIntegrationConfig)
    return _p_nodes_weights(
        effective_config.p_nodes,
        effective_config.p_max,
        effective_config.p_grid,
        effective_config.p_w,
    )
end

@inline function _cos_quadrature(effective_config::TransportIntegrationConfig)
    return _cos_nodes_weights(
        effective_config.cos_nodes,
        effective_config.cos_grid,
        effective_config.cos_w,
    )
end
