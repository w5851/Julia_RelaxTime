@inline function conserved_charge_value(species::Symbol, charge::Symbol)::Float64
    if charge === :B
        return _is_quark_species(species) ? (1.0 / 3.0) : (-1.0 / 3.0)
    elseif charge === :Q
        if species === :u
            return 2.0 / 3.0
        elseif species === :d || species === :s
            return -1.0 / 3.0
        elseif species === :ubar
            return -2.0 / 3.0
        elseif species === :dbar || species === :sbar
            return 1.0 / 3.0
        end
    elseif charge === :S
        if species === :s
            return -1.0
        elseif species === :sbar
            return 1.0
        elseif species === :u || species === :d || species === :ubar || species === :dbar
            return 0.0
        end
    end
    error("Unknown conserved charge or species: charge=$charge species=$species")
end

function conserved_charge_densities(densities::NamedTuple)::NamedTuple
    for sp in _SPECIES_ALL
        hasproperty(densities, sp) || error("densities is missing :$sp")
        val = getproperty(densities, sp)
        isfinite(val) || error("densities.:$sp must be finite")
    end

    Δu = Float64(densities.u - densities.ubar)
    Δd = Float64(densities.d - densities.dbar)
    Δs = Float64(densities.s - densities.sbar)

    return (
        B=(Δu + Δd + Δs) / 3.0,
        Q=(2.0 * Δu - Δd - Δs) / 3.0,
        S=-Δs,
    )
end

@inline function enthalpy_density(pressure::Real, energy::Real)::Float64
    p = Float64(pressure)
    e = Float64(energy)
    isfinite(p) || error("pressure must be finite")
    isfinite(e) || error("energy must be finite")
    return p + e
end

@inline function _kappa_projection(species::Symbol, charge::Symbol, charge_densities::NamedTuple, enthalpy::Float64, E::Float64)::Float64
    q = conserved_charge_value(species, charge)
    n = getproperty(charge_densities, charge)
    return q - (n / enthalpy) * E
end

@inline function _kappa_integrand_weight(
    species::Symbol,
    charge_left::Symbol,
    charge_right::Symbol,
    charge_densities::NamedTuple,
    enthalpy::Float64,
    E::Float64,
)::Float64
    left = _kappa_projection(species, charge_left, charge_densities, enthalpy, E)
    right = _kappa_projection(species, charge_right, charge_densities, enthalpy, E)
    return left * right
end

function diffusion_coefficient(
    quark_params::Union{NamedTuple,QuarkParams},
    thermo_params::Union{NamedTuple,ThermoParams};
    tau::NamedTuple,
    charge_left::Symbol,
    charge_right::Symbol,
    densities::NamedTuple,
    pressure::Real,
    energy::Real,
    degeneracy::Float64=degeneracy_default(),
    provider=DEFAULT_TRANSPORT_PROVIDER,
    config::Union{Nothing,TransportIntegrationConfig}=nothing,
    kwargs...
)::Float64
    quark_params = normalize_quark_input(quark_params)
    thermo_params = normalize_thermo_input(thermo_params)
    charge_left = _validate_conserved_charge_symbol(charge_left)
    charge_right = _validate_conserved_charge_symbol(charge_right)

    effective_config = _effective_transport_config(config, kwargs)
    _validate_transport_inputs(quark_params, thermo_params, tau, effective_config; provider=provider)
    charge_densities, h = _validate_diffusion_background(densities, pressure, energy)

    return _diffusion_coefficient(quark_params, thermo_params, tau, charge_left, charge_right,
        charge_densities, h, degeneracy, provider, effective_config)
end

function _diffusion_coefficient(quark_params, thermo_params, tau, charge_left, charge_right,
    charge_densities, h, degeneracy, provider, effective_config)::Float64
    T = thermo_params.T
    integral = _integrate_species_sum(quark_params, thermo_params, tau, provider, effective_config) do p, sp, E_kin, E_dist, f, ff, τ
        p2 = p * p
        p4 = p2 * p2
        weight = _kappa_integrand_weight(sp, charge_left, charge_right, charge_densities, h, E_kin)
        return p4 / (E_kin * E_kin) * (degeneracy * τ * f * weight)
    end

    return integral / (3.0 * T * T)
end

@inline function kappa_BB(quark_params::Union{NamedTuple,QuarkParams}, thermo_params::Union{NamedTuple,ThermoParams}; kwargs...)::Float64
    return diffusion_coefficient(quark_params, thermo_params; charge_left=:B, charge_right=:B, kwargs...)
end

@inline function kappa_BQ(quark_params::Union{NamedTuple,QuarkParams}, thermo_params::Union{NamedTuple,ThermoParams}; kwargs...)::Float64
    return diffusion_coefficient(quark_params, thermo_params; charge_left=:B, charge_right=:Q, kwargs...)
end

@inline function kappa_BS(quark_params::Union{NamedTuple,QuarkParams}, thermo_params::Union{NamedTuple,ThermoParams}; kwargs...)::Float64
    return diffusion_coefficient(quark_params, thermo_params; charge_left=:B, charge_right=:S, kwargs...)
end

@inline function kappa_QQ(quark_params::Union{NamedTuple,QuarkParams}, thermo_params::Union{NamedTuple,ThermoParams}; kwargs...)::Float64
    return diffusion_coefficient(quark_params, thermo_params; charge_left=:Q, charge_right=:Q, kwargs...)
end

@inline function kappa_QS(quark_params::Union{NamedTuple,QuarkParams}, thermo_params::Union{NamedTuple,ThermoParams}; kwargs...)::Float64
    return diffusion_coefficient(quark_params, thermo_params; charge_left=:Q, charge_right=:S, kwargs...)
end

@inline function kappa_SS(quark_params::Union{NamedTuple,QuarkParams}, thermo_params::Union{NamedTuple,ThermoParams}; kwargs...)::Float64
    return diffusion_coefficient(quark_params, thermo_params; charge_left=:S, charge_right=:S, kwargs...)
end

function diffusion_matrix(
    quark_params::Union{NamedTuple,QuarkParams},
    thermo_params::Union{NamedTuple,ThermoParams};
    tau::NamedTuple,
    densities::NamedTuple,
    pressure::Real,
    energy::Real,
    degeneracy::Float64=degeneracy_default(),
    provider=DEFAULT_TRANSPORT_PROVIDER,
    config::Union{Nothing,TransportIntegrationConfig}=nothing,
    kwargs...
)::NamedTuple
    quark_params = normalize_quark_input(quark_params)
    thermo_params = normalize_thermo_input(thermo_params)
    effective_config = _effective_transport_config(config, kwargs)
    _validate_transport_inputs(quark_params, thermo_params, tau, effective_config; provider)
    charge_densities, h = _validate_diffusion_background(densities, pressure, energy)
    pair(left, right) = _diffusion_coefficient(quark_params, thermo_params, tau, left, right,
        charge_densities, h, degeneracy, provider, effective_config)
    κBB, κBQ, κBS = pair(:B, :B), pair(:B, :Q), pair(:B, :S)
    κQQ, κQS, κSS = pair(:Q, :Q), pair(:Q, :S), pair(:S, :S)

    return (
        charges=_CONSERVED_CHARGES,
        matrix=[κBB κBQ κBS; κBQ κQQ κQS; κBS κQS κSS],
        BB=κBB,
        BQ=κBQ,
        BS=κBS,
        QB=κBQ,
        QQ=κQQ,
        QS=κQS,
        SB=κBS,
        SQ=κQS,
        SS=κSS,
    )
end

function lambda_from_kappa_BB(kappa_BB::Real, pressure::Real, energy::Real, n_B::Real, T::Real)::Float64
    κ = Float64(kappa_BB)
    h = enthalpy_density(pressure, energy)
    nB = Float64(n_B)
    temp = Float64(T)
    isfinite(κ) || return NaN
    isfinite(nB) || error("n_B must be finite")
    isfinite(temp) && temp > 0.0 || error("T must be finite and > 0")
    if abs(nB) <= sqrt(eps(Float64))
        return NaN
    end
    return κ * (h / (nB * temp))^2
end

function lambda_from_kappa_BB(quark_params::Union{NamedTuple,QuarkParams}, thermo_params::Union{NamedTuple,ThermoParams}; kwargs...)::Float64
    haskey(kwargs, :densities) || error("lambda_from_kappa_BB requires densities")
    haskey(kwargs, :pressure) || error("lambda_from_kappa_BB requires pressure")
    haskey(kwargs, :energy) || error("lambda_from_kappa_BB requires energy")
    densities = kwargs[:densities]
    pressure = kwargs[:pressure]
    energy = kwargs[:energy]
    κBB = kappa_BB(quark_params, thermo_params; kwargs...)
    nB = conserved_charge_densities(densities).B
    return lambda_from_kappa_BB(κBB, pressure, energy, nB, thermo_params.T)
end
