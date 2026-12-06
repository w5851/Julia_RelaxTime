module TransportCoefficients

"""
在弛豫时间近似（RTA）下计算夸克物质输运系数：
- 剪切粘滞系数 η
- 体粘滞系数 ζ
- 电导率 σ

单位约定（自然单位 ħ=c=k_B=1）：
- 温度/化学势/质量/动量均使用 fm⁻¹
- τ 使用 fm

实现约定：
- τ 与动量 p 无关（直接使用 `RelaxationTime.relaxation_times` 的输出）
- ξ=0：各向同性，仅对动量 p 积分
  - 相空间测度：4π/(2π)³ ∫ p² dp = 1/(2π²) ∫ p² dp
- ξ≠0：分布函数采用 RS 形式，需要完整的角度积分
  - 相空间测度：2π/(2π)³ ∫ p² dp ∫ d(cosθ) = 1/(4π²) ∫ p² dp ∫ d(cosθ)

能量约定：
- E_kin = sqrt(p² + m²) 用于输运积分核、体粘滞色散响应和扩散投影
- E_dist = sqrt(p² + m² + ξ(p cosθ)²) 只作为 RS 分布的变形自变量
- `prefer_energy_aniso` 只选择等价的分布调用路径，不是积分核能量策略

物理定义：有限 ξ 输出为占据加权的标量 RTA 量。η/σ/ζ 用 f(1-f)，
κ 使用继承的 f 权重及标量焓投影；它们没有实现围绕 RS 态的完整张量响应。
PNJL 颜色平均占据数一般也不满足 -T*∂f/∂E = f(1-f)。
适用范围及 O(ξ) 对照见 docs/reference/formula/relaxtime/transport/RS_Response_Convention.md。

积分核（含相空间测度 p²）：
- η: p⁶/E² (来自 p² × p⁴/E²)
- σ: p⁴q²/E² (来自 p² × p²q²/E²)
"""

# Dependencies loaded by RelaxTime.jl entry point

using Base.MathConstants: π

using Main.Constants_PNJL: N_color, α
using ..GaussLegendre: gauleg, DEFAULT_MOMENTUM_NODES, DEFAULT_MOMENTUM_WEIGHTS, DEFAULT_COSΘ_NODES, DEFAULT_COSΘ_WEIGHTS
using ..PhaseSpaceSampling: p_nodes_weights, cos_nodes_weights, integrate_p, integrate_p_cos
using Main.PNJLQuarkDistributions: quark_distribution, antiquark_distribution
using Main.PNJLQuarkDistributions_Aniso: quark_distribution_aniso, antiquark_distribution_aniso

using Main.ParameterTypes: QuarkParams, ThermoParams
using Main.ParameterAdapters: normalize_quark_input, normalize_thermo_input
using Main.ValidationUtils: require_positive_finite, require_positive_integer, validate_grid_weight_pair
using ..TransportCoefficientsValidation: _validate_tau_namedtuple,
    _validate_quark_thermo_inputs,
    _validate_bulk_coeffs_isentropic,
    _validate_transport_inputs,
    _validate_diffusion_inputs,
    _validate_conserved_charge_symbol,
    _validate_diffusion_background

export shear_viscosity, bulk_viscosity, bulk_viscosity_isentropic, electric_conductivity, transport_coefficients
export diffusion_coefficient, diffusion_matrix
export kappa_BB, kappa_BQ, kappa_BS, kappa_QQ, kappa_QS, kappa_SS, lambda_from_kappa_BB
export conserved_charge_value, conserved_charge_densities, enthalpy_density, rho_mass_from_densities
export lorenz_number, lorentz_legacy, viscous_conductive_coupling_ratio, prandtl_number, bulk_to_shear_viscosity_ratio

export TransportIntegrationConfig, QuarkParams, ThermoParams
export default_transport_provider

include("transport_coefficients/Integration.jl")
include("transport_coefficients/ViscosityAndConductivity.jl")
include("transport_coefficients/ChargeDiffusion.jl")

function rho_mass_from_densities(masses::NamedTuple, densities::NamedTuple)::Float64
    for flavor in _FLAVORS
        hasproperty(masses, flavor) || error("masses is missing :$flavor")
        mass = Float64(getproperty(masses, flavor))
        isfinite(mass) || error("masses.:$flavor must be finite")
        mass >= 0.0 || error("masses.:$flavor must be >= 0")
    end
    for sp in _SPECIES_ALL
        hasproperty(densities, sp) || error("densities is missing :$sp")
        val = Float64(getproperty(densities, sp))
        isfinite(val) || error("densities.:$sp must be finite")
    end

    return (Float64(densities.u) + Float64(densities.ubar)) * Float64(masses.u) +
           (Float64(densities.d) + Float64(densities.dbar)) * Float64(masses.d) +
           (Float64(densities.s) + Float64(densities.sbar)) * Float64(masses.s)
end

@inline function _safe_ratio(numerator::Real, denominator::Real)::Float64
    num = Float64(numerator)
    den = Float64(denominator)
    isfinite(num) || return NaN
    isfinite(den) || return NaN
    abs(den) <= sqrt(eps(Float64)) && return NaN
    return num / den
end

@inline function _sigma_over_temperature(sigma::Real, T::Real)::Float64
    temp = Float64(T)
    isfinite(temp) && temp > 0.0 || error("T must be finite and > 0")
    return _safe_ratio(sigma, temp)
end

@inline function lorenz_number(lambda_value::Real, sigma::Real, T::Real)::Float64
    temp = Float64(T)
    isfinite(temp) && temp > 0.0 || error("T must be finite and > 0")
    return _safe_ratio(lambda_value, Float64(sigma) * temp)
end

@inline function lorentz_legacy(lambda_value::Real, sigma::Real, T::Real)::Float64
    return _safe_ratio(lambda_value, _sigma_over_temperature(sigma, T))
end

@inline function viscous_conductive_coupling_ratio(eta::Real, entropy_density::Real, sigma::Real, T::Real)::Float64
    eta_over_s = _safe_ratio(eta, entropy_density)
    return _safe_ratio(eta_over_s, _sigma_over_temperature(sigma, T))
end

@inline function prandtl_number(eta::Real, c_p::Real, lambda_value::Real, rho_mass::Real)::Float64
    return _safe_ratio(Float64(eta) * Float64(c_p), Float64(lambda_value) * Float64(rho_mass))
end

@inline function bulk_to_shear_viscosity_ratio(zeta::Real, eta::Real)::Float64
    return _safe_ratio(zeta, eta)
end

"""
    transport_coefficients(quark_params, thermo_params; tau, bulk_coeffs, charges, ...)

一次性计算 (η, ζ, σ, κ 对角元/非对角元, λ) 及其派生诊断比值。

- `lorenz_number = lambda / (sigma * T)` 是标准 Lorenz 数。
- `lorentz_legacy = lambda / (sigma / T)` 保留 legacy Fortran 诊断口径。
- `viscous_conductive_coupling_ratio` 当前沿用 legacy 归一化 `(eta / s) / (sigma / T)`。
- `prandtl_number` 需要额外提供 `c_p` 与 `rho_mass`。
- `bulk_to_shear_viscosity_ratio = zeta / eta`。
"""
function transport_coefficients(
    quark_params::Union{NamedTuple,QuarkParams},
    thermo_params::Union{NamedTuple,ThermoParams};
    tau::NamedTuple,
    bulk_coeffs::Union{Nothing,NamedTuple}=nothing,
    densities::Union{Nothing,NamedTuple}=nothing,
    pressure::Union{Nothing,Real}=nothing,
    energy::Union{Nothing,Real}=nothing,
    entropy::Union{Nothing,Real}=nothing,
    c_p::Union{Nothing,Real}=nothing,
    rho_mass::Union{Nothing,Real}=nothing,
    config::Union{Nothing,TransportIntegrationConfig}=nothing,
    charges::NamedTuple=default_charges(),
    degeneracy::Float64=degeneracy_default(),
    provider=DEFAULT_TRANSPORT_PROVIDER,
    kwargs...
)::NamedTuple
    quark = quark_params isa QuarkParams ? quark_params : QuarkParams(quark_params)
    thermo = thermo_params isa ThermoParams ? thermo_params : ThermoParams(thermo_params)
    effective_config = _effective_transport_config(config, kwargs)
    with_diffusion = _validate_diffusion_inputs(densities, pressure, energy)

    eta = shear_viscosity(quark, thermo; tau, degeneracy, config=effective_config, provider)
    sigma = electric_conductivity(quark, thermo; tau, charges, degeneracy, config=effective_config, provider)
    zeta = bulk_coeffs === nothing ? NaN : bulk_viscosity_isentropic(quark, thermo;
        tau, bulk_coeffs_isentropic=bulk_coeffs, config=effective_config, provider)
    κmat = with_diffusion ? diffusion_matrix(quark, thermo;
        tau, densities, pressure, energy, degeneracy, config=effective_config, provider) : nothing

    κBB = κmat === nothing ? NaN : κmat.BB
    κBQ = κmat === nothing ? NaN : κmat.BQ
    κBS = κmat === nothing ? NaN : κmat.BS
    κQQ = κmat === nothing ? NaN : κmat.QQ
    κQS = κmat === nothing ? NaN : κmat.QS
    κSS = κmat === nothing ? NaN : κmat.SS

    λ = with_diffusion ? lambda_from_kappa_BB(κBB, pressure, energy, conserved_charge_densities(densities).B, thermo.T) : NaN
    L = lorenz_number(λ, sigma, thermo.T)
    L_legacy = lorentz_legacy(λ, sigma, thermo.T)
    ratio_eta_sigma = entropy === nothing ? NaN : viscous_conductive_coupling_ratio(eta, entropy, sigma, thermo.T)
    Pr = (c_p === nothing || rho_mass === nothing) ? NaN : prandtl_number(eta, c_p, λ, rho_mass)
    zeta_over_eta = bulk_to_shear_viscosity_ratio(zeta, eta)

    return (
        eta=eta,
        zeta=zeta,
        sigma=sigma,
        kappa_BB=κBB,
        kappa_BQ=κBQ,
        kappa_BS=κBS,
        kappa_QQ=κQQ,
        kappa_QS=κQS,
        kappa_SS=κSS,
        diffusion_matrix=κmat,
        lambda=λ,
        lorenz_number=L,
        lorentz_legacy=L_legacy,
        viscous_conductive_coupling_ratio=ratio_eta_sigma,
        prandtl_number=Pr,
        bulk_to_shear_viscosity_ratio=zeta_over_eta,
    )
end

shear_viscosity(quark_params, thermo_params, config::TransportIntegrationConfig; kwargs...) =
    shear_viscosity(quark_params, thermo_params; config, kwargs...)

electric_conductivity(quark_params, thermo_params, config::TransportIntegrationConfig; kwargs...) =
    electric_conductivity(quark_params, thermo_params; config, kwargs...)

bulk_viscosity_isentropic(quark_params, thermo_params, config::TransportIntegrationConfig; kwargs...) =
    bulk_viscosity_isentropic(quark_params, thermo_params; config, kwargs...)

diffusion_coefficient(quark_params, thermo_params, config::TransportIntegrationConfig; kwargs...) =
    diffusion_coefficient(quark_params, thermo_params; config, kwargs...)

diffusion_matrix(quark_params, thermo_params, config::TransportIntegrationConfig; kwargs...) =
    diffusion_matrix(quark_params, thermo_params; config, kwargs...)

transport_coefficients(quark_params, thermo_params, config::TransportIntegrationConfig; kwargs...) =
    transport_coefficients(quark_params, thermo_params; config, kwargs...)

end # module
