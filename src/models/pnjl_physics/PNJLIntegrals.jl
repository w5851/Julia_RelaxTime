"""PNJLIntegrals

PNJL 模型在 models 路径下使用的最小热项积分与节点缓存实现。

目标：让 `models/pnjl_physics/PNJLModel.jl` 的热项计算不再依赖 legacy 的
`src/pnjl/core/Integrals.jl`（以及其上层 Thermodynamics include）。

说明：此处实现保持与 legacy 积分节点与 log-sum 形式一致，但刻意只提供
models 侧当前所需的最小 API：`cached_nodes` 与 `calculate_log_sum`。
"""
module PNJLIntegrals

using Base.MathConstants: π
using ForwardDiff
using StaticArrays

if !isdefined(Main, :NumericalErrors)
    Base.include(Main, joinpath(@__DIR__, "..", "..", "utils", "NumericalErrors.jl"))
end
using Main.NumericalErrors: ConvergenceError

# Gauss-Legendre nodes/weights
const _GAUSSLEGENDRE_PATH = normpath(joinpath(@__DIR__, "..", "..", "integration", "GaussLegendre.jl"))
if !isdefined(Main, :GaussLegendre)
    Base.include(Main, _GAUSSLEGENDRE_PATH)
end

using Main.GaussLegendre:
    gauleg,
    standard_nodes_weights,
    DEFAULT_COSΘ_HALF_NODES,
    DEFAULT_COSΘ_HALF_WEIGHTS,
    DEFAULT_MOMENTUM_NODES,
    DEFAULT_MOMENTUM_WEIGHTS

export cached_nodes, calculate_log_sum
export calculate_log_sum_rs_reduced_adaptive
export calculate_log_sum_rs_reduced_adaptive_with_error
export integrate_rs_reduced_radial
export rs_anisotropy_measure_factor
export validate_rs_anisotropy
export validate_thermal_quadrature_policy
export validate_thermal_quadrature_controls
export SUPPORTED_THERMAL_QUADRATURE_POLICIES
export DEFAULT_THETA_COUNT, DEFAULT_MOMENTUM_COUNT, DEFAULT_THERMAL_P_MAX_INV_FM

const DEFAULT_THETA_COUNT = length(DEFAULT_COSΘ_HALF_NODES)
const DEFAULT_MOMENTUM_COUNT = length(DEFAULT_MOMENTUM_NODES)
const DEFAULT_THERMAL_P_MAX_INV_FM = 10.0
const SUPPORTED_THERMAL_QUADRATURE_POLICIES = (:tensor_gauss, :rs_finite_c2, :rs_reduced_adaptive)
const THETA_DEFAULT_NODES = DEFAULT_COSΘ_HALF_NODES
const THETA_DEFAULT_WEIGHTS = DEFAULT_COSΘ_HALF_WEIGHTS .* 2.0
const THERMAL_DEFAULT_NODES = DEFAULT_MOMENTUM_NODES
const THERMAL_DEFAULT_WEIGHTS = DEFAULT_MOMENTUM_WEIGHTS
const _ADAPTIVE_LOW_NODES, _ADAPTIVE_LOW_WEIGHTS = standard_nodes_weights(16)
const _ADAPTIVE_HIGH_NODES, _ADAPTIVE_HIGH_WEIGHTS = standard_nodes_weights(32)
const _ADAPTIVE_PANEL_EVALS = length(_ADAPTIVE_LOW_NODES) + length(_ADAPTIVE_HIGH_NODES)
const _ADAPTIVE_SPLIT_EVALS = 2 * _ADAPTIVE_PANEL_EVALS
const _ADAPTIVE_ERROR_SAFETY = 2.0

"""积分节点缓存：(p_num, t_num, p_max_inv_fm) -> (p_mesh, cosθ_mesh, coefficients)"""
const NODE_CACHE = Dict{Tuple{Int, Int, Float64}, NTuple{3, Matrix{Float64}}}()
const NODE_CACHE_LOCK = ReentrantLock()

@inline function validate_thermal_quadrature_policy(policy::Symbol)
    policy in SUPPORTED_THERMAL_QUADRATURE_POLICIES || throw(ArgumentError(
        "unsupported thermo_quadrature_policy=$(policy); expected one of $(SUPPORTED_THERMAL_QUADRATURE_POLICIES)",
    ))
    return policy
end

@inline function validate_thermal_quadrature_controls(
    rtol::Float64,
    atol::Float64,
    maxevals::Int,
)
    isfinite(rtol) && rtol > 0 || throw(ArgumentError("thermo quadrature rtol must be finite and positive, got $(rtol)"))
    isfinite(atol) && atol >= 0 || throw(ArgumentError("thermo quadrature atol must be finite and nonnegative, got $(atol)"))
    maxevals > 0 || throw(ArgumentError("thermo quadrature maxevals must be positive, got $(maxevals)"))
    return nothing
end

@inline _primal_float(x) = Float64(x)
@inline _primal_float(x::ForwardDiff.Dual) = _primal_float(ForwardDiff.value(x))

@inline _error_norm(x::Number) = abs(_primal_float(x))
@inline _error_norm(x) = maximum(_error_norm, x)
@inline _error_norm(x::ForwardDiff.Dual) = max(
    _error_norm(ForwardDiff.value(x)), maximum(_error_norm, ForwardDiff.partials(x)))
@inline _all_components_finite(x::Number) = isfinite(_error_norm(x))
@inline _all_components_finite(x) = all(_all_components_finite, x)

@inline function validate_rs_anisotropy(xi)
    xi_value = _primal_float(xi)
    isfinite(xi_value) || throw(ArgumentError("xi must be finite, got $(xi_value)"))
    xi_value > -1.0 || throw(ArgumentError("RS thermodynamic angular reduction requires xi > -1, got $(xi_value)"))
    return xi
end

@inline function rs_anisotropy_measure_factor(xi)
    validate_rs_anisotropy(xi)
    return inv(sqrt(one(xi) + xi))
end

# Push forward the finite spherical cut with q=p*sqrt(1+xi*c^2).
# The primitive of (1+xi*c^2)^(-3/2) is c/sqrt(1+xi*c^2).
# Below Q=P*min(1,g), g=sqrt(1+xi), the angular factor is 1/g.
# Above Q the remaining finite shoulder has a positive measure for either sign.
# This is not the infinite-domain rs_reduced_adaptive prescription.
const _FINITE_RS_RULES=Dict{Tuple{Int,Int,Float64,Float64},NTuple{3,Matrix{Float64}}}()
const _FINITE_RS_LOCK=ReentrantLock()
function _build_finite_rs_nodes(n::Int,t::Int,P::Float64,xi::Float64)
    g=sqrt(1+xi)
    Q=P*min(1.,g)
    fac=2/(2π)^2
    q=Float64[]; wt=Float64[]
    shoulder=max(t,cld(n,3))
    # Low-q interval covers the Fermi layer for |mu| <= 500 MeV.
    # High q uses a separate positive rule, not an infinite-tail replacement.
    edge=3.5
    function panel(f,lo,hi,order)
        hi>lo || return
        x,w=gauleg(lo,hi,order)
        for j in eachindex(x)
            y,jac=f(x[j])
            push!(q,y);push!(wt,fac*w[j]*jac)
        end
    end
    panel(z->(z,z*z/g),0.,min(edge,Q),n)
    if Q>edge
        # Polynomial pullback preserves moments instead of compressing high q
        # through the pole of a rational mapping. Degree 4*l+5 for q^(2*l).
        panel(0.,1.,max(t,cld(n,2))) do x
            y=edge+(Q-edge)*x^2
            (y,2x*y*y*(Q-edge)/g)
        end
    end
    if xi>0
        panel(0.,1.,shoulder) do v
            r=sqrt(1+xi*v*v)
            (P*r,P^3*xi*v*(1-v*v)/(g*(r+v*g)))
        end
    elseif xi<0
        # q=Q+D(1-v²), D=P-Q. Use P|xi|/(1+g) to avoid cancellation.
        D=P*abs(xi)/(1+g)
        border=Q>=edge ? 1. : sqrt(max(0.,(P-edge)/D))
        function edgefun(v)
            y=Q+D*(1-v*v)
            return (y,2D*sqrt(P/(1+g))*v*v*y*sqrt(P+y))
        end
        panel(edgefun,0.,border,max(shoulder,cld(n,2)))
        panel(edgefun,border,1.,n)
    end
    return reshape(q,:,1),zeros(length(q),1),reshape(wt,:,1)
end
# A dual/Taylor xi, even at primal zero, needs the original angle nodes.
# For fixed zero xi the caller decides whether the old one-node shortcut applies.
@inline use_finite_rs(policy, p_num, t_num, xi) =
    policy === :rs_finite_c2 && xi isa Float64 && !iszero(xi) &&
    -1.0 < xi <= 2.0 && p_num >= 32 && t_num > 0

function finite_thermal_nodes(policy, p_num::Int, t_num::Int, xi, P::Float64)
    if use_finite_rs(policy, p_num, t_num, xi)
        key=(p_num,t_num,P,xi)
        return lock(_FINITE_RS_LOCK) do
            get!(_FINITE_RS_RULES,key) do
                length(_FINITE_RS_RULES)>=32 && delete!(_FINITE_RS_RULES,first(keys(_FINITE_RS_RULES)))
                _build_finite_rs_nodes(key...)
            end
        end
    end
    return cached_nodes(p_num,t_num;p_max_inv_fm=P)
end

@inline function theta_nodes(t_num::Int)
    if t_num == DEFAULT_THETA_COUNT
        return THETA_DEFAULT_NODES, THETA_DEFAULT_WEIGHTS
    end
    nodes, weights = gauleg(0.0, 1.0, t_num)
    return nodes, weights .* 2.0
end

@inline function thermal_nodes(p_num::Int, p_max_inv_fm::Float64=DEFAULT_THERMAL_P_MAX_INV_FM)
    if p_num == DEFAULT_MOMENTUM_COUNT && isapprox(p_max_inv_fm, DEFAULT_THERMAL_P_MAX_INV_FM; atol=1e-12, rtol=0.0)
        return THERMAL_DEFAULT_NODES, THERMAL_DEFAULT_WEIGHTS
    end
    return gauleg(0.0, p_max_inv_fm, p_num)
end

function build_nodes(p_num::Int, t_num::Int, p_max_inv_fm::Float64=DEFAULT_THERMAL_P_MAX_INV_FM)
    momentum_nodes, momentum_weights = thermal_nodes(p_num, p_max_inv_fm)
    cosθ_nodes, cosθ_weights = theta_nodes(t_num)

    thermal_p_mesh = repeat(momentum_nodes, 1, t_num)
    cosθ_mesh = repeat(cosθ_nodes', p_num, 1)
    weight_mesh = momentum_weights * cosθ_weights'
    thermal_coefficients = weight_mesh .* thermal_p_mesh .^ 2 ./ (2 * π) ^ 2

    return (thermal_p_mesh, cosθ_mesh, thermal_coefficients)
end

function cached_nodes(p_num::Int, t_num::Int; p_max_inv_fm::Float64=DEFAULT_THERMAL_P_MAX_INV_FM)
    key = (p_num, t_num, p_max_inv_fm)
    return lock(NODE_CACHE_LOCK) do
        get!(NODE_CACHE, key) do
            build_nodes(p_num, t_num, p_max_inv_fm)
        end
    end
end

const POLYAKOV_EPS = 1e-16

@inline function _safe_log(x; min_val=POLYAKOV_EPS)
    x <= 0 && return log(min_val)
    return x < min_val ? log(min_val) : log(x)
end

@inline function _calculate_rs_distribution_energy(mass_i, p, xi, cosθ)
    return sqrt(p ^ 2 + mass_i ^ 2 + xi * (p * cosθ) ^ 2)
end

@inline function calculate_log_term(E_i, mu_i, T_fm, Φ, Φ̄)
    TT = promote_type(typeof(E_i), typeof(mu_i), typeof(T_fm), typeof(Φ), typeof(Φ̄))
    E = convert(TT, E_i)
    μ = convert(TT, mu_i)
    T = convert(TT, T_fm)
    ΦT = convert(TT, Φ)
    Φ̄T = convert(TT, Φ̄)

    invT = one(TT) / T
    epsT = convert(TT, POLYAKOV_EPS)
    three = convert(TT, 3)
    two = convert(TT, 2)

    a = -(E - μ) * invT
    b = -(E + μ) * invT

    if a > 0
        m_a = three * a
        exp_a_m = exp(-two * a)
        exp_2a_m = exp(-a)
        exp_neg_m = exp(-m_a)
        term_a = exp_neg_m + three * ΦT * exp_a_m + three * Φ̄T * exp_2a_m + one(TT)
        log_f_plus = m_a + log(max(term_a, epsT))
    else
        exp_a = exp(a)
        exp_2a = exp_a * exp_a
        exp_3a = exp_a * exp_2a
        f_plus = one(TT) + three * ΦT * exp_a + three * Φ̄T * exp_2a + exp_3a
        log_f_plus = log(max(f_plus, epsT))
    end

    if b > 0
        m_b = three * b
        exp_b_m = exp(-two * b)
        exp_2b_m = exp(-b)
        exp_neg_m = exp(-m_b)
        term_b = exp_neg_m + three * Φ̄T * exp_b_m + three * ΦT * exp_2b_m + one(TT)
        log_f_minus = m_b + log(max(term_b, epsT))
    else
        exp_b = exp(b)
        exp_2b = exp_b * exp_b
        exp_3b = exp_b * exp_2b
        f_minus = one(TT) + three * Φ̄T * exp_b + three * ΦT * exp_2b + exp_3b
        log_f_minus = log(max(f_minus, epsT))
    end

    return log_f_plus + log_f_minus
end

@inline function _fermi_momentum_primal(mass, mu)
    mass_value = abs(_primal_float(mass))
    mu_value = abs(_primal_float(mu))
    return mu_value > mass_value ? sqrt(max(mu_value * mu_value - mass_value * mass_value, 0.0)) : 0.0
end

struct _AdaptivePanel{T}
    a::Float64
    b::Float64
    value::T
    error::Float64
end

@inline function _gauss_legendre_rule(f, a::Float64, b::Float64, nodes, weights)
    half = (b - a) / 2
    center = (a + b) / 2
    x = muladd(half, nodes[1], center)
    acc = weights[1] * f(x)
    @inbounds for i in 2:length(nodes)
        x = muladd(half, nodes[i], center)
        acc += weights[i] * f(x)
    end
    return half * acc
end

@inline function _estimate_adaptive_panel(f, a::Float64, b::Float64)
    low = _gauss_legendre_rule(f, a, b, _ADAPTIVE_LOW_NODES, _ADAPTIVE_LOW_WEIGHTS)
    high = _gauss_legendre_rule(f, a, b, _ADAPTIVE_HIGH_NODES, _ADAPTIVE_HIGH_WEIGHTS)
    _all_components_finite(high) || throw(DomainError(
        (a, b),
        "non-finite adaptive quadrature value on transformed interval",
    ))
    error = _ADAPTIVE_ERROR_SAFETY * _error_norm(high - low)
    isfinite(error) || throw(DomainError(
        (a, b),
        "non-finite adaptive quadrature error estimate",
    ))
    return _AdaptivePanel(a, b, high, error)
end

function _adaptive_gauss_legendre_panels(
    f;
    rtol::Float64,
    atol::Float64,
    maxevals::Int,
    breakpoints=(0.0, 1.0),
)
    initial_evaluations = (length(breakpoints) - 1) * _ADAPTIVE_PANEL_EVALS
    maxevals >= initial_evaluations || throw(ArgumentError(
        "adaptive quadrature maxevals must be at least $(initial_evaluations), got $(maxevals)",
    ))

    first_panel = _estimate_adaptive_panel(f, breakpoints[1], breakpoints[2])
    panels = [first_panel]
    total_value = first_panel.value
    total_error = first_panel.error
    evaluations = initial_evaluations
    for i in 2:(length(breakpoints) - 1)
        panel = _estimate_adaptive_panel(f, breakpoints[i], breakpoints[i + 1])
        push!(panels, panel)
        total_value += panel.value
        total_error += panel.error
    end

    while total_error > max(atol, rtol * _error_norm(total_value))
        evaluations + _ADAPTIVE_SPLIT_EVALS <= maxevals || throw(ConvergenceError(
            "adaptive Gauss-Legendre quadrature did not converge within maxevals=$(maxevals); " *
            "estimated_error=$(total_error), target=$(max(atol, rtol * _error_norm(total_value)))",
        ))

        worst_index = 1
        worst_error = panels[1].error
        @inbounds for i in 2:length(panels)
            if panels[i].error > worst_error
                worst_index = i
                worst_error = panels[i].error
            end
        end

        parent = panels[worst_index]
        midpoint = (parent.a + parent.b) / 2
        (parent.a < midpoint < parent.b) || throw(ConvergenceError(
            "adaptive Gauss-Legendre quadrature reached floating-point subdivision limit " *
            "on [$(parent.a), $(parent.b)]",
        ))

        left = _estimate_adaptive_panel(f, parent.a, midpoint)
        right = _estimate_adaptive_panel(f, midpoint, parent.b)
        panels[worst_index] = left
        push!(panels, right)

        total_value += left.value + right.value - parent.value
        total_error = max(0.0, total_error + left.error + right.error - parent.error)
        evaluations += _ADAPTIVE_SPLIT_EVALS
    end

    return (value=total_value, error=total_error)
end

@inline function _adaptive_finite_interval(
    f,
    a::Float64,
    b::Float64;
    rtol::Float64,
    atol::Float64,
    maxevals::Int,
)
    scale = b - a
    transformed = x -> scale * f(muladd(scale, x, a))
    return _adaptive_gauss_legendre_panels(
        transformed;
        rtol=rtol,
        atol=atol,
        maxevals=maxevals,
    )
end

@inline function _adaptive_infinite_tail(
    f,
    origin::Float64,
    scale::Float64;
    rtol::Float64,
    atol::Float64,
    maxevals::Int,
)
    transformed = x -> begin
        one_minus_x = 1.0 - x
        q = origin + scale * x / one_minus_x
        jacobian = scale / (one_minus_x * one_minus_x)
        return jacobian * f(q)
    end
    return _adaptive_gauss_legendre_panels(
        transformed;
        rtol=rtol,
        atol=atol,
        maxevals=maxevals,
    )
end

@inline function _radial_tail_scale(mass, mu, thermal_scale::Float64)
    mass_value = abs(_primal_float(mass))
    mu_value = abs(_primal_float(mu))
    return max(0.05, 0.25 * mass_value, 0.25 * mu_value, 4.0 * thermal_scale)
end

function _thermal_radial_breakpoints(mass, mu, temperature::Float64)
    m = abs(_primal_float(mass))
    a = abs(_primal_float(mu))
    bounds = [0.0]
    for width in (-48.0, -12.0, -3.0, 0.0, 3.0, 12.0, 48.0)
        energy = max(m, a + width * temperature)
        push!(bounds, sqrt(max((energy - m) * (energy + m), 0.0)))
    end
    upper = max(m, a) + 48.0 * temperature
    push!(bounds, sqrt((upper - m) * (upper + m)))
    return sort!(unique!(bounds))
end

"""Integrate a radial RS-reduced kernel on `[0, Inf)` with a Fermi-surface breakpoint.

The callback must already include the radial `q^2` measure. The implementation uses
an in-repository adaptive 16/32-point Gauss-Legendre pair, with a compactified
infinite tail. The returned local error estimate is the accumulated, safety-scaled
difference between the paired rules. At positive `thermal_scale`, energy windows
around `E=|mu|` resolve both sides of the thermal Fermi surface before refinement.
The error norm includes ForwardDiff components and derivative-stack extensions.
Nodes use primal parameters; AD differentiates the physical integrand.
"""
function integrate_rs_reduced_radial(
    f,
    mass,
    mu;
    rtol::Float64=1e-8,
    atol::Float64=1e-10,
    maxevals::Int=10^7,
    thermal_scale::Float64=0.0,
)
    validate_thermal_quadrature_controls(rtol, atol, maxevals)
    isfinite(thermal_scale) && thermal_scale >= 0 || throw(ArgumentError(
        "thermal_scale must be finite and nonnegative, got $(thermal_scale)",
    ))

    q_fermi = _fermi_momentum_primal(mass, mu)
    tail_scale = _radial_tail_scale(mass, mu, thermal_scale)
    if thermal_scale > 0.0
        bounds = _thermal_radial_breakpoints(mass, mu, thermal_scale)
        # A common error target over all finite panels also sees cancellation
        # between the two sides of the Fermi surface in high-order responses.
        finite_budget = maxevals - maxevals ÷ 4
        finite = _adaptive_gauss_legendre_panels(f; rtol=rtol, atol=atol / 2,
            maxevals=finite_budget, breakpoints=bounds)
        tail = _adaptive_infinite_tail(f, last(bounds), tail_scale;
            rtol=rtol, atol=atol / 2, maxevals=maxevals - finite_budget)
        return (value=finite.value + tail.value, error=finite.error + tail.error)
    end
    if q_fermi > 0.0
        maxevals >= 2 * _ADAPTIVE_PANEL_EVALS || throw(ArgumentError(
            "adaptive quadrature with a Fermi breakpoint requires maxevals >= $(2 * _ADAPTIVE_PANEL_EVALS), got $(maxevals)",
        ))
        finite_budget = maxevals ÷ 2
        tail_budget = maxevals - finite_budget
        finite = _adaptive_finite_interval(
            f,
            0.0,
            q_fermi;
            rtol=rtol,
            atol=atol / 2,
            maxevals=finite_budget,
        )
        tail = _adaptive_infinite_tail(
            f,
            q_fermi,
            tail_scale;
            rtol=rtol,
            atol=atol / 2,
            maxevals=tail_budget,
        )
        return (value=finite.value + tail.value, error=finite.error + tail.error)
    end
    return _adaptive_infinite_tail(
        f,
        0.0,
        tail_scale;
        rtol=rtol,
        atol=atol,
        maxevals=maxevals,
    )
end

@inline function _zero_temperature_pressure_radial(mass, mu_abs)
    mass_abs = abs(mass)
    mass_value = abs(_primal_float(mass_abs))
    mu_value = _primal_float(mu_abs)
    mu_value > mass_value || return zero(promote_type(typeof(mass), typeof(mu_abs)))

    q_fermi = sqrt(mu_abs * mu_abs - mass_abs * mass_abs)
    if mass_value <= 1e-14
        return mu_abs^4 / 12
    end

    energy_integral = (
        q_fermi * mu_abs * (2 * q_fermi * q_fermi + mass_abs * mass_abs) -
        mass_abs^4 * asinh(q_fermi / mass_abs)
    ) / 8
    return mu_abs * q_fermi^3 / 3 - energy_integral
end

function _calculate_log_sum_rs_reduced_zero_temperature(masses, mu_vec, xi)
    TT = promote_type(eltype(masses), eltype(mu_vec), typeof(xi))
    total = zero(TT)
    @inbounds for i in 1:3
        total += _zero_temperature_pressure_radial(
            convert(TT, masses[i]),
            abs(convert(TT, mu_vec[i])),
        )
    end
    radial_measure = convert(TT, 2) * rs_anisotropy_measure_factor(convert(TT, xi)) /
        convert(TT, (2 * π)^2)
    return -convert(TT, 6) * radial_measure * total
end

@inline function _thermal_log_tail(y, phi, phibar)
    z = exp(-y)
    return _safe_log(one(z) + 3phi * z + 3phibar * z^2 + z^3)
end

"""Fermi sea plus thermal corrections in the comoving energy coordinate.

For |mu|-m > 64T, differentiating the narrow distribution directly produces
large cancelling terms in high-order responses. The identity
log f(-y; phi, phibar) = 3y + log f(y; phibar, phi) extracts the analytic sea.
The central correction uses E=|mu| +/- T*y, so derivatives act on its smooth
measure. Both outer remainders are integrated; this is not a Sommerfeld truncation.
"""
function _degenerate_pressure_radial(mass, mu, T, phi, phibar;
    rtol::Float64, atol::Float64, maxevals::Int)
    m = abs(mass)
    a = _primal_float(mu) >= 0 ? mu : -mu
    plus_phi, plus_phibar = _primal_float(mu) >= 0 ? (phi, phibar) : (phibar, phi)
    width = 32.0
    measure = E -> E * sqrt((E - m) * (E + m))
    central_integrand = y -> 2T^2 * (
        measure(a + T * y) * _thermal_log_tail(y, plus_phi, plus_phibar) +
        measure(a - T * y) * _thermal_log_tail(y, plus_phibar, plus_phi))
    central = _adaptive_gauss_legendre_panels(central_integrand;
        rtol=rtol, atol=atol / 4, maxevals=maxevals ÷ 2,
        breakpoints=(0.0, 3.0, 12.0, width))

    upper = _adaptive_infinite_tail(
        y -> 2T^2 * measure(a + T * y) * _thermal_log_tail(y, plus_phi, plus_phibar),
        width, 1.0; rtol=rtol, atol=atol / 4, maxevals=maxevals ÷ 6)

    e_cut = a - width * T
    q_cut = sqrt((e_cut - m) * (e_cut + m))
    lower = _adaptive_gauss_legendre_panels(z -> begin
        q = q_cut * z
        energy = sqrt(q^2 + m^2)
        2T * q_cut * q^2 * _thermal_log_tail((a - energy) / T, plus_phibar, plus_phi)
    end; rtol=rtol, atol=atol / 4, maxevals=maxevals ÷ 6)

    anti = _adaptive_infinite_tail(q -> begin
        energy = sqrt(q^2 + m^2)
        2T * q^2 * _thermal_log_tail((energy + a) / T, plus_phibar, plus_phi)
    end, 0.0, _radial_tail_scale(mass, mu, _primal_float(T));
        rtol=rtol, atol=atol / 4, maxevals=maxevals - maxevals ÷ 2 - 2 * (maxevals ÷ 6))
    value = 6 * _zero_temperature_pressure_radial(m, a) +
        central.value + upper.value + lower.value + anti.value
    return (value=value, error=central.error + upper.error + lower.error + anti.error)
end

"""RS-reduced adaptive PNJL thermal grand-potential contribution.

This path applies only to scalar thermodynamic kernels whose angular dependence is
entirely contained in `E_xi`.  It integrates the transformed radial momentum to
infinity, avoiding the finite-spherical-cutoff mismatch of a naive angular
prefactor replacement.
"""
function calculate_log_sum_rs_reduced_adaptive_with_error(
    masses::SVector{3, TF},
    Φ,
    Φ̄,
    mu_vec,
    T_fm,
    xi;
    rtol::Float64=1e-8,
    atol::Float64=1e-10,
    maxevals::Int=10^7,
) where {TF}
    validate_thermal_quadrature_controls(rtol, atol, maxevals)
    T_value = _primal_float(T_fm)
    isfinite(T_value) || throw(ArgumentError("T_fm must be finite, got $(T_value)"))
    T_value >= 0.0 || throw(ArgumentError("T_fm must be nonnegative, got $(T_value)"))
    if T_value == 0.0
        value = _calculate_log_sum_rs_reduced_zero_temperature(masses, mu_vec, xi)
        return (value=value, error=0.0)
    end

    TT = promote_type(TF, typeof(Φ), typeof(Φ̄), typeof(T_fm), eltype(mu_vec), typeof(xi))
    ΦT = convert(TT, Φ)
    Φ̄T = convert(TT, Φ̄)
    Tt = convert(TT, T_fm)
    xit = convert(TT, xi)
    radial_measure = convert(TT, 2) * rs_anisotropy_measure_factor(xit) /
        convert(TT, (2 * π)^2)

    total = zero(TT)
    total_error = 0.0
    @inbounds for i in 1:3
        mass_i = convert(TT, masses[i])
        mu_i = convert(TT, mu_vec[i])
        if abs(_primal_float(mu_i)) - abs(_primal_float(mass_i)) > 64.0 * T_value
            pressure = _degenerate_pressure_radial(mass_i, mu_i, Tt, ΦT, Φ̄T;
                rtol=rtol, atol=atol, maxevals=maxevals)
            total -= pressure.value
            total_error += pressure.error
            continue
        end
        integrand = q -> begin
            qT = convert(TT, q)
            E_dist = sqrt(qT * qT + mass_i * mass_i)
            return qT * qT * (-convert(TT, 2) * Tt) *
                calculate_log_term(E_dist, mu_i, Tt, ΦT, Φ̄T)
        end
        value, error = integrate_rs_reduced_radial(
            integrand,
            mass_i,
            mu_i;
            rtol=rtol,
            atol=atol,
            maxevals=maxevals,
            thermal_scale=T_value,
        )
        total += value
        total_error += _primal_float(error)
    end
    return (
        value=radial_measure * total,
        error=abs(_primal_float(radial_measure)) * total_error,
    )
end

function calculate_log_sum_rs_reduced_adaptive(
    masses::SVector{3, TF},
    Φ,
    Φ̄,
    mu_vec,
    T_fm,
    xi;
    rtol::Float64=1e-8,
    atol::Float64=1e-10,
    maxevals::Int=10^7,
) where {TF}
    result = calculate_log_sum_rs_reduced_adaptive_with_error(
        masses,
        Φ,
        Φ̄,
        mu_vec,
        T_fm,
        xi;
        rtol=rtol,
        atol=atol,
        maxevals=maxevals,
    )
    return result.value
end

"""calculate_log_sum(masses, p_mesh, cosθ_mesh, coefficients, Φ, Φ̄, mu_vec, T_fm, xi) -> Float64

热项对数和（各向异性 RS 形式），保持与 legacy 版本一致：

-2T ∑_i ∫ d^3p/(2π)^3 [Q1 + Q2]

注意：当前实现以 Float64 为主，供 models 侧过渡期使用。
"""
function calculate_log_sum(
    masses::SVector{3, TF},
    p_mesh::AbstractMatrix,
    cosθ_mesh::AbstractMatrix,
    coefficients::AbstractMatrix,
    Φ,
    Φ̄,
    mu_vec,
    T_fm,
    xi,
) where {TF}
    TT = promote_type(TF, typeof(Φ), typeof(Φ̄), typeof(T_fm), eltype(mu_vec), typeof(xi))

    ΦT = convert(TT, Φ)
    Φ̄T = convert(TT, Φ̄)
    Tt = convert(TT, T_fm)
    xit = convert(TT, xi)

    total = zero(TT)
    invT = inv(Tt)
    floor_poly = convert(TT, POLYAKOV_EPS)

    @inbounds for i in 1:3
        mass_i = convert(TT, masses[i])
        mu_i = convert(TT, mu_vec[i])
        # Charge conjugation puts the larger fugacity first. Outside its
        # Fermi sea, the two fugacities differ by a factor independent of p.
        # Inside, invert the large one before evaluating its polynomial.
        mu_abs, phi3, bar3 = mu_i < 0 ? (-mu_i, 3Φ̄T, 3ΦT) : (mu_i, 3ΦT, 3Φ̄T)
        ratio = exp((-2mu_abs) * invT)
        for idx in eachindex(p_mesh)
            p = convert(TT, p_mesh[idx])
            cosθ = convert(TT, cosθ_mesh[idx])
            w = convert(TT, coefficients[idx])
            E_dist_i = _calculate_rs_distribution_energy(mass_i, p, xit, cosθ)
            x = (mu_abs - E_dist_i) * invT
            if x > 0
                z = exp(-x)
                log1 = 3x + log(max(one(z) + z*(bar3 + z*(phi3 + z)), floor_poly))
                zbar = exp((-E_dist_i-mu_abs) * invT)
            else
                z = exp(x)
                log1 = log(max(one(z) + z*(phi3 + z*(bar3 + z)), floor_poly))
                zbar = ratio * z
            end
            log2 = log(max(one(zbar) + zbar*(bar3 + zbar*(phi3 + zbar)), floor_poly))
            total += (log1 + log2) * w
        end
    end

    return -convert(TT, 2) * Tt * total
end

end # module PNJLIntegrals
