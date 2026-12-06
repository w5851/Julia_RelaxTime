@inline function _require_phase_shift_isotropic_xi(ξ::Float64)
    abs(ξ) <= 1e-12 && return
    throw(ArgumentError(
        "current phase-shift meson-density helper only supports xi = 0 isotropic reduction, got xi=$(ξ)"
    ))
end

@inline function _require_positive_node_count(name::AbstractString, n::Int)
    n > 1 && return
    throw(ArgumentError("$(name) must be > 1, got $(n)"))
end

@inline function _real_axis_mode_symbol(real_axis_mode::Symbol)::Symbol
    if real_axis_mode === :finite_eta || real_axis_mode === :legacy_finite_eta
        return :finite_eta
    elseif real_axis_mode === :pv_b0_eta0 ||
           real_axis_mode === :bu2020_pv_eta0 ||
           real_axis_mode === :eta0_pv_b0
        return :pv_b0_eta0
    end
    throw(ArgumentError("real_axis_mode must be :finite_eta or :pv_b0_eta0, got $(real_axis_mode)"))
end

@inline function _phase_convention_symbol(phase_convention::Symbol)::Symbol
    if phase_convention === :arg_propagator || phase_convention === :propagator
        return :arg_propagator
    elseif phase_convention === :arg_inverse_propagator ||
           phase_convention === :inverse_propagator ||
           phase_convention === :arg_inverse
        return :arg_inverse_propagator
    end
    throw(ArgumentError("phase_convention must be :arg_propagator or :arg_inverse_propagator, got $(phase_convention)"))
end

@inline function _phase_display_symbol(phase_display::Symbol)::Symbol
    if phase_display === :unwrapped || phase_display === :phase_unwrapped
        return :unwrapped
    elseif phase_display === :fold_0_pi ||
           phase_display === :folded_0_pi ||
           phase_display === :display_fold_0_pi
        return :fold_0_pi
    end
    throw(ArgumentError("phase_display must be :unwrapped or :fold_0_pi, got $(phase_display)"))
end

@inline function _phase_anchor_symbol(phase_anchor::Symbol)::Symbol
    if phase_anchor === :none || phase_anchor === :legacy_unanchored
        return :none
    elseif phase_anchor === :high_energy_zero ||
           phase_anchor === :anchor_high_energy_zero ||
           phase_anchor === :strict_high_energy_zero
        return :high_energy_zero
    end
    throw(ArgumentError("phase_anchor must be :none or :high_energy_zero, got $(phase_anchor)"))
end

@inline function _density_policy_symbol(density_policy::Symbol)::Symbol
    if density_policy === :strict_normal_domain || density_policy === :strict
        return :strict_normal_domain
    elseif density_policy === :excitation_only_E_gt_mu || density_policy === :excitation_only
        return :excitation_only_E_gt_mu
    elseif density_policy === :x_min_cut || density_policy === :bose_x_min_cut
        return :x_min_cut
    end
    throw(ArgumentError("density_policy must be :strict_normal_domain, :excitation_only_E_gt_mu, or :x_min_cut, got $(density_policy)"))
end

@inline function _noanom_policy_symbol(noanom_policy::Symbol)::Symbol
    if noanom_policy === :none || noanom_policy === :full
        return :none
    elseif noanom_policy === :low_energy_branch_subtraction ||
           noanom_policy === :temp7_low_energy_branch_subtraction
        return :low_energy_branch_subtraction
    end
    throw(ArgumentError("noanom_policy must be :none or :low_energy_branch_subtraction, got $(noanom_policy)"))
end

@inline function _empty_noanom_diag(noanom_policy::Symbol)
    policy = _noanom_policy_symbol(noanom_policy)
    return (
        noanom_policy=policy,
        noanom_applied=false,
        noanom_removed_component_count=0,
        noanom_removed_omega_min=NaN,
        noanom_removed_omega_max=NaN,
        noanom_landau_omega_min=NaN,
        noanom_landau_omega_max=NaN,
    )
end

@inline function _phase_shift_omega_lower_bound(omega_min::Float64, μ::Float64)::Float64
    return omega_min > μ ? omega_min : nextfloat(μ)
end

@inline function _resolve_real_axis_config(real_axis_mode::Symbol, eta::Float64)
    mode = _real_axis_mode_symbol(real_axis_mode)
    if mode === :finite_eta
        eta > 0.0 || throw(ArgumentError(
            "real_axis_mode=:finite_eta requires eta > 0; use real_axis_mode=:pv_b0_eta0 for the eta=0 principal-value branch"
        ))
        return (mode=mode, eta=eta, polarization_backend=:finite_width)
    end
    return (mode=mode, eta=0.0, polarization_backend=:pv_b0_real_axis)
end

function _phase_shift_energy_domain(
    omega_min::Float64,
    omega_max::Float64,
    omega_nodes::Int,
    μ::Float64,
    T::Float64;
    density_policy::Symbol,
    bose_x_min::Float64=0.0,
)
    policy = _density_policy_symbol(density_policy)
    omega_max > omega_min || throw(ArgumentError("omega_max must exceed omega_min=$(omega_min)"))
    bose_x_min >= 0.0 || throw(ArgumentError("bose_x_min must be nonnegative, got $(bose_x_min)"))

    probe_grid, _ = gauleg(omega_min, omega_max, omega_nodes)
    unsafe_support = omega_min <= μ
    unsafe_count = count(ω -> Float64(ω) <= μ, probe_grid)
    unsafe_count = unsafe_support ? max(unsafe_count, 1) : unsafe_count
    min_E_minus_mu = omega_min - μ

    if policy === :strict_normal_domain
        if unsafe_support
            return (
                policy=policy,
                omega_lower=omega_min,
                unsafe=true,
                no_support=false,
                unsafe_bose_count=unsafe_count,
                min_E_minus_mu=min_E_minus_mu,
                bose_x_min=0.0,
                status=:unsafe_bose_domain,
                message="strict_normal_domain found omega <= mu_M support; use an explicit diagnostic density_policy to continue",
            )
        end
        return (
            policy=policy,
            omega_lower=omega_min,
            unsafe=false,
            no_support=false,
            unsafe_bose_count=0,
            min_E_minus_mu=min_E_minus_mu,
            bose_x_min=0.0,
            status=:ok,
            message="",
        )
    elseif policy === :excitation_only_E_gt_mu
        omega_lower = omega_min > μ ? omega_min : nextfloat(μ)
        return (
            policy=policy,
            omega_lower=omega_lower,
            unsafe=false,
            no_support=omega_lower >= omega_max,
            unsafe_bose_count=unsafe_count,
            min_E_minus_mu=min_E_minus_mu,
            bose_x_min=0.0,
            status=omega_lower >= omega_max ? :no_bose_safe_support : :ok,
            message=omega_lower >= omega_max ? "excitation_only_E_gt_mu has no omega > mu_M support in the requested window" : "",
        )
    end

    T > 0.0 || throw(ArgumentError("density_policy=:x_min_cut requires T > 0"))
    omega_lower = max(omega_min, μ + bose_x_min * T)
    return (
        policy=policy,
        omega_lower=omega_lower,
        unsafe=false,
        no_support=omega_lower >= omega_max,
        unsafe_bose_count=unsafe_count,
        min_E_minus_mu=min_E_minus_mu,
        bose_x_min=bose_x_min,
        status=omega_lower >= omega_max ? :no_bose_safe_support : :ok,
        message=omega_lower >= omega_max ? "x_min_cut has no omega support above the requested Bose x_min" : "",
    )
end

@inline function _complex_phase(z::Complex{T})::T where {T<:Real}
    return atan(imag(z), real(z))
end

@inline function _phase_derivative_from_components(reD::T, imD::T, dre::T, dim::T) where {T<:Real}
    denom = reD * reD + imD * imD
    return (reD * dim - imD * dre) / denom
end

function _unwrap_phases(phases::AbstractVector{<:Real}; branch_tol::Real=0.0)
    branch_tol >= 0.0 || throw(ArgumentError("branch_tol must be nonnegative, got $(branch_tol)"))
    out = similar(phases)
    isempty(phases) && return out
    out[1] = phases[1]
    shift = zero(eltype(phases))
    for i in 2:length(phases)
        Δ = phases[i] - phases[i - 1]
        if Δ > (π - branch_tol)
            shift -= 2π
        elseif Δ < (-π + branch_tol)
            shift += 2π
        end
        out[i] = phases[i] + shift
    end
    return out
end

@inline function _fold_phase_0_pi(δ::Real)
    return π - abs(mod(Float64(δ), 2π) - π)
end

function _apply_phase_display(phase_unwrapped::AbstractVector{<:Real}, phase_display::Symbol)
    display = _phase_display_symbol(phase_display)
    if display === :fold_0_pi
        return [_fold_phase_0_pi(δ) for δ in phase_unwrapped]
    end
    return [Float64(δ) for δ in phase_unwrapped]
end

function _strip_small_leading_components(
    δs::Vector{Float64};
    eps::Float64=DEFAULT_NOANOM_COMPONENT_EPS,
    leading_peak_min::Float64=DEFAULT_NOANOM_LEADING_COMPONENT_PEAK_MIN,
)
    out = copy(δs)
    i = 1
    while i <= length(out)
        while i <= length(out) && !(isfinite(out[i]) && out[i] > eps)
            i += 1
        end
        i > length(out) && return out

        j = i
        peak = out[i]
        while j < length(out) && isfinite(out[j + 1]) && out[j + 1] > eps
            j += 1
            peak = max(peak, out[j])
        end
        peak >= leading_peak_min && return out
        out[i:j] .= 0.0
        i = j + 1
    end
    return out
end

function _connected_positive_components(
    ωs::AbstractVector{<:Real},
    δs::AbstractVector{<:Real};
    eps::Float64=DEFAULT_NOANOM_COMPONENT_EPS,
)
    length(ωs) == length(δs) || throw(ArgumentError("omega and phase arrays must have the same length"))
    comps = NamedTuple[]
    i = 1
    while i <= length(δs)
        while i <= length(δs) && !(isfinite(Float64(δs[i])) && Float64(δs[i]) > eps)
            i += 1
        end
        i > length(δs) && break

        j = i
        peak = Float64(δs[i])
        peak_idx = i
        while j < length(δs) && isfinite(Float64(δs[j + 1])) && Float64(δs[j + 1]) > eps
            j += 1
            if Float64(δs[j]) >= peak
                peak = Float64(δs[j])
                peak_idx = j
            end
        end
        push!(comps, (
            i=i,
            j=j,
            ω_lo=Float64(ωs[i]),
            ω_hi=Float64(ωs[j]),
            peak=peak,
            peak_ω=Float64(ωs[peak_idx]),
        ))
        i = j + 1
    end
    return comps
end

function _noanom_landau_window(meson::Symbol, qp)
    meson === :K_plus || return nothing
    μ_shift = Float64(qp.μ.u) - Float64(qp.μ.s)
    hi = μ_shift + abs(Float64(qp.m.s) - Float64(qp.m.u))
    hi <= 0.0 && return nothing
    return (lo=max(0.0, μ_shift), hi=hi)
end

function _apply_noanom_policy(
    meson::Symbol,
    omega_grid::AbstractVector{<:Real},
    phase_unwrapped::AbstractVector{<:Real},
    qp;
    noanom_policy::Symbol,
    phase_display::Symbol=:unwrapped,
)
    policy = _noanom_policy_symbol(noanom_policy)
    base_diag = (
        noanom_policy=policy,
        noanom_applied=false,
        noanom_removed_component_count=0,
        noanom_removed_omega_min=NaN,
        noanom_removed_omega_max=NaN,
        noanom_landau_omega_min=NaN,
        noanom_landau_omega_max=NaN,
    )
    policy === :none && return _apply_phase_display(phase_unwrapped, phase_display), base_diag

    display_phases = _strip_small_leading_components([_fold_phase_0_pi(δ) for δ in phase_unwrapped])
    window = _noanom_landau_window(meson, qp)
    window === nothing && return display_phases, merge(base_diag, (noanom_applied=(meson === :K_plus),))

    comps = _connected_positive_components(omega_grid, display_phases)
    isempty(comps) && return display_phases, merge(base_diag, (
        noanom_applied=true,
        noanom_landau_omega_min=window.lo,
        noanom_landau_omega_max=window.hi,
    ))

    out = copy(display_phases)
    steps = [
        abs(Float64(omega_grid[i + 1]) - Float64(omega_grid[i]))
        for i in 1:(length(omega_grid) - 1)
        if isfinite(Float64(omega_grid[i + 1])) && isfinite(Float64(omega_grid[i]))
    ]
    omega_margin = isempty(steps) ? 0.0 : DEFAULT_NOANOM_LANDAU_MARGIN_STEPS * minimum(steps)
    removed_min = Inf
    removed_max = -Inf
    removed_count = 0

    for comp in comps
        overlaps_landau = comp.ω_hi >= window.lo - omega_margin && comp.ω_lo <= window.hi + omega_margin
        ends_in_landau = comp.ω_hi <= window.hi + omega_margin
        has_visible_weight = comp.peak > DEFAULT_NOANOM_COMPONENT_EPS
        if overlaps_landau && ends_in_landau && has_visible_weight
            out[comp.i:comp.j] .= 0.0
            removed_count += 1
            removed_min = min(removed_min, comp.ω_lo)
            removed_max = max(removed_max, comp.ω_hi)
        end
    end

    return out, (
        noanom_policy=policy,
        noanom_applied=true,
        noanom_removed_component_count=removed_count,
        noanom_removed_omega_min=removed_count == 0 ? NaN : removed_min,
        noanom_removed_omega_max=removed_count == 0 ? NaN : removed_max,
        noanom_landau_omega_min=window.lo,
        noanom_landau_omega_max=window.hi,
    )
end

@inline function _phase_shift_scheme_symbol(scheme::Symbol)::Symbol
    if scheme === :current || scheme === :phase_e3 || scheme === :phase_shift_current
        return :phase_shift_current
    elseif scheme === :gbu || scheme === :gbu_reference || scheme === :generalized_bu || scheme === :phase_shift_gbu_reference
        return :phase_shift_gbu_reference
    end
    throw(ArgumentError("phase-shift scheme must be :current/:phase_e3 or :gbu/:gbu_reference/:generalized_bu, got $(scheme)"))
end

@inline function _gbu_phase_function(δ::T)::T where {T<:Real}
    return δ - 0.5 * sin(2.0 * δ)
end

@inline function _phase_shift_weighted_phase(δ::T, scheme::Symbol)::T where {T<:Real}
    scheme_sym = _phase_shift_scheme_symbol(scheme)
    if scheme_sym === :phase_shift_current
        return δ
    end
    return _gbu_phase_function(δ)
end

@inline function _phase_shift_weight_derivative_factor(δ::T, scheme::Symbol)::T where {T<:Real}
    scheme_sym = _phase_shift_scheme_symbol(scheme)
    if scheme_sym === :phase_shift_current
        return one(T)
    end
    return T(2) * sin(δ)^2
end
