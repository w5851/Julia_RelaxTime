function _simple_meson_pol_params(meson::Symbol, qp)
    if meson === :pi
        return (
            channel=:P,
            m1=qp.m.u, m2=qp.m.u,
            μ1=qp.μ.u, μ2=qp.μ.u,
            A1=qp.A.u, A2=qp.A.u,
            num_s_quark=0,
        )
    elseif meson === :pi_plus
        return (
            channel=:P,
            m1=qp.m.u, m2=qp.m.d,
            μ1=qp.μ.u, μ2=qp.μ.d,
            A1=qp.A.u, A2=qp.A.d,
            num_s_quark=0,
        )
    elseif meson === :pi_minus
        return (
            channel=:P,
            m1=qp.m.d, m2=qp.m.u,
            μ1=qp.μ.d, μ2=qp.μ.u,
            A1=qp.A.d, A2=qp.A.u,
            num_s_quark=0,
        )
    elseif meson === :K
        return (
            channel=:P,
            m1=qp.m.u, m2=qp.m.s,
            μ1=qp.μ.u, μ2=qp.μ.s,
            A1=qp.A.u, A2=qp.A.s,
            num_s_quark=1,
        )
    elseif meson === :K_plus
        return (
            channel=:P,
            m1=qp.m.u, m2=qp.m.s,
            μ1=qp.μ.u, μ2=qp.μ.s,
            A1=qp.A.u, A2=qp.A.s,
            num_s_quark=1,
        )
    elseif meson === :K_minus
        return (
            channel=:P,
            m1=qp.m.s, m2=qp.m.u,
            μ1=qp.μ.s, μ2=qp.μ.u,
            A1=qp.A.s, A2=qp.A.u,
            num_s_quark=1,
        )
    elseif meson === :sigma_pi
        return (
            channel=:S,
            m1=qp.m.u, m2=qp.m.u,
            μ1=qp.μ.u, μ2=qp.μ.u,
            A1=qp.A.u, A2=qp.A.u,
            num_s_quark=0,
        )
    elseif meson === :sigma_K
        return (
            channel=:S,
            m1=qp.m.u, m2=qp.m.s,
            μ1=qp.μ.u, μ2=qp.μ.s,
            A1=qp.A.u, A2=qp.A.s,
            num_s_quark=1,
        )
    end
    throw(ArgumentError("Unsupported simple meson: $(meson)"))
end

function _build_k_coeffs(qp)
    # Analysis callers may carry the already-solved condensates alongside the
    # quark masses/chemical potentials.  Prefer that phi-native view so the
    # legacy compatibility tuple does not reconstruct H_f from a second A_f
    # quadrature.  Plain historical callers without :phi retain the old path.
    if hasproperty(qp, :phi)
        phi = qp.phi
        all(flavor -> hasproperty(phi, flavor), (:u, :d, :s)) || throw(ArgumentError(
            "quark_params.phi must provide fields :u, :d, and :s",
        ))
        return calculate_effective_couplings_from_phi(
            G_fm2,
            K_fm5,
            Float64(phi.u),
            Float64(phi.s),
        )
    end

    G_u = calculate_G_from_A(qp.A.u, qp.m.u)
    G_s = calculate_G_from_A(qp.A.s, qp.m.s)
    return calculate_effective_couplings(G_fm2, K_fm5, G_u, G_s)
end

@inline function _simple_meson_coupling(meson::Symbol, K_coeffs)
    if meson === :pi || meson === :pi_plus || meson === :pi_minus
        return K_coeffs.K123_plus
    elseif meson === :K || meson === :K_plus || meson === :K_minus
        return K_coeffs.K4567_plus
    elseif meson === :sigma_pi
        return K_coeffs.K123_minus
    elseif meson === :sigma_K
        return K_coeffs.K4567_minus
    end
    throw(ArgumentError("Unsupported simple meson: $(meson)"))
end

@inline function _phase_shift_pair(meson::Symbol)::Symbol
    if meson === :pi || meson === :pi_plus || meson === :pi_minus || meson === :sigma_pi
        return :K12
    elseif meson === :K || meson === :K_plus || meson === :K_minus || meson === :sigma_K
        return :K45
    end
    throw(ArgumentError("Unsupported phase-shift meson: $(meson)"))
end

@inline function _legacy_phase_shift_interaction(meson::Symbol, K_coeffs)
    pair = meson === :pi || meson === :pi_plus || meson === :pi_minus ? :K123 : :K4567
    channel = meson === :sigma_pi || meson === :sigma_K ? :S : :P
    return PhaseShiftInteractionSpec(
        :legacy_effective,
        pair,
        channel,
        _simple_meson_coupling(meson, K_coeffs),
        numerator_factor=2.0,
        denominator_factor=4.0,
    )
end

@inline function _full_kmt_phase_shift_interaction(meson::Symbol, kernel::FullKMTInteraction)
    if meson === :pi || meson === :K
        throw(ArgumentError("FullKMTInteraction requires charge-resolved mesons; use :pi_plus/:pi_minus/:K_plus/:K_minus"))
    end
    return _full_kmt_phase_shift_interaction_resolved(meson, kernel)
end

@inline function _full_kmt_phase_shift_interaction_resolved(meson::Symbol, kernel::FullKMTInteraction)
    return PhaseShiftInteractionSpec(
        :full_kmt_charged,
        _phase_shift_pair(meson),
        meson === :sigma_pi || meson === :sigma_K ? :S : :P,
        charged_coupling(
            kernel,
            _phase_shift_pair(meson),
            meson === :sigma_pi || meson === :sigma_K ? :S : :P,
        ),
        # Keep the current scalar BU denominator for an apples-to-apples
        # coupling A/B.  The matrix-RPA 2K normalization remains a separate
        # backend and is not silently mixed into this density diagnostic.
        numerator_factor=2.0,
        denominator_factor=4.0,
    )
end

function _resolve_phase_shift_interaction(meson::Symbol, K_coeffs, interaction)
    if interaction === nothing
        return _legacy_phase_shift_interaction(meson, K_coeffs)
    elseif interaction isa PhaseShiftInteractionSpec
        return interaction
    elseif interaction isa FullKMTInteraction
        return _full_kmt_phase_shift_interaction(meson, interaction)
    end
    throw(ArgumentError(
        "interaction must be nothing, PhaseShiftInteractionSpec, or FullKMTInteraction",
    ))
end

@inline function _phase_shift_interaction_metadata(interaction)
    interaction === nothing && return (
        backend=:legacy_effective,
        pair=:unknown,
        channel=:unknown,
        coupling=NaN,
        numerator_factor=NaN,
        denominator_factor=NaN,
    )
    interaction isa FullKMTInteraction && return (
        backend=:full_kmt_charged,
        pair=:unknown,
        channel=:unknown,
        coupling=NaN,
        numerator_factor=2.0,
        denominator_factor=4.0,
    )
    return (
        backend=interaction.backend,
        pair=interaction.pair,
        channel=interaction.channel,
        coupling=interaction.coupling,
        numerator_factor=interaction.numerator_factor,
        denominator_factor=interaction.denominator_factor,
    )
end

function _polarization_components(
    meson::Symbol,
    ω::T,
    q::Real,
    qp,
    tp;
    eta::Float64,
    real_axis_mode::Symbol,
) where {T<:Real}
    pol = _simple_meson_pol_params(meson, qp)
    axis = _resolve_real_axis_config(real_axis_mode, eta)
    Π_re, Π_im = if axis.mode === :finite_eta
        polarization_with_width(
            pol.channel, ω, 2.0 * axis.eta, q,
            pol.m1, pol.m2,
            pol.μ1, pol.μ2,
            tp.T, tp.Φ, tp.Φbar, tp.ξ,
            pol.A1, pol.A2, pol.num_s_quark; _combine=true,
        )
    else
        polarization_aniso(
            pol.channel, ω, q,
            pol.m1, pol.m2,
            pol.μ1, pol.μ2,
            tp.T, tp.Φ, tp.Φbar, tp.ξ,
            pol.A1, pol.A2, pol.num_s_quark,
        )
    end
    TΠ = promote_type(typeof(Π_re), typeof(Π_im))
    return Complex{TΠ}(Π_re, Π_im)
end

function _propagator_components(
    meson::Symbol,
    ω::T,
    q::Real,
    qp,
    tp,
    K_coeffs;
    interaction_spec=nothing,
    eta::Float64,
    real_axis_mode::Symbol,
) where {T<:Real}
    Π = _polarization_components(meson, ω, q, qp, tp; eta=eta, real_axis_mode=real_axis_mode)
    if interaction_spec === nothing
        D = meson_propagator_simple(meson, K_coeffs, Π)
        return real(D), imag(D)
    end
    interaction = interaction_spec === nothing ?
        _legacy_phase_shift_interaction(meson, K_coeffs) : interaction_spec
    K = interaction.coupling
    TΠ = promote_type(typeof(real(Π)), typeof(K))
    denom = one(Π) - TΠ(interaction.denominator_factor) * TΠ(K) * Π
    if !(isfinite(real(denom)) && isfinite(imag(denom)))
        return 0.0, 0.0
    end
    if abs(denom) < TΠ(_PHASE_SHIFT_PROPAGATOR_DENOM_EPS)
        denom += Complex{TΠ}(zero(TΠ), TΠ(_PHASE_SHIFT_PROPAGATOR_DENOM_EPS))
    end
    D = (TΠ(interaction.numerator_factor) * TΠ(K)) / denom
    return real(D), imag(D)
end

function _inverse_propagator_components(
    meson::Symbol,
    ω::T,
    q::Real,
    qp,
    tp,
    K_coeffs;
    interaction_spec=nothing,
    eta::Float64,
    real_axis_mode::Symbol,
) where {T<:Real}
    Π = _polarization_components(meson, ω, q, qp, tp; eta=eta, real_axis_mode=real_axis_mode)
    if interaction_spec === nothing
        K = _simple_meson_coupling(meson, K_coeffs)
        TΠ = promote_type(typeof(real(Π)), typeof(K))
        denom = one(Π) - TΠ(4) * TΠ(K) * Π
        return real(denom), imag(denom)
    end
    interaction = interaction_spec === nothing ?
        _legacy_phase_shift_interaction(meson, K_coeffs) : interaction_spec
    K = interaction.coupling
    TΠ = promote_type(typeof(real(Π)), typeof(K))
    denom = one(Π) - TΠ(interaction.denominator_factor) * TΠ(K) * Π
    return real(denom), imag(denom)
end

function _propagator_phase(
    meson::Symbol,
    ω::T,
    q::Real,
    qp,
    tp,
    K_coeffs;
    interaction_spec=nothing,
    eta::Float64,
    real_axis_mode::Symbol,
    phase_convention::Symbol,
) where {T<:Real}
    convention = _phase_convention_symbol(phase_convention)
    if convention === :arg_inverse_propagator
        reI, imI = _inverse_propagator_components(
            meson, ω, q, qp, tp, K_coeffs;
            interaction_spec=interaction_spec,
            eta=eta,
            real_axis_mode=real_axis_mode,
        )
        return -atan(imI, reI)
    end
    reD, imD = _propagator_components(
        meson, ω, q, qp, tp, K_coeffs;
        interaction_spec=interaction_spec,
        eta=eta,
        real_axis_mode=real_axis_mode,
    )
    return atan(imD, reD)
end
