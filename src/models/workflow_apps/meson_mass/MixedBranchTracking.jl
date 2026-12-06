@inline function _as_vec2(x)::Union{Nothing,Vector{Float64}}
    x === nothing && return nothing
    if x isa AbstractVector && length(x) >= 2
        return Float64[x[1], x[2]]
    end
    return nothing
end

@inline function _is_default_hadron_seed(seed_state)::Bool
    seed_state === HADRON_SEED_5 && return true
    if seed_state isa AbstractVector && length(seed_state) >= 5
        return all(Float64.(seed_state[1:5]) .== Float64.(HADRON_SEED_5[1:5]))
    end
    return false
end

@inline function _normalize_meson_continuation_state(continuation_state)
    continuation_state === nothing && return (
        equilibrium_seed_state=nothing,
        meson_seed_state=nothing,
        mixed_seed_tracking_state=nothing,
    )

    eq_seed = hasproperty(continuation_state, :equilibrium_seed_state) ? getproperty(continuation_state, :equilibrium_seed_state) : nothing
    meson_seed_state = hasproperty(continuation_state, :meson_seed_state) ? getproperty(continuation_state, :meson_seed_state) : nothing
    mixed_seed_tracking_state = hasproperty(continuation_state, :mixed_seed_tracking_state) ? getproperty(continuation_state, :mixed_seed_tracking_state) : nothing

    return (
        equilibrium_seed_state=eq_seed,
        meson_seed_state=meson_seed_state,
        mixed_seed_tracking_state=mixed_seed_tracking_state,
    )
end

"""
    build_meson_continuation_state(result) -> NamedTuple

从一次 meson workflow 结果中提取 continuation 所需的最小状态。
调用方应优先传递该对象，而不是在脚本层手工维护三份 seed。
"""
function build_meson_continuation_state(result)
    return (
        equilibrium_seed_state=collect(result.equilibrium.x_state),
        meson_seed_state=result.meson_seed_state,
        mixed_seed_tracking_state=result.mixed_seed_tracking,
    )
end

@inline function _normalize_physical_pole_sign(mass::Float64, gamma::Float64)
    if isfinite(mass) && mass < 0.0
        return (-mass, isfinite(gamma) ? abs(gamma) : gamma, true)
    end
    return (mass, gamma, false)
end

@inline function _mixed_pair(meson::Symbol)
    if meson === :eta || meson === :eta_prime
        return (:eta, :eta_prime, :P)
    elseif meson === :sigma || meson === :sigma_prime
        return (:sigma, :sigma_prime, :S)
    end
    throw(ArgumentError("not a mixed meson: $meson"))
end

@inline function _label_sign_for_mixed(meson::Symbol)::Int
    if meson === :eta || meson === :sigma
        return -1
    elseif meson === :eta_prime || meson === :sigma_prime
        return 1
    end
    throw(ArgumentError("not a mixed meson: $meson"))
end

@inline function _selected_branch_score_for_meson(meson::Symbol, score_plus::Float64, score_minus::Float64)::Float64
    return _label_sign_for_mixed(meson) == 1 ? score_plus : score_minus
end

@inline function _distance_to_box(x::Float64, xmin::Float64, xmax::Float64)::Float64
    if x < xmin
        return xmin - x
    elseif x > xmax
        return x - xmax
    end
    return 0.0
end

function _mixed_branch_scores(
    meson::Symbol,
    mass::Float64,
    gamma::Float64,
    qp::NamedTuple,
    tp::NamedTuple,
    k_norm::Float64,
)
    _, _, channel_sym = _mixed_pair(meson)
    qpA = ensure_quark_params_has_A(qp, tp)

    G_u = calculate_G_from_A(qpA.A.u, qpA.m.u)
    G_s = calculate_G_from_A(qpA.A.s, qpA.m.s)
    Kc = calculate_effective_couplings(G_fm2, K_fm5, G_u, G_s)

    μq = qp.μ.u
    m_u = qp.m.u
    m_s = qp.m.s

    Πuu_re, Πuu_im = polarization_with_width(
        channel_sym,
        mass,
        gamma,
        k_norm,
        m_u,
        m_u,
        μq,
        μq,
        tp.T,
        tp.Φ,
        tp.Φbar,
        tp.ξ,
        qpA.A.u,
        qpA.A.u,
        0,
    )
    Πss_re, Πss_im = polarization_with_width(
        channel_sym,
        mass,
        gamma,
        k_norm,
        m_s,
        m_s,
        μq,
        μq,
        tp.T,
        tp.Φ,
        tp.Φbar,
        tp.ξ,
        qpA.A.s,
        qpA.A.s,
        2,
    )
    Πuu = ComplexF64(Πuu_re, Πuu_im)
    Πss = ComplexF64(Πss_re, Πss_im)
    elems = mixing_matrix_elements(Πuu, Πss, Kc, channel_sym)

    root = sqrt((elems.M00 - elems.M88)^2 + 4.0 * elems.M08^2)
    plus_v = (elems.M00 + elems.M88) + root
    minus_v = (elems.M00 + elems.M88) - root

    score_plus = hypot(real(plus_v), imag(plus_v))
    score_minus = hypot(real(minus_v), imag(minus_v))
    return score_plus, score_minus
end

function _annotate_mixed_branch_scores(
    meson_results::Dict{Symbol,NamedTuple},
    qp::NamedTuple,
    tp::NamedTuple,
    k_norm::Float64,
)
    for meson in keys(meson_results)
        _is_mixed_meson(meson) || continue
        entry = meson_results[meson]
        if !isfinite(entry.mass) || !isfinite(entry.gamma)
            meson_results[meson] = merge(entry, (
                branch_score_plus=Inf,
                branch_score_minus=Inf,
                branch_score_selected=Inf,
                branch_sign=0,
            ))
            continue
        end
        splus, sminus = _mixed_branch_scores(
            meson,
            Float64(entry.mass),
            Float64(entry.gamma),
            qp,
            tp,
            k_norm,
        )
        sign_label = _label_sign_for_mixed(meson)
        ssel = sign_label == 1 ? splus : sminus
        meson_results[meson] = merge(entry, (
            branch_score_plus=splus,
            branch_score_minus=sminus,
            branch_score_selected=ssel,
            branch_sign=sign_label,
        ))
    end
end

function _apply_identity_alignment!(meson_results::Dict{Symbol,NamedTuple})
    for pair in ((:eta, :eta_prime), (:sigma, :sigma_prime))
        m1, m2 = pair
        (haskey(meson_results, m1) && haskey(meson_results, m2)) || continue

        e1 = meson_results[m1]
        e2 = meson_results[m2]

        # Option A: label mapping (m1->-, m2->+)
        cost_A = Float64(e1.branch_score_minus) + Float64(e2.branch_score_plus)
        # Option B: swapped identity (m1->+, m2->-)
        cost_B = Float64(e1.branch_score_plus) + Float64(e2.branch_score_minus)

        if cost_B < cost_A
            meson_results[m1], meson_results[m2] = e2, e1
            e1 = meson_results[m1]
            e2 = meson_results[m2]
            meson_results[m1] = merge(e1, (
                branch_score_selected=Float64(e1.branch_score_minus),
                branch_sign=-1,
            ))
            meson_results[m2] = merge(e2, (
                branch_score_selected=Float64(e2.branch_score_plus),
                branch_sign=1,
            ))
        else
            meson_results[m1] = merge(e1, (
                branch_score_selected=Float64(e1.branch_score_minus),
                branch_sign=-1,
            ))
            meson_results[m2] = merge(e2, (
                branch_score_selected=Float64(e2.branch_score_plus),
                branch_sign=1,
            ))
        end
    end
end

@inline function _tracking_keys_for_mixed_pair(meson::Symbol)
    if meson === :eta || meson === :eta_prime
        return (:eta_minus, :eta_plus)
    elseif meson === :sigma || meson === :sigma_prime
        return (:sigma_minus, :sigma_plus)
    end
    throw(ArgumentError("not a mixed meson: $meson"))
end

@inline function _seed_distance(entry, seed::Vector{Float64})
    m = Float64(entry.mass)
    g = Float64(entry.gamma)
    if !(isfinite(m) && isfinite(g) && isfinite(seed[1]) && isfinite(seed[2]))
        return Inf
    end
    return hypot(m - seed[1], g - seed[2])
end

function _normalize_tracking_seed_state(mixed_seed_tracking_state)
    out = Dict{Symbol,Vector{Float64}}()
    mixed_seed_tracking_state isa AbstractDict || return out
    for (k, v) in mixed_seed_tracking_state
        k isa Symbol || continue
        vv = _as_vec2(v)
        vv === nothing && continue
        out[k] = vv
    end
    return out
end

function _apply_identity_tracking_label_output!(
    meson_results::Dict{Symbol,NamedTuple},
    tracking_seed_in::Dict{Symbol,Vector{Float64}},
)
    tracking_out = Dict{Symbol,Vector{Float64}}()

    for pair in ((:eta, :eta_prime), (:sigma, :sigma_prime))
        m1, m2 = pair
        (haskey(meson_results, m1) && haskey(meson_results, m2)) || continue

        e1 = meson_results[m1]
        e2 = meson_results[m2]
        minus_key, plus_key = _tracking_keys_for_mixed_pair(m1)

        prev_minus = get(tracking_seed_in, minus_key, nothing)
        prev_plus = get(tracking_seed_in, plus_key, nothing)

        continuity_A = Inf
        continuity_B = Inf
        if prev_minus !== nothing && prev_plus !== nothing
            continuity_A = _seed_distance(e1, prev_minus) + _seed_distance(e2, prev_plus)
            continuity_B = _seed_distance(e2, prev_minus) + _seed_distance(e1, prev_plus)
        end

        branch_A = Float64(e1.branch_score_minus) + Float64(e2.branch_score_plus)
        branch_B = Float64(e1.branch_score_plus) + Float64(e2.branch_score_minus)

        swap = if isfinite(continuity_A) && isfinite(continuity_B)
            continuity_B < continuity_A || (isapprox(continuity_B, continuity_A; atol=1e-12) && branch_B < branch_A)
        else
            branch_B < branch_A
        end

        minus_entry = swap ? e2 : e1
        plus_entry = swap ? e1 : e2

        meson_results[m1] = merge(minus_entry, (
            branch_score_selected=Float64(minus_entry.branch_score_minus),
            branch_sign=-1,
        ))
        meson_results[m2] = merge(plus_entry, (
            branch_score_selected=Float64(plus_entry.branch_score_plus),
            branch_sign=1,
        ))

        tracking_out[minus_key] = Float64[Float64(minus_entry.mass), Float64(minus_entry.gamma)]
        tracking_out[plus_key] = Float64[Float64(plus_entry.mass), Float64(plus_entry.gamma)]
    end

    return tracking_out
end

function _build_tracking_state_strict_sign_binding(
    meson_results::Dict{Symbol,NamedTuple},
)
    tracking_out = Dict{Symbol,Vector{Float64}}()
    for pair in ((:eta, :eta_prime), (:sigma, :sigma_prime))
        m1, m2 = pair
        (haskey(meson_results, m1) && haskey(meson_results, m2)) || continue
        minus_key, plus_key = _tracking_keys_for_mixed_pair(m1)
        e1 = meson_results[m1]
        e2 = meson_results[m2]
        tracking_out[minus_key] = Float64[Float64(e1.mass), Float64(e1.gamma)]
        tracking_out[plus_key] = Float64[Float64(e2.mass), Float64(e2.gamma)]
    end
    return tracking_out
end

@inline function _is_mixed_meson(meson::Symbol)::Bool
    return meson === :eta || meson === :eta_prime || meson === :sigma || meson === :sigma_prime
end

function _apply_physical_pole_sign_convention!(meson_results::Dict{Symbol,NamedTuple}, qp::NamedTuple)
    for (meson, entry) in collect(meson_results)
        hasproperty(entry, :mass) && hasproperty(entry, :gamma) || continue
        mass, gamma, flipped = _normalize_physical_pole_sign(Float64(entry.mass), Float64(entry.gamma))
        prior_flipped = hasproperty(entry, :root_sign_flipped) ? Bool(entry.root_sign_flipped) : false
        root_sign_flipped = prior_flipped || flipped
        if _is_mixed_meson(meson)
            thr = mott_threshold_masses(meson, qp)
            gaps = isfinite(mass) ? mott_gaps(meson, mass, qp) : (uu=NaN, ss=NaN, min=NaN)
            meson_results[meson] = merge(entry, (
                mass=mass,
                gamma=gamma,
                root_sign_flipped=root_sign_flipped,
                threshold=thr,
                gaps=gaps,
            ))
        else
            thr = mott_threshold_mass(meson, qp)
            gapv = isfinite(mass) ? mott_gap(meson, mass, qp) : NaN
            meson_results[meson] = merge(entry, (
                mass=mass,
                gamma=gamma,
                root_sign_flipped=root_sign_flipped,
                threshold=thr,
                gap=gapv,
            ))
        end
    end
    return meson_results
end
