"""
    phase_shift_meson_number_density(meson, quark_params, thermo_params; kwargs...) -> NamedTuple

当前最小 Phase-E3 口径下的单通道相移介子数密度辅助函数。

约束：
- 仅支持 `xi = 0`
- 支持 `:pi` / `:K` 聚合通道以及 `:pi_plus` / `:pi_minus` / `:K_plus` / `:K_minus`
- 数值积分固定采用 GL + 硬截断
"""
function phase_shift_meson_number_density(
    meson::Symbol,
    quark_params,
    thermo_params;
    degeneracy::Integer=meson_degeneracy(meson),
    μ::Float64=0.0,
    scheme::Symbol=:current,
    qmax::Float64=DEFAULT_PHASE_SHIFT_Q_MAX,
    q_nodes::Int=DEFAULT_PHASE_SHIFT_Q_NODES,
    omega_min::Float64=0.05,
    omega_max::Float64=DEFAULT_PHASE_SHIFT_OMEGA_MAX,
    omega_nodes::Int=DEFAULT_PHASE_SHIFT_OMEGA_NODES,
    eta::Float64=DEFAULT_PHASE_SHIFT_ETA,
    real_axis_mode::Symbol=DEFAULT_PHASE_SHIFT_REAL_AXIS_MODE,
    phase_convention::Symbol=DEFAULT_PHASE_SHIFT_PHASE_CONVENTION,
    phase_display::Symbol=:unwrapped,
    phase_anchor::Symbol=DEFAULT_PHASE_SHIFT_PHASE_ANCHOR,
    omega_measure::Symbol=DEFAULT_PHASE_SHIFT_OMEGA_MEASURE,
    density_policy::Symbol=DEFAULT_PHASE_SHIFT_DENSITY_POLICY,
    bose_x_min::Float64=0.0,
    noanom_policy::Symbol=DEFAULT_PHASE_SHIFT_NOANOM_POLICY,
    interaction=nothing,
)
    degeneracy > 0 || throw(ArgumentError("degeneracy must be positive, got $(degeneracy)"))
    _require_positive_node_count("q_nodes", q_nodes)
    _require_positive_node_count("omega_nodes", omega_nodes)
    qmax > 0.0 || throw(ArgumentError("qmax must be positive, got $(qmax)"))
    scheme_sym = _phase_shift_scheme_symbol(scheme)
    axis = _resolve_real_axis_config(real_axis_mode, eta)
    convention = _phase_convention_symbol(phase_convention)
    display = _phase_display_symbol(phase_display)
    anchor = _phase_anchor_symbol(phase_anchor)
    measure = bu_omega_measure(omega_measure)
    measure_factor = bu_omega_measure_factor(measure)
    noanom_diag_empty = _empty_noanom_diag(noanom_policy)
    interaction_meta = _phase_shift_interaction_metadata(interaction)

    tp = thermo_params
    T_fm = Float64(tp.T)
    _require_nonnegative("temperature T", T_fm)
    _require_phase_shift_isotropic_xi(Float64(tp.ξ))
    domain = _phase_shift_energy_domain(
        omega_min,
        omega_max,
        omega_nodes,
        μ,
        T_fm;
        density_policy=density_policy,
        bose_x_min=bose_x_min,
    )

    if T_fm <= 0.0
        return (
            meson=meson,
            density=0.0,
            q_integral_estimate=0.0,
            omega_shell_at_qmax=0.0,
            qmax=qmax,
            q_nodes=q_nodes,
            omega_min=omega_min,
            omega_min_effective=omega_min,
            omega_max=omega_max,
            omega_nodes=omega_nodes,
            degeneracy=Int(degeneracy),
            scheme=scheme_sym,
            eta=axis.eta,
            real_axis_mode=axis.mode,
            polarization_backend=axis.polarization_backend,
            phase_convention=convention,
            phase_display=display,
            phase_anchor=anchor,
            omega_measure=measure,
            omega_measure_factor=measure_factor,
            max_abs_high_energy_phase_before_anchor=NaN,
            max_abs_phase_anchor_shift=NaN,
            max_high_energy_tail_span=NaN,
            density_policy=domain.policy,
            noanom_diag_empty...,
            interaction_backend=interaction_meta.backend,
            interaction_pair=interaction_meta.pair,
            interaction_channel=interaction_meta.channel,
            interaction_coupling=interaction_meta.coupling,
            interaction_numerator_factor=interaction_meta.numerator_factor,
            interaction_denominator_factor=interaction_meta.denominator_factor,
            unsafe_bose_count=0,
            min_E_minus_mu=omega_min - μ,
            bose_x_min=domain.bose_x_min,
            status=:ok,
            message="",
        )
    end

    if domain.unsafe || domain.no_support
        density_val = domain.no_support ? 0.0 : NaN
        return (
        meson=meson,
        density=density_val,
        q_integral_estimate=density_val,
        omega_shell_at_qmax=density_val,
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_min,
        omega_min_effective=domain.omega_lower,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        degeneracy=Int(degeneracy),
        scheme=scheme_sym,
        eta=axis.eta,
        real_axis_mode=axis.mode,
        polarization_backend=axis.polarization_backend,
        phase_convention=convention,
        phase_display=display,
        phase_anchor=anchor,
        omega_measure=measure,
        omega_measure_factor=measure_factor,
        max_abs_high_energy_phase_before_anchor=NaN,
        max_abs_phase_anchor_shift=NaN,
        max_high_energy_tail_span=NaN,
        density_policy=domain.policy,
        noanom_diag_empty...,
        interaction_backend=interaction_meta.backend,
        interaction_pair=interaction_meta.pair,
        interaction_channel=interaction_meta.channel,
        interaction_coupling=interaction_meta.coupling,
        interaction_numerator_factor=interaction_meta.numerator_factor,
        interaction_denominator_factor=interaction_meta.denominator_factor,
        unsafe_bose_count=domain.unsafe_bose_count,
        min_E_minus_mu=domain.min_E_minus_mu,
        bose_x_min=domain.bose_x_min,
        status=domain.status,
        message=domain.message,
        )
    end

    qp = ensure_quark_params_has_A(quark_params, tp)
    K_coeffs = _build_k_coeffs(qp)
    resolved_interaction = _resolve_phase_shift_interaction(meson, K_coeffs, interaction)
    interaction_meta = _phase_shift_interaction_metadata(resolved_interaction)
    kernel_interaction = interaction === nothing ? nothing : resolved_interaction
    q_grid, q_w = gauleg(0.0, qmax, q_nodes)
    omega_grid, omega_w = gauleg(domain.omega_lower, omega_max, omega_nodes)

    q_shell_weighted_sum = 0.0
    q_shell_at_qmax = NaN
    noanom_removed_component_count = 0
    noanom_removed_omega_min = Inf
    noanom_removed_omega_max = -Inf
    noanom_landau_omega_min = Inf
    noanom_landau_omega_max = -Inf
    noanom_applied = false
    max_abs_high_energy_phase_before_anchor = 0.0
    max_abs_phase_anchor_shift = 0.0
    max_high_energy_tail_span = 0.0
    bose_weights = map(omega_grid, omega_w) do ω,w
        g = bose_distribution(Float64(ω), μ, T_fm)
        w * g * (1.0 + g)
    end
    @inbounds for iq in eachindex(q_grid, q_w)
        q = q_grid[iq]
        phases = [
            _propagator_phase(
                meson, ω, q, qp, tp, K_coeffs;
                interaction_spec=kernel_interaction,
                eta=axis.eta,
                real_axis_mode=axis.mode,
                phase_convention=convention,
            ) for ω in omega_grid
        ]
        phase_unwrapped = if anchor === :high_energy_zero
            endpoint_phase = _propagator_phase(
                meson, omega_max, q, qp, tp, K_coeffs;
                interaction_spec=kernel_interaction,
                eta=axis.eta,
                real_axis_mode=axis.mode,
                phase_convention=convention,
            )
            profile = anchor_phase_high_energy(
                vcat(Float64.(omega_grid), omega_max),
                vcat(Float64.(phases), Float64(endpoint_phase));
                target=0.0,
            )
            max_abs_high_energy_phase_before_anchor = max(
                max_abs_high_energy_phase_before_anchor,
                abs(profile.high_energy_phase_before_anchor),
            )
            max_abs_phase_anchor_shift = max(
                max_abs_phase_anchor_shift,
                abs(profile.applied_shift),
            )
            max_high_energy_tail_span = max(max_high_energy_tail_span, profile.tail_span)
            profile.anchored_phase[1:end-1]
        else
            _unwrap_phases(phases)
        end
        effective_phases, noanom_diag = _apply_noanom_policy(
            meson,
            omega_grid,
            phase_unwrapped,
            qp;
            noanom_policy=noanom_policy,
            phase_display=display,
        )
        noanom_applied |= Bool(noanom_diag.noanom_applied)
        noanom_removed_component_count += Int(noanom_diag.noanom_removed_component_count)
        if isfinite(noanom_diag.noanom_removed_omega_min)
            noanom_removed_omega_min = min(noanom_removed_omega_min, noanom_diag.noanom_removed_omega_min)
            noanom_removed_omega_max = max(noanom_removed_omega_max, noanom_diag.noanom_removed_omega_max)
        end
        if isfinite(noanom_diag.noanom_landau_omega_min)
            noanom_landau_omega_min = min(noanom_landau_omega_min, noanom_diag.noanom_landau_omega_min)
            noanom_landau_omega_max = max(noanom_landau_omega_max, noanom_diag.noanom_landau_omega_max)
        end
        omega_val = 0.0
        for iω in eachindex(omega_grid, omega_w, effective_phases)
            omega_val += bose_weights[iω] * _phase_shift_weighted_phase(effective_phases[iω], scheme_sym)
        end
        omega_val *= measure_factor
        q_shell = (q^2 / (2.0 * π^2)) * omega_val
        q_shell_weighted_sum += q_w[iq] * q_shell
        if iq == length(q_grid)
            q_shell_at_qmax = q_shell
        end
    end

    density = (Float64(degeneracy) / T_fm) * q_shell_weighted_sum
    return (
        meson=meson,
        density=density,
        q_integral_estimate=q_shell_weighted_sum,
        omega_shell_at_qmax=q_shell_at_qmax,
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=domain.omega_lower,
        omega_min_effective=domain.omega_lower,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        degeneracy=Int(degeneracy),
        scheme=scheme_sym,
        eta=axis.eta,
        real_axis_mode=axis.mode,
        polarization_backend=axis.polarization_backend,
        phase_convention=convention,
        phase_display=_noanom_policy_symbol(noanom_policy) === :none ? display : :fold_0_pi,
        phase_anchor=anchor,
        omega_measure=measure,
        omega_measure_factor=measure_factor,
        max_abs_high_energy_phase_before_anchor=anchor === :none ? NaN : max_abs_high_energy_phase_before_anchor,
        max_abs_phase_anchor_shift=anchor === :none ? NaN : max_abs_phase_anchor_shift,
        max_high_energy_tail_span=anchor === :none ? NaN : max_high_energy_tail_span,
        density_policy=domain.policy,
        noanom_policy=_noanom_policy_symbol(noanom_policy),
        noanom_applied=noanom_applied,
        noanom_removed_component_count=noanom_removed_component_count,
        noanom_removed_omega_min=noanom_removed_component_count == 0 ? NaN : noanom_removed_omega_min,
        noanom_removed_omega_max=noanom_removed_component_count == 0 ? NaN : noanom_removed_omega_max,
        noanom_landau_omega_min=isfinite(noanom_landau_omega_min) ? noanom_landau_omega_min : NaN,
        noanom_landau_omega_max=isfinite(noanom_landau_omega_max) ? noanom_landau_omega_max : NaN,
        interaction_backend=resolved_interaction.backend,
        interaction_pair=resolved_interaction.pair,
        interaction_channel=resolved_interaction.channel,
        interaction_coupling=resolved_interaction.coupling,
        interaction_numerator_factor=resolved_interaction.numerator_factor,
        interaction_denominator_factor=resolved_interaction.denominator_factor,
        unsafe_bose_count=domain.unsafe_bose_count,
        min_E_minus_mu=domain.min_E_minus_mu,
        bose_x_min=domain.bose_x_min,
        status=domain.status,
        message=domain.message,
    )
end

"""
    phase_shift_meson_density_summary(quark_params, thermo_params; kwargs...) -> NamedTuple

当前最小 Phase-E3 口径下的 `π/K` 聚合通道相移介子数密度总结。
"""
function phase_shift_meson_density_summary(
    quark_params,
    thermo_params;
    pi_channel::Symbol=:pi,
    k_channel::Symbol=:K,
    μ_pi::Float64=0.0,
    μ_K::Float64=0.0,
    d_pi::Integer=meson_degeneracy(:pi),
    d_K::Integer=meson_degeneracy(:K),
    scheme::Symbol=:current,
    qmax::Float64=DEFAULT_PHASE_SHIFT_Q_MAX,
    q_nodes::Int=DEFAULT_PHASE_SHIFT_Q_NODES,
    omega_min::Float64=0.05,
    omega_max::Float64=DEFAULT_PHASE_SHIFT_OMEGA_MAX,
    omega_nodes::Int=DEFAULT_PHASE_SHIFT_OMEGA_NODES,
    eta::Float64=DEFAULT_PHASE_SHIFT_ETA,
    real_axis_mode::Symbol=DEFAULT_PHASE_SHIFT_REAL_AXIS_MODE,
    phase_convention::Symbol=DEFAULT_PHASE_SHIFT_PHASE_CONVENTION,
    phase_display::Symbol=:unwrapped,
    phase_anchor::Symbol=DEFAULT_PHASE_SHIFT_PHASE_ANCHOR,
    omega_measure::Symbol=DEFAULT_PHASE_SHIFT_OMEGA_MEASURE,
    density_policy::Symbol=DEFAULT_PHASE_SHIFT_DENSITY_POLICY,
    bose_x_min::Float64=0.0,
    noanom_policy::Symbol=DEFAULT_PHASE_SHIFT_NOANOM_POLICY,
)
    pi_density = phase_shift_meson_number_density(
        pi_channel, quark_params, thermo_params;
        μ=μ_pi,
        degeneracy=Int(d_pi),
        scheme=scheme,
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_min,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        eta=eta,
        real_axis_mode=real_axis_mode,
        phase_convention=phase_convention,
        phase_display=phase_display,
        phase_anchor=phase_anchor,
        omega_measure=omega_measure,
        density_policy=density_policy,
        bose_x_min=bose_x_min,
        noanom_policy=noanom_policy,
    )
    k_density = phase_shift_meson_number_density(
        k_channel, quark_params, thermo_params;
        μ=μ_K,
        degeneracy=Int(d_K),
        scheme=scheme,
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_min,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        eta=eta,
        real_axis_mode=real_axis_mode,
        phase_convention=phase_convention,
        phase_display=phase_display,
        phase_anchor=phase_anchor,
        omega_measure=omega_measure,
        density_policy=density_policy,
        bose_x_min=bose_x_min,
        noanom_policy=noanom_policy,
    )

    n_pi = Float64(pi_density.density)
    n_K = Float64(k_density.density)
    status = if pi_density.status === :ok && k_density.status === :ok
        :ok
    elseif pi_density.status === :unsafe_bose_domain || k_density.status === :unsafe_bose_domain
        :unsafe_bose_domain
    elseif pi_density.status === :no_bose_safe_support || k_density.status === :no_bose_safe_support
        :no_bose_safe_support
    else
        :non_ok
    end
    message = join(filter(!isempty, (String(pi_density.message), String(k_density.message))), " | ")
    removed_mins = filter(isfinite, (pi_density.noanom_removed_omega_min, k_density.noanom_removed_omega_min))
    removed_maxs = filter(isfinite, (pi_density.noanom_removed_omega_max, k_density.noanom_removed_omega_max))
    landau_mins = filter(isfinite, (pi_density.noanom_landau_omega_min, k_density.noanom_landau_omega_min))
    landau_maxs = filter(isfinite, (pi_density.noanom_landau_omega_max, k_density.noanom_landau_omega_max))
    return (
        T_fm=Float64(thermo_params.T),
        xi=Float64(thermo_params.ξ),
        pi_channel=pi_channel,
        k_channel=k_channel,
        d_pi=Int(d_pi),
        d_K=Int(d_K),
        n_pi=n_pi,
        n_K=n_K,
        kpi_ratio=iszero(n_pi) ? NaN : n_K / n_pi,
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_min,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        eta=pi_density.eta,
        real_axis_mode=pi_density.real_axis_mode,
        polarization_backend=pi_density.polarization_backend,
        phase_convention=pi_density.phase_convention,
        phase_display=pi_density.phase_display,
        phase_anchor=pi_density.phase_anchor,
        omega_measure=pi_density.omega_measure,
        omega_measure_factor=pi_density.omega_measure_factor,
        max_abs_high_energy_phase_before_anchor=max(
            pi_density.max_abs_high_energy_phase_before_anchor,
            k_density.max_abs_high_energy_phase_before_anchor,
        ),
        max_abs_phase_anchor_shift=max(
            pi_density.max_abs_phase_anchor_shift,
            k_density.max_abs_phase_anchor_shift,
        ),
        max_high_energy_tail_span=max(
            pi_density.max_high_energy_tail_span,
            k_density.max_high_energy_tail_span,
        ),
        density_policy=pi_density.density_policy,
        noanom_policy=pi_density.noanom_policy,
        noanom_applied=pi_density.noanom_applied || k_density.noanom_applied,
        noanom_removed_component_count=pi_density.noanom_removed_component_count + k_density.noanom_removed_component_count,
        noanom_removed_omega_min=isempty(removed_mins) ? NaN : minimum(removed_mins),
        noanom_removed_omega_max=isempty(removed_maxs) ? NaN : maximum(removed_maxs),
        noanom_landau_omega_min=isempty(landau_mins) ? NaN : minimum(landau_mins),
        noanom_landau_omega_max=isempty(landau_maxs) ? NaN : maximum(landau_maxs),
        unsafe_bose_count=pi_density.unsafe_bose_count + k_density.unsafe_bose_count,
        min_E_minus_mu=min(pi_density.min_E_minus_mu, k_density.min_E_minus_mu),
        bose_x_min=max(pi_density.bose_x_min, k_density.bose_x_min),
        status=status,
        message=message,
        scheme=_phase_shift_scheme_symbol(scheme),
        pi_density=pi_density,
        k_density=k_density,
    )
end
