function phase_shift_point_diagnostic(
    meson::Symbol,
    ω::Float64,
    q::Float64,
    quark_params,
    thermo_params;
    scheme::Symbol=:current,
    eta::Float64=DEFAULT_PHASE_SHIFT_ETA,
    real_axis_mode::Symbol=DEFAULT_PHASE_SHIFT_REAL_AXIS_MODE,
    phase_convention::Symbol=DEFAULT_PHASE_SHIFT_PHASE_CONVENTION,
    fd_step::Float64=1e-5,
)
    fd_step > 0.0 || throw(ArgumentError("fd_step must be positive, got $(fd_step)"))
    qp = ensure_quark_params_has_A(quark_params, thermo_params)
    tp = thermo_params
    K_coeffs = _build_k_coeffs(qp)
    scheme_sym = _phase_shift_scheme_symbol(scheme)
    axis = _resolve_real_axis_config(real_axis_mode, eta)
    convention = _phase_convention_symbol(phase_convention)

    re0, im0 = _propagator_components(meson, ω, q, qp, tp, K_coeffs; eta=axis.eta, real_axis_mode=axis.mode)
    phase0 = _propagator_phase(
        meson, ω, q, qp, tp, K_coeffs;
        eta=axis.eta,
        real_axis_mode=axis.mode,
        phase_convention=convention,
    )
    weighted0 = _phase_shift_weighted_phase(phase0, scheme_sym)

    re_fun(x) = first(_propagator_components(meson, x, q, qp, tp, K_coeffs; eta=axis.eta, real_axis_mode=axis.mode))
    im_fun(x) = last(_propagator_components(meson, x, q, qp, tp, K_coeffs; eta=axis.eta, real_axis_mode=axis.mode))
    phase_fun(x) = _propagator_phase(
        meson, x, q, qp, tp, K_coeffs;
        eta=axis.eta,
        real_axis_mode=axis.mode,
        phase_convention=convention,
    )
    weighted_fun(x) = _phase_shift_weighted_phase(phase_fun(x), scheme_sym)

    dre = ForwardDiff.derivative(re_fun, ω)
    dim = ForwardDiff.derivative(im_fun, ω)
    dphase_ad = ForwardDiff.derivative(phase_fun, ω)
    dphase_formula = _phase_derivative_from_components(re0, im0, dre, dim)
    dweighted_ad = ForwardDiff.derivative(weighted_fun, ω)

    dre_fd = (re_fun(ω + fd_step) - re_fun(ω - fd_step)) / (2fd_step)
    dim_fd = (im_fun(ω + fd_step) - im_fun(ω - fd_step)) / (2fd_step)
    dphase_fd = _phase_derivative_from_components(re0, im0, dre_fd, dim_fd)
    dphase_raw_fd = (phase_fun(ω + fd_step) - phase_fun(ω - fd_step)) / (2fd_step)
    dweighted_fd = (weighted_fun(ω + fd_step) - weighted_fun(ω - fd_step)) / (2fd_step)

    return (
        meson=meson,
        omega=ω,
        q=q,
        xi=Float64(tp.ξ),
        temperature=Float64(tp.T),
        eta=axis.eta,
        real_axis_mode=axis.mode,
        polarization_backend=axis.polarization_backend,
        phase_convention=convention,
        fd_step=fd_step,
        scheme=scheme_sym,
        reD=Float64(re0),
        imD=Float64(im0),
        phase=Float64(phase0),
        weighted_phase=Float64(weighted0),
        dReD_domega=Float64(dre),
        dImD_domega=Float64(dim),
        dReD_fd=Float64(dre_fd),
        dImD_fd=Float64(dim_fd),
        dphase_ad=Float64(dphase_ad),
        dphase_formula=Float64(dphase_formula),
        dphase_fd=Float64(dphase_fd),
        dphase_raw_fd=Float64(dphase_raw_fd),
        dphase_abs_diff=abs(Float64(dphase_ad) - Float64(dphase_fd)),
        dphase_formula_abs_diff=abs(Float64(dphase_formula) - Float64(dphase_ad)),
        dphase_raw_fd_abs_diff=abs(Float64(dphase_ad) - Float64(dphase_raw_fd)),
        dweighted_ad=Float64(dweighted_ad),
        dweighted_fd=Float64(dweighted_fd),
        dweighted_abs_diff=abs(Float64(dweighted_ad) - Float64(dweighted_fd)),
    )
end

function phase_shift_meson_number_density_derivative_reference(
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
    omega_measure::Symbol=DEFAULT_PHASE_SHIFT_OMEGA_MEASURE,
)
    degeneracy > 0 || throw(ArgumentError("degeneracy must be positive, got $(degeneracy)"))
    _require_positive_node_count("q_nodes", q_nodes)
    _require_positive_node_count("omega_nodes", omega_nodes)
    qmax > 0.0 || throw(ArgumentError("qmax must be positive, got $(qmax)"))
    omega_lower = _phase_shift_omega_lower_bound(omega_min, μ)
    omega_max > omega_lower || throw(ArgumentError("omega_max must exceed effective omega_min=$(omega_lower)"))
    scheme_sym = _phase_shift_scheme_symbol(scheme)
    axis = _resolve_real_axis_config(real_axis_mode, eta)
    measure = bu_omega_measure(omega_measure)
    measure_factor = bu_omega_measure_factor(measure)

    tp = thermo_params
    _require_nonnegative("temperature T", Float64(tp.T))
    _require_phase_shift_isotropic_xi(Float64(tp.ξ))
    Float64(tp.T) > 0.0 || return (
        meson=meson,
        density=0.0,
        q_integral_estimate=0.0,
        omega_shell_at_qmax=0.0,
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_min,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        degeneracy=Int(degeneracy),
        scheme=scheme_sym,
        eta=axis.eta,
        real_axis_mode=axis.mode,
        polarization_backend=axis.polarization_backend,
        omega_measure=measure,
        omega_measure_factor=measure_factor,
        derivative_backend=:forwarddiff,
        max_formula_abs_diff=0.0,
    )

    qp = ensure_quark_params_has_A(quark_params, tp)
    K_coeffs = _build_k_coeffs(qp)
    q_grid, q_w = gauleg(0.0, qmax, q_nodes)
    omega_grid, omega_w = gauleg(omega_lower, omega_max, omega_nodes)

    function q_shell_from_q(q::Float64)
        omega_val = 0.0
        for iω in eachindex(omega_grid, omega_w)
            ω = Float64(omega_grid[iω])
            gω = bose_distribution(ω, μ, Float64(tp.T))
            re0, im0 = _propagator_components(meson, ω, q, qp, tp, K_coeffs; eta=axis.eta, real_axis_mode=axis.mode)
            phase0 = atan(im0, re0)
            weight_factor = _phase_shift_weight_derivative_factor(phase0, scheme_sym)

            re_fun(x) = first(_propagator_components(meson, x, q, qp, tp, K_coeffs; eta=axis.eta, real_axis_mode=axis.mode))
            im_fun(x) = last(_propagator_components(meson, x, q, qp, tp, K_coeffs; eta=axis.eta, real_axis_mode=axis.mode))
            weighted_fun(x) = _phase_shift_weighted_phase(
                _propagator_phase(
                    meson, x, q, qp, tp, K_coeffs;
                    eta=axis.eta,
                    real_axis_mode=axis.mode,
                    phase_convention=DEFAULT_PHASE_SHIFT_PHASE_CONVENTION,
                ),
                scheme_sym,
            )

            dre = ForwardDiff.derivative(re_fun, ω)
            dim = ForwardDiff.derivative(im_fun, ω)
            dphase_formula = _phase_derivative_from_components(re0, im0, dre, dim)
            dweighted_formula = weight_factor * dphase_formula
            dweighted_ad = ForwardDiff.derivative(weighted_fun, ω)
            max_formula_abs_diff = max(max_formula_abs_diff, abs(Float64(dweighted_ad) - Float64(dweighted_formula)))

            omega_val += omega_w[iω] * gω * dweighted_ad
        end
        omega_val *= measure_factor
        return (q^2 / (2.0 * π^2)) * omega_val
    end

    q_shell_weighted_sum = 0.0
    q_shell_at_qmax = 0.0
    max_formula_abs_diff = 0.0
    @inbounds for iq in eachindex(q_grid, q_w)
        q = q_grid[iq]
        q_shell = q_shell_from_q(q)
        q_shell_weighted_sum += q_w[iq] * q_shell
    end
    q_shell_at_qmax = q_shell_from_q(qmax)

    density = Float64(degeneracy) * q_shell_weighted_sum
    return (
        meson=meson,
        density=density,
        q_integral_estimate=q_shell_weighted_sum,
        omega_shell_at_qmax=q_shell_at_qmax,
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_lower,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        eta=axis.eta,
        real_axis_mode=axis.mode,
        polarization_backend=axis.polarization_backend,
        omega_measure=measure,
        omega_measure_factor=measure_factor,
        degeneracy=Int(degeneracy),
        scheme=scheme_sym,
        derivative_backend=:forwarddiff,
        max_formula_abs_diff=max_formula_abs_diff,
    )
end

function phase_shift_meson_density_derivative_reference_summary(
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
    omega_measure::Symbol=DEFAULT_PHASE_SHIFT_OMEGA_MEASURE,
)
    pi_density = phase_shift_meson_number_density_derivative_reference(
        pi_channel, quark_params, thermo_params;
        μ=μ_pi,
        degeneracy=Int(d_pi), scheme=scheme, qmax=qmax, q_nodes=q_nodes,
        omega_min=omega_min, omega_max=omega_max, omega_nodes=omega_nodes,
        eta=eta, real_axis_mode=real_axis_mode, omega_measure=omega_measure,
    )
    k_density = phase_shift_meson_number_density_derivative_reference(
        k_channel, quark_params, thermo_params;
        μ=μ_K,
        degeneracy=Int(d_K), scheme=scheme, qmax=qmax, q_nodes=q_nodes,
        omega_min=omega_min, omega_max=omega_max, omega_nodes=omega_nodes,
        eta=eta, real_axis_mode=real_axis_mode, omega_measure=omega_measure,
    )
    n_pi = Float64(pi_density.density)
    n_K = Float64(k_density.density)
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
        omega_measure=pi_density.omega_measure,
        omega_measure_factor=pi_density.omega_measure_factor,
        scheme=_phase_shift_scheme_symbol(scheme),
        derivative_backend=:forwarddiff,
        max_formula_abs_diff=max(pi_density.max_formula_abs_diff, k_density.max_formula_abs_diff),
        pi_density=pi_density,
        k_density=k_density,
    )
end
