@inline function _require_nonnegative(name::AbstractString, value::Real)
    value >= 0.0 && return
    throw(ArgumentError("$(name) must be nonnegative, got $(value)"))
end

@inline function _default_qmax(mass::Float64, T::Float64, μ::Float64)::Float64
    gap = max(mass - μ, 0.0)
    return max(8.0, 20.0 * T + 10.0 * gap, 8.0 * mass + 10.0 * T)
end

"""
    meson_degeneracy(meson; charge_resolved=false) -> Int

返回当前主线下的一般介子简并因子。

- 聚合通道（默认）：`d_π = 3`、`d_K = 4`、`d_σπ = 1`、`d_σK = 4`
- 电荷分辨通道：`d = 1`
"""
@inline function meson_degeneracy(meson::Symbol; charge_resolved::Bool=false)::Int
    if meson === :pi
        return charge_resolved ? 1 : 3
    elseif meson === :K
        return charge_resolved ? 1 : 4
    elseif meson === :sigma_pi
        return 1
    elseif meson === :sigma_K
        return 4
    elseif meson === :pi_plus || meson === :pi_minus || meson === :K_plus || meson === :K_minus
        return 1
    else
        throw(ArgumentError("Unsupported meson $(meson). Use :pi, :pi_plus, :pi_minus, :K, :K_plus, :K_minus, :sigma_pi, or :sigma_K."))
    end
end

raw"""
    bose_distribution(E, μ, T) -> Float64

玻色分布函数：

```math
g(E) = 1 / (\exp((E-\mu)/T) - 1)
```
"""
function bose_distribution(E::Real, μ::Real, T::Real)
    _require_nonnegative("temperature T", T)
    T == 0.0 && return 0.0
    E > μ || throw(ArgumentError("Bose distribution requires E > μ to avoid pole, got E=$(E), μ=$(μ)"))

    exponent = (E - μ) / T
    exponent > 700.0 && return 0.0
    return 1.0 / expm1(exponent)
end

raw"""
    stable_meson_number_density(mass, T; μ=0.0, degeneracy=1,
                                qmax=nothing, num_q_nodes=DEFAULT_MESON_DENSITY_Q_NODES) -> Float64

稳定粒子极限介子数密度：

```math
n_M = d_M \\int_0^\\infty \\frac{dq\\,q^2}{2\\pi^2}
      \\frac{1}{\\exp((E_M-\\mu_M)/T)-1},
\\qquad
E_M = \\sqrt{q^2 + m_M^2}.
```
"""
function stable_meson_number_density(mass::Float64, T::Float64;
                                     μ::Float64=0.0,
                                     degeneracy::Integer=1,
                                     qmax::Union{Nothing,Float64}=nothing,
                                     num_q_nodes::Int=DEFAULT_MESON_DENSITY_Q_NODES)::Float64
    _require_nonnegative("mass", mass)
    _require_nonnegative("temperature T", T)
    degeneracy > 0 || throw(ArgumentError("degeneracy must be positive, got $(degeneracy)"))
    num_q_nodes > 1 || throw(ArgumentError("num_q_nodes must be > 1, got $(num_q_nodes)"))
    mass > μ || throw(ArgumentError("Stable boson density requires mass > μ, got mass=$(mass), μ=$(μ)"))
    T == 0.0 && return 0.0

    q_upper = qmax === nothing ? _default_qmax(mass, T, μ) : Float64(qmax)
    q_upper > 0.0 || throw(ArgumentError("qmax must be positive, got $(q_upper)"))

    nodes, weights = gauleg(0.0, q_upper, num_q_nodes)
    integral = 0.0
    @inbounds for i in eachindex(nodes, weights)
        q = nodes[i]
        E = hypot(q, mass)
        integral += weights[i] * q^2 * bose_distribution(E, μ, T)
    end
    return degeneracy * integral / (2.0 * π^2)
end

"""
    stable_kpi_ratio(m_pi, m_K, T; μ_pi=0.0, μ_K=0.0, d_pi=3, d_K=4, kwargs...) -> Float64

返回稳定粒子极限的 `K/π` 数密度比值。
"""
function stable_kpi_ratio(m_pi::Float64, m_K::Float64, T::Float64;
                          μ_pi::Float64=0.0, μ_K::Float64=0.0,
                          d_pi::Integer=3, d_K::Integer=4,
                          kwargs...)::Float64
    n_pi = stable_meson_number_density(m_pi, T; μ=μ_pi, degeneracy=d_pi, kwargs...)
    n_K = stable_meson_number_density(m_K, T; μ=μ_K, degeneracy=d_K, kwargs...)
    return iszero(n_pi) ? NaN : n_K / n_pi
end

"""
    stable_kpi_scan(temperatures; m_pi, m_K, μ_pi=0.0, μ_K=0.0, d_pi=3, d_K=4, kwargs...)
        -> NamedTuple

对一组温度执行稳定粒子极限 `π/K` 数密度扫描，返回：

- `temperatures`
- `n_pi`
- `n_K`
- `kpi_ratio`
"""
function stable_kpi_scan(temperatures::AbstractVector{<:Real};
                         m_pi::Float64, m_K::Float64,
                         μ_pi::Float64=0.0, μ_K::Float64=0.0,
                         d_pi::Integer=3, d_K::Integer=4,
                         kwargs...)
    Ts = Float64[Float64(T) for T in temperatures]
    n_pi = Vector{Float64}(undef, length(Ts))
    n_K = Vector{Float64}(undef, length(Ts))
    ratios = Vector{Float64}(undef, length(Ts))

    for i in eachindex(Ts)
        Ti = Ts[i]
        n_pi[i] = stable_meson_number_density(m_pi, Ti; μ=μ_pi, degeneracy=d_pi, kwargs...)
        n_K[i] = stable_meson_number_density(m_K, Ti; μ=μ_K, degeneracy=d_K, kwargs...)
        ratios[i] = iszero(n_pi[i]) ? NaN : n_K[i] / n_pi[i]
    end

    return (temperatures=Ts, n_pi=n_pi, n_K=n_K, kpi_ratio=ratios)
end

@inline function _strict_bw_kernel(Δω::Float64, gamma::Float64)::Float64
    half_gamma = gamma / 2.0
    return half_gamma / (Δω^2 + half_gamma^2)
end

@inline function _strict_bw_energy_kernel(ω::Float64, E::Float64, gamma::Float64)::Float64
    half_gamma = gamma / 2.0
    return half_gamma / ((ω - E)^2 + half_gamma^2)
end

function _strict_bw_spectral_window_average(
    E::Float64,
    gamma::Float64,
    T::Float64,
    μ::Float64,
    omega_min::Float64,
    omega_max::Float64,
    omega_nodes::Int,
)::Float64
    half_gamma = gamma / 2.0
    θ_min = atan((omega_min - E) / half_gamma)
    θ_max = atan((omega_max - E) / half_gamma)
    θ_max > θ_min || return 0.0

    θ_grid, θ_w = gauleg(θ_min, θ_max, omega_nodes)
    integral = 0.0
    @inbounds for iθ in eachindex(θ_grid, θ_w)
        ω = E + half_gamma * tan(θ_grid[iθ])
        integral += θ_w[iθ] * bose_distribution(ω, μ, T)
    end
    return integral / π
end

raw"""
    strict_bw_meson_number_density(mass, gamma, T; μ=0.0, degeneracy=1,
                                   qmax=DEFAULT_PHASE_SHIFT_Q_MAX,
                                   q_nodes=DEFAULT_PHASE_SHIFT_Q_NODES,
                                   omega_min=DEFAULT_PHASE_SHIFT_OMEGA_MIN,
                                   omega_max=DEFAULT_PHASE_SHIFT_OMEGA_MAX,
                                   omega_nodes=DEFAULT_PHASE_SHIFT_OMEGA_NODES,
                                   gamma_zero_tol=1e-12) -> NamedTuple

reduced strict BW 单通道介子数密度：

```math
n_M^{BW,red}(T)
= d_M \int_0^\infty \frac{dq\,q^2}{2\pi^2}
\int_{\omega_{\min}}^{\omega_{\max}} d\omega\,
g(\omega)
\frac{\Gamma_M}
{2\pi\left[(\omega-\sqrt{q^2+m_M^2})^2+\Gamma_M^2/4\right]}.
```

这里采用当前 Stage-1 reduced strict BW 口径：

- `E_M(q)=sqrt(q^2+m_M^2)`
- `Γ_M(q)=Γ_M`
- 内层直接在 `ω` 上积分，而不是只保留 `ω >= E_M(q)` 的右半边变量
- `omega_min` 必须位于 Bose pole 之上；生产扫描默认复用 phase-shift 的安全下界
- 实现上使用 `θ = atan(2(ω-E_M(q))/Γ_M)` 的等价变量变换，避免小宽度下
  固定 `ω` 节点欠采样 Lorentzian 峰；有限窗口谱权不做逐 `q` 归一化
"""
function strict_bw_meson_number_density(
    mass::Float64,
    gamma::Float64,
    T::Float64;
    μ::Float64=0.0,
    degeneracy::Integer=1,
    qmax::Float64=DEFAULT_PHASE_SHIFT_Q_MAX,
    q_nodes::Int=DEFAULT_PHASE_SHIFT_Q_NODES,
    omega_min::Float64=DEFAULT_PHASE_SHIFT_OMEGA_MIN,
    omega_max::Float64=DEFAULT_PHASE_SHIFT_OMEGA_MAX,
    omega_nodes::Int=DEFAULT_PHASE_SHIFT_OMEGA_NODES,
    gamma_zero_tol::Float64=1e-12,
)
    _require_nonnegative("mass", mass)
    _require_nonnegative("gamma", gamma)
    _require_nonnegative("temperature T", T)
    degeneracy > 0 || throw(ArgumentError("degeneracy must be positive, got $(degeneracy)"))
    _require_positive_node_count("q_nodes", q_nodes)
    _require_positive_node_count("omega_nodes", omega_nodes)
    qmax > 0.0 || throw(ArgumentError("qmax must be positive, got $(qmax)"))
    omega_min >= 0.0 || throw(ArgumentError("omega_min must be nonnegative, got $(omega_min)"))
    omega_max > omega_min || throw(ArgumentError("omega_max must exceed omega_min, got omega_min=$(omega_min), omega_max=$(omega_max)"))
    gamma_zero_tol >= 0.0 || throw(ArgumentError("gamma_zero_tol must be nonnegative, got $(gamma_zero_tol)"))
    mass > μ || throw(ArgumentError("strict BW helper requires mass > μ, got mass=$(mass), μ=$(μ)"))
    omega_min > μ || throw(ArgumentError("strict BW omega_min must exceed μ to avoid Bose pole, got omega_min=$(omega_min), μ=$(μ)"))

    T == 0.0 && return (
        density=0.0,
        q_integral_estimate=0.0,
        omega_shell_at_qmax=0.0,
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_min,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        degeneracy=Int(degeneracy),
        gamma=gamma,
        mass=mass,
        mode=:strict_bw_reduced_spectral_window,
        omega_measure=STRICT_SINGLE_CHARGE_OMEGA_MEASURE,
        omega_measure_factor=bu_omega_measure_factor(STRICT_SINGLE_CHARGE_OMEGA_MEASURE),
    )

    if gamma <= gamma_zero_tol
        density = stable_meson_number_density(
            mass,
            T;
            μ=μ,
            degeneracy=degeneracy,
            qmax=qmax,
            num_q_nodes=q_nodes,
        )
        return (
            density=density,
            q_integral_estimate=density / Float64(degeneracy),
            omega_shell_at_qmax=0.0,
            qmax=qmax,
            q_nodes=q_nodes,
            omega_min=omega_min,
            omega_max=omega_max,
            omega_nodes=omega_nodes,
            degeneracy=Int(degeneracy),
            gamma=gamma,
            mass=mass,
            mode=:stable_limit,
            omega_measure=STRICT_SINGLE_CHARGE_OMEGA_MEASURE,
            omega_measure_factor=bu_omega_measure_factor(STRICT_SINGLE_CHARGE_OMEGA_MEASURE),
        )
    end

    q_grid, q_w = gauleg(0.0, qmax, q_nodes)
    q_shell_weighted_sum = 0.0
    q_shell_at_qmax = NaN
    @inbounds for iq in eachindex(q_grid, q_w)
        q = q_grid[iq]
        E = hypot(q, mass)
        omega_val = _strict_bw_spectral_window_average(E, gamma, T, μ, omega_min, omega_max, omega_nodes)
        q_shell = (q^2 / (2.0 * π^2)) * omega_val
        q_shell_weighted_sum += q_w[iq] * q_shell
        if iq == length(q_grid)
            q_shell_at_qmax = q_shell
        end
    end

    return (
        density=Float64(degeneracy) * q_shell_weighted_sum,
        q_integral_estimate=q_shell_weighted_sum,
        omega_shell_at_qmax=q_shell_at_qmax,
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_min,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        degeneracy=Int(degeneracy),
        gamma=gamma,
        mass=mass,
        mode=:strict_bw_reduced_spectral_window,
        omega_measure=STRICT_SINGLE_CHARGE_OMEGA_MEASURE,
        omega_measure_factor=bu_omega_measure_factor(STRICT_SINGLE_CHARGE_OMEGA_MEASURE),
    )
end

"""
    strict_bw_meson_density_summary(pi_mass, pi_gamma, k_mass, k_gamma, T; kwargs...) -> NamedTuple

聚合 `π/K` reduced strict BW 数密度摘要。
"""
function strict_bw_meson_density_summary(
    pi_mass::Float64,
    pi_gamma::Float64,
    k_mass::Float64,
    k_gamma::Float64,
    T::Float64;
    μ_pi::Float64=0.0,
    μ_K::Float64=0.0,
    d_pi::Integer=meson_degeneracy(:pi),
    d_K::Integer=meson_degeneracy(:K),
    qmax::Float64=DEFAULT_PHASE_SHIFT_Q_MAX,
    q_nodes::Int=DEFAULT_PHASE_SHIFT_Q_NODES,
    omega_min::Float64=DEFAULT_PHASE_SHIFT_OMEGA_MIN,
    omega_max::Float64=DEFAULT_PHASE_SHIFT_OMEGA_MAX,
    omega_nodes::Int=DEFAULT_PHASE_SHIFT_OMEGA_NODES,
    gamma_zero_tol::Float64=1e-12,
)
    pi_density = strict_bw_meson_number_density(
        pi_mass,
        pi_gamma,
        T;
        μ=μ_pi,
        degeneracy=Int(d_pi),
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_min,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        gamma_zero_tol=gamma_zero_tol,
    )
    k_density = strict_bw_meson_number_density(
        k_mass,
        k_gamma,
        T;
        μ=μ_K,
        degeneracy=Int(d_K),
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_min,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        gamma_zero_tol=gamma_zero_tol,
    )

    return (
        n_pi=pi_density.density,
        n_K=k_density.density,
        kpi_ratio=iszero(pi_density.density) ? NaN : k_density.density / pi_density.density,
        pi_density=pi_density,
        k_density=k_density,
        qmax=qmax,
        q_nodes=q_nodes,
        omega_min=omega_min,
        omega_max=omega_max,
        omega_nodes=omega_nodes,
        gamma_zero_tol=gamma_zero_tol,
    )
end
