"""
    Conditions

PNJL 求解器条件函数定义。

## 核心思想
将能隙方程的条件定义与求解器分离，支持多种约束模式。

## 主要函数
- `gap_conditions`: 核心能隙方程（5维，所有模式共用）
- `build_conditions`: 根据模式构建完整条件函数
- `build_residual!`: 构建 NLsolve 兼容的残差函数
"""
module Conditions

using StaticArrays
using ForwardDiff
import ..Models

# 从 Models 域导入
using ..Models: ConstraintMode, FixedMu, FixedRho, FixedAsymmetricRho, FixedMuBConservedCharges, FixedEntropy, FixedSigma
using ..Models: conserved_densities_from_flavor
using ..Models: ModelStateSchema, state_dim, state_var_dim, mu_var_dim, schema_for_model, state_view, mu_view
const cached_nodes = Models.cached_nodes
using Main.Constants_PNJL: ρ0_inv_fm3
const ρ0 = ρ0_inv_fm3

using ..Models: AbstractQCDModel, AbstractPNJLModel, PNJLModel, PNJLMagneticModel, RPNJLModel
using ..Models: model_pressure, model_rho, model_thermo, calculate_mass_vec
using ..Models: AbstractNJLModel, NJL2Model, gap_residual

export gap_conditions, gap_core_residual!, build_conditions, build_residual!
export GapParams
export explicit_residual, explicit_residual!

@inline _model_kind_symbol(::AbstractPNJLModel) = :PNJL
@inline _model_kind_symbol(::PNJLModel) = :PNJL
@inline _model_kind_symbol(::PNJLMagneticModel) = :PNJL
@inline _model_kind_symbol(::RPNJLModel) = :RPNJL
@inline _model_kind_symbol(::AbstractNJLModel) = :NJL
@inline _model_kind_symbol(::NJL2Model) = :NJL2
@inline _model_kind_symbol(::AbstractQCDModel) = :PNJL

@inline function _get_model(model_kind::Symbol)
    if model_kind === :PNJL || model_kind === :RPNJL || model_kind === :NJL || model_kind === :NJL2
        return Models.get_cached_model(model_kind)
    end
    error("Unsupported model kind in Conditions: $(model_kind)")
end

# ============================================================================
# 参数结构
# ============================================================================

"""
    GapParams

能隙方程求解所需的参数集合。

# 字段
- `T_fm`: 温度 (fm⁻¹)
- `thermal_nodes`: 积分节点
- `xi`: 各向异性参数
"""
struct GapParams{TT, TN, TX}
    T_fm::TT
    thermal_nodes::TN
    xi::TX

    p_num::Int
    t_num::Int
    model_kind::Symbol
    thermo_quadrature_policy::Symbol
    thermo_quadrature_rtol::Float64
    thermo_quadrature_atol::Float64
    thermo_quadrature_maxevals::Int
end

@inline function _thermo_quadrature_kwargs(params::GapParams)
    return (
        thermo_quadrature_policy=params.thermo_quadrature_policy,
        thermo_quadrature_rtol=params.thermo_quadrature_rtol,
        thermo_quadrature_atol=params.thermo_quadrature_atol,
        thermo_quadrature_maxevals=params.thermo_quadrature_maxevals,
    )
end

@inline function GapParams(T_fm, params::GapParams)
    return GapParams(
        T_fm,
        params.thermal_nodes,
        params.xi;
        p_num=params.p_num,
        t_num=params.t_num,
        model_kind=params.model_kind,
        _thermo_quadrature_kwargs(params)...,
    )
end

struct GapPressureFn{TMODEL, TMU, TPARAMS}
    model::TMODEL
    mu_vec::TMU
    params::TPARAMS
end

@inline function (f::GapPressureFn)(y)
    eltp = typeof(y[1])
    y_s = SVector{5, eltp}(Tuple(y))
    params = f.params
    return model_pressure(
        f.model,
        y_s,
        f.mu_vec,
        params.T_fm;
        p_num=params.p_num,
        t_num=params.t_num,
        xi=params.xi,
        _thermo_quadrature_kwargs(params)...,
    )
end

@inline function _gap_gradient(
    model::AbstractQCDModel,
    x_state::SVector{5, TF},
    mu_vec::AbstractVector{TM},
    params::GapParams,
) where {TF, TM}
    kw = _thermo_quadrature_kwargs(params)
    if Models._use_pnjl_moments(model, x_state, mu_vec, params.T_fm, params.xi, kw)
        return Models._pnjl_moments(model, x_state, mu_vec, params.T_fm,
            params.xi, params.p_num, params.t_num, Val(false), kw).gap
    end
    grad = ForwardDiff.gradient(GapPressureFn(model, mu_vec, params), x_state)
    grad_type = typeof(grad[1])
    return SVector{5, grad_type}(Tuple(grad))
end

@inline function GapParams(
    T_fm::TT,
    thermal_nodes::TN,
    xi::TX;
    p_num::Int=size(thermal_nodes[1], 1),
    t_num::Int=size(thermal_nodes[1], 2),
    model_kind::Symbol=:PNJL,
    thermo_quadrature_policy::Symbol=:tensor_gauss,
    thermo_quadrature_rtol::Float64=1e-8,
    thermo_quadrature_atol::Float64=1e-10,
    thermo_quadrature_maxevals::Int=10^7,
) where {TT, TN, TX}
    if model_kind === :PNJL
        T_value = Models.PNJLIntegrals._primal_float(T_fm)
        isfinite(T_value) && T_value > 0.0 || throw(ArgumentError(
            "PNJL five-field gap residual requires finite T_fm > 0; use Models.solve_gap for the reduced T=0 chiral system",
        ))
    end
    policy = Models.PNJLIntegrals.validate_thermal_quadrature_policy(thermo_quadrature_policy)
    if policy !== :tensor_gauss && model_kind !== :PNJL
        throw(ArgumentError(
            "thermo_quadrature_policy=$policy is supported only for the scalar PNJL phase thermodynamics path; got model_kind=$(model_kind)",
        ))
    end
    Models.PNJLIntegrals.validate_thermal_quadrature_controls(
        thermo_quadrature_rtol,
        thermo_quadrature_atol,
        thermo_quadrature_maxevals,
    )
    return GapParams(
        T_fm,
        thermal_nodes,
        xi,
        p_num,
        t_num,
        model_kind,
        policy,
        thermo_quadrature_rtol,
        thermo_quadrature_atol,
        thermo_quadrature_maxevals,
    )
end

@inline function _safe_density_ratio(num, den; eps::Float64=1e-12)
    abs(den) >= eps && return num / den
    den_safe = den >= 0 ? eps : -eps
    return num / den_safe
end

# ============================================================================
# 核心能隙条件（所有模式共用）
# ============================================================================

"""
    gap_conditions(x_state, mu_vec, params) -> SVector{5}

计算 5 个能隙方程的残差：∂Ω/∂φ_u, ∂Ω/∂φ_d, ∂Ω/∂φ_s, ∂Ω/∂Φ, ∂Ω/∂Φ̄

这是所有求解模式的核心，通过对压强求梯度实现。

# 参数
- `x_state`: 状态向量 [φ_u, φ_d, φ_s, Φ, Φ̄]
- `mu_vec`: 化学势向量 [μ_u, μ_d, μ_s]
- `params`: GapParams 参数结构

# 返回
- SVector{5}: 能隙方程残差（平衡态时为零）
"""
function gap_conditions(x_state::SVector{5, TF}, mu_vec::AbstractVector{TM}, params::GapParams) where {TF, TM}
    model = _get_model(params.model_kind)
    return _gap_gradient(model, x_state, mu_vec, params)
end

@inline function _gap_conditions_with_model(
    model::AbstractQCDModel,
    x_state::SVector{5, TF},
    mu_vec::AbstractVector{TM},
    params::GapParams,
) where {TF, TM}
    return _gap_gradient(model, x_state, mu_vec, params)
end

@inline function gap_core_residual!(F::AbstractVector, x_state::SVector{5, TF}, mu_vec::AbstractVector{TM}, params::GapParams) where {TF, TM}
    length(F) == 5 || throw(ArgumentError("gap_core_residual! expects output length 5, got $(length(F))"))
    core = gap_conditions(x_state, mu_vec, params)
    @inbounds for i in 1:5
        F[i] = core[i]
    end
    return F
end

@inline function gap_core_residual!(
    F::AbstractVector,
    model::AbstractQCDModel,
    x_state::AbstractVector,
    mu_vec::AbstractVector,
    params::GapParams,
)
    length(mu_vec) == 3 || throw(ArgumentError("gap_core_residual! expects mu_vec length 3, got $(length(mu_vec))"))

    nx = length(x_state)
    length(F) == nx || throw(ArgumentError("gap_core_residual! expects output length $nx, got $(length(F))"))

    if nx == 5
        Tx = typeof(x_state[1])
        x5 = SVector{5, Tx}(x_state[1], x_state[2], x_state[3], x_state[4], x_state[5])
        core = _gap_conditions_with_model(model, x5, mu_vec, params)
        @inbounds for i in 1:5
            F[i] = core[i]
        end
        return F
    elseif nx == 2 || nx == 3
        residual = gap_residual(
            model,
            x_state,
            params.T_fm,
            mu_vec;
            p_num=params.p_num,
            t_num=params.t_num,
            xi=params.xi,
            _thermo_quadrature_kwargs(params)...,
        )
        @inbounds for i in 1:nx
            F[i] = residual[i]
        end
        return F
    end

    throw(ArgumentError("gap_core_residual! only supports state_dim in (2,3,5), got $nx"))
end

@inline function gap_core_residual!(F::AbstractVector, x_state::AbstractVector, mu_vec::AbstractVector, params::GapParams)
    return gap_core_residual!(F, _get_model(params.model_kind), x_state, mu_vec, params)
end

# ============================================================================
# 模式特定条件构建
# ============================================================================

"""
    build_conditions(mode::FixedMu, params::GapParams) -> Function

构建固定化学势模式的条件函数。

返回函数签名：(θ, x) -> residual
- θ = [T, μ]（参数）
- x = [φ_u, φ_d, φ_s, Φ, Φ̄]（状态变量）
"""
function build_conditions(::FixedMu, params::GapParams)
    schema = schema_for_model(params.model_kind)
    return (θ, x) -> begin
        T_fm = θ[1]
        μ_fm = θ[2]
        length(x) == state_dim(schema) || throw(ArgumentError("FixedMu expects x length $(state_dim(schema)), got $(length(x))"))
        mu_vec = SVector{3}(μ_fm, μ_fm, μ_fm)
        x_state = SVector{5}(Tuple(state_view(schema, x)))
        local_params = GapParams(T_fm, params)
        return Vector(gap_conditions(x_state, mu_vec, local_params))
    end
end

@inline function _extract_state_mu(schema::ModelStateSchema, x::AbstractVector; mu_dim::Int=3)
    state_slice = state_view(schema, x)
    mu_slice = mu_view(schema, x; mu_dim=mu_dim)
    return state_slice, mu_slice
end

@inline function _validate_schema_mode_dims(mode::ConstraintMode, schema::ModelStateSchema, mu_dim::Int)
    expected_state_dim = state_var_dim(mode)
    schema_state_dim = state_dim(schema)
    schema_state_dim == expected_state_dim || throw(ArgumentError("schema state_dim mismatch for $(typeof(mode)): expected $expected_state_dim, got $schema_state_dim"))

    expected_mu_dim = mu_var_dim(mode)
    mu_dim == expected_mu_dim || throw(ArgumentError("schema mu_dim mismatch for $(typeof(mode)): expected $expected_mu_dim, got $mu_dim"))
    return nothing
end

const JointMode = Union{FixedRho,FixedAsymmetricRho,FixedMuBConservedCharges,FixedEntropy,FixedSigma}

@inline function _joint_tail(mode::FixedAsymmetricRho, mu, rho, entropy)
    return SVector(sum(rho)/(3ρ0)-mode.rho_target,
        _safe_density_ratio(rho[1],rho[2])-mode.ud_ratio_target, rho[3]-mode.s_target)
end

@inline function _joint_tail(mode::FixedMuBConservedCharges, mu, rho, entropy)
    c = conserved_densities_from_flavor(rho)
    return SVector(mu[1]+2mu[2]-mode.muB_fm,
        (c.rho_Q-mode.charge_to_baryon_ratio*c.rho_B)/ρ0,
        (c.rho_S-mode.strangeness_density_target)/ρ0)
end

@inline function _joint_tail(mode::Union{FixedRho,FixedEntropy,FixedSigma}, mu, rho, entropy)
    constraint = if mode isa FixedRho
        sum(rho)/(3ρ0) - mode.rho_target
    elseif mode isa FixedEntropy
        entropy - mode.s_target
    else
        nB = sum(rho)/3
        (nB > 1e-12 ? entropy/nB : zero(entropy)) - mode.sigma_target
    end
    return SVector(mu[1]-mu[2], mu[2]-mu[3], constraint)
end

# All three adapters (schema, explicit differentiation and NLsolve) must
# use the same pressure derivatives and the same three constraint rows.
function _joint_conditions(model, mode::JointMode, x, mu, params, trial=nothing)
    kw = _thermo_quadrature_kwargs(params)
    T, xi = params.T_fm, params.xi
    need_entropy = mode isa Union{FixedEntropy,FixedSigma}
    if Models._use_pnjl_moments(model, x, mu, T, xi, kw)
        m = Models._pnjl_moments(model, x, mu, T, xi, params.p_num, params.t_num,
            Val(need_entropy), kw, trial)
        return vcat(m.gap, _joint_tail(mode, mu, m.rho, m.entropy))
    end
    gap = _gap_gradient(model, x, mu, params)
    options = (; p_num=params.p_num, t_num=params.t_num, xi, kw...)
    if need_entropy
        _, rho_norm, entropy, _ = model_thermo(model, x, mu, T; options...)
        # Only the total density enters the specific entropy.
        rho = SVector(3ρ0*rho_norm)
    else
        rho = model_rho(model, x, mu, T; options...)
        entropy = nothing
    end
    return vcat(gap, _joint_tail(mode, mu, rho, entropy))
end

"""Build an eight-variable joint condition function with the selected schema."""
function build_conditions(mode::JointMode, params::GapParams,
                          schema::ModelStateSchema=schema_for_model(params.model_kind);
                          mu_dim::Int=mu_var_dim(mode))
    return (theta, x) -> begin
        _validate_schema_mode_dims(mode, schema, mu_dim)
        state, mu = _extract_state_mu(schema, x; mu_dim)
        return Vector(_joint_conditions(_get_model(params.model_kind), mode,
            SVector{5}(state), SVector{3}(mu), GapParams(theta[1], params)))
    end
end

@inline function _joint_residual!(F, x, model, mode, params)
    state = SVector(x[1],x[2],x[3],x[4],x[5])
    mu = SVector(x[6],x[7],x[8])
    copyto!(F, _joint_conditions(model, mode, state, mu, params))
    return nothing
end

function _joint_solver_residual(mode::JointMode, params, model)
    trial = Models._trial_rule(model, params.T_fm, params.xi, params.p_num, params.t_num,
        params.thermo_quadrature_policy)
    trial === nothing && return build_residual!(mode, params, model)
    return (F,x) -> begin
        state = SVector(x[1],x[2],x[3],x[4],x[5])
        mu = SVector(x[6],x[7],x[8])
        r = _joint_conditions(model, mode, state, mu, params, trial)
        copyto!(F, Models._requires_tensor(r) ? _joint_conditions(model, mode, state, mu, params) : r)
        return nothing
    end
end

"""Build the in-place NLsolve residual, keeping the supplied model parameters."""
function build_residual!(mode::JointMode, params::GapParams, model=_get_model(params.model_kind))
    return (F,x) -> _joint_residual!(F, x, model, mode, params)
end

"""
    build_residual!(mode::FixedMu, mu_vec, params::GapParams) -> Function

构建 NLsolve 兼容的残差函数（固定化学势模式）。

返回函数签名：(F, x) -> nothing（原地修改 F）
"""
function build_residual!(::FixedMu, mu_vec::SVector{3}, params::GapParams, model=_get_model(params.model_kind))
    return (F, x) -> begin
        eltp = typeof(x[1])
        x_state = SVector{5, eltp}(Tuple(x))
        gap_core_residual!(F, model, x_state, mu_vec, params)
        return nothing
    end
end

function build_residual!(model::AbstractQCDModel, mode::FixedMu, T_fm::Real, μ_fm::Real;
    xi::Real=0.0,
    p_num::Int=24,
    t_num::Int=8,
)
    thermal_nodes = cached_nodes(p_num, t_num; p_max_inv_fm=Models.thermal_p_max_inv_fm(model))
    params = GapParams(Float64(T_fm), thermal_nodes, Float64(xi);
        p_num=p_num,
        t_num=t_num,
        model_kind=_model_kind_symbol(model),
        thermo_quadrature_policy=Models._default_finite_policy(model),
    )
    mu_vec = SVector{3}(Float64(μ_fm), Float64(μ_fm), Float64(μ_fm))
    return build_residual!(mode, mu_vec, params, model)
end

function build_residual!(model::AbstractQCDModel, mode::Union{FixedRho, FixedAsymmetricRho, FixedMuBConservedCharges, FixedEntropy, FixedSigma}, T_fm::Real;
    xi::Real=0.0,
    p_num::Int=24,
    t_num::Int=8,
)
    thermal_nodes = cached_nodes(p_num, t_num; p_max_inv_fm=Models.thermal_p_max_inv_fm(model))
    params = GapParams(Float64(T_fm), thermal_nodes, Float64(xi);
        p_num=p_num,
        t_num=t_num,
        model_kind=_model_kind_symbol(model),
        thermo_quadrature_policy=Models._default_finite_policy(model),
    )
    return build_residual!(mode, params, model)
end

function explicit_residual(mode::Union{FixedMu,JointMode}, x::AbstractVector, θ::AbstractVector, params::GapParams)
    out = zeros(promote_type(eltype(x), eltype(θ)), state_dim(mode))
    explicit_residual!(out, x, θ, params, mode)
    return out
end

@inline function explicit_residual!(F::AbstractVector, x::AbstractVector, θ::AbstractVector, params::GapParams, mode::FixedMu)
    T_fm = θ[1]
    μ_fm = θ[2]
    x_state = SVector{5}(x[1], x[2], x[3], x[4], x[5])
    mu_vec = SVector{3}(μ_fm, μ_fm, μ_fm)
    gap = gap_conditions(x_state, mu_vec, GapParams(T_fm, params))

    @inbounds for i in 1:5
        F[i] = gap[i]
    end
    return nothing
end

function explicit_residual!(F::AbstractVector, x::AbstractVector, θ::AbstractVector, params::GapParams, mode::JointMode)
    return _joint_residual!(F, x, _get_model(params.model_kind), mode, GapParams(θ[1], params))
end

@inline function explicit_residual!(F::AbstractVector, x::AbstractVector, θ::AbstractVector, params::GapParams, mode::ConstraintMode)
    throw(ArgumentError("unsupported mode for explicit_residual!: $(typeof(mode))"))
    return nothing
end

end # module Conditions
