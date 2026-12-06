raw"""
MesonDensity

介子数密度最小实现入口。当前阶段仅覆盖稳定粒子极限：

- 玻色分布函数
- `π/K` 聚合通道默认简并因子
- 稳定粒子极限数密度
- `K/π` 比值与最小温度扫描

后续 BU / BW / 各向异性扩展在此基础上演进。
"""
module MesonDensity

if !isdefined(Main, :NumericalErrors)
    Base.include(Main, joinpath(@__DIR__, "..", "utils", "NumericalErrors.jl"))
end
using Main.NumericalErrors: is_numerical_failure

using ForwardDiff
using ..GaussLegendre: gauleg
using ..AFieldBuilder: ensure_quark_params_has_A
using ..EffectiveCouplings: calculate_G_from_A, calculate_effective_couplings,
                            calculate_effective_couplings_from_phi
using ..MesonMass: solve_meson_mass
using ..BUPhaseGates: STRICT_SINGLE_CHARGE_OMEGA_MEASURE,
                      LEGACY_POSITIVE_ENERGY_OMEGA_MEASURE,
                      bu_omega_measure,
                      bu_omega_measure_factor,
                      anchor_phase_high_energy
using ..PolarizationAniso: polarization_aniso, polarization_with_width
using ..MesonInteractionKernel: FullKMTInteraction, charged_coupling
using ..MesonPropagator: meson_propagator_simple
using Main.Constants_PNJL: G_fm2, K_fm5

export DEFAULT_MESON_DENSITY_Q_NODES
export DEFAULT_PHASE_SHIFT_Q_MAX, DEFAULT_PHASE_SHIFT_Q_NODES
export DEFAULT_PHASE_SHIFT_OMEGA_MIN, DEFAULT_PHASE_SHIFT_OMEGA_MAX, DEFAULT_PHASE_SHIFT_OMEGA_NODES
export bose_distribution, meson_degeneracy
export stable_meson_number_density, stable_kpi_ratio, stable_kpi_scan
export strict_bw_meson_number_density, strict_bw_meson_density_summary
export strict_bw_qpole_meson_number_density, strict_bw_qpole_density_summary
export phase_shift_meson_number_density, phase_shift_meson_density_summary
export phase_shift_meson_number_density_derivative_reference, phase_shift_meson_density_derivative_reference_summary
export phase_shift_point_diagnostic
export PhaseShiftInteractionSpec
export DEFAULT_PHASE_SHIFT_OMEGA_MEASURE, DEFAULT_PHASE_SHIFT_PHASE_ANCHOR

const DEFAULT_MESON_DENSITY_Q_NODES = 256
const DEFAULT_PHASE_SHIFT_Q_MAX = 12.0
const DEFAULT_PHASE_SHIFT_Q_NODES = 48
const DEFAULT_PHASE_SHIFT_OMEGA_MIN = 0.05
const DEFAULT_PHASE_SHIFT_OMEGA_MAX = 10.0
const DEFAULT_PHASE_SHIFT_OMEGA_NODES = 48
const DEFAULT_PHASE_SHIFT_ETA = 1e-6
const DEFAULT_PHASE_SHIFT_REAL_AXIS_MODE = :finite_eta
const DEFAULT_PHASE_SHIFT_PHASE_CONVENTION = :arg_propagator
const DEFAULT_PHASE_SHIFT_DENSITY_POLICY = :strict_normal_domain
const DEFAULT_PHASE_SHIFT_NOANOM_POLICY = :none
const DEFAULT_PHASE_SHIFT_OMEGA_MEASURE = LEGACY_POSITIVE_ENERGY_OMEGA_MEASURE
const DEFAULT_PHASE_SHIFT_PHASE_ANCHOR = :none
const DEFAULT_NOANOM_COMPONENT_EPS = 1e-8
const DEFAULT_NOANOM_LEADING_COMPONENT_PEAK_MIN = 0.02 * π
const DEFAULT_NOANOM_LANDAU_MARGIN_STEPS = 0.5
const _PHASE_SHIFT_PROPAGATOR_DENOM_EPS = 1e-12

"""Explicit interaction factors used by the phase-shift density kernel.

The legacy density path uses ``2K/(1-4K*Pi)``.  A diagnostic caller can inject
another coupling while keeping the same denominator convention, or explicitly
record a different RPA normalization.  This avoids changing the historical
`EffectiveCouplings` NamedTuple contract.
"""
struct PhaseShiftInteractionSpec
    backend::Symbol
    pair::Symbol
    channel::Symbol
    coupling::Float64
    numerator_factor::Float64
    denominator_factor::Float64
end

function PhaseShiftInteractionSpec(
    backend::Symbol,
    pair::Symbol,
    channel::Symbol,
    coupling::Real;
    numerator_factor::Real=2.0,
    denominator_factor::Real=4.0,
)
    isfinite(Float64(coupling)) || throw(ArgumentError("interaction coupling must be finite"))
    isfinite(Float64(numerator_factor)) || throw(ArgumentError("interaction numerator_factor must be finite"))
    denominator_value = Float64(denominator_factor)
    isfinite(denominator_value) && denominator_value > 0.0 || throw(ArgumentError(
        "interaction denominator_factor must be finite and positive",
    ))
    return PhaseShiftInteractionSpec(
        backend,
        pair,
        channel,
        Float64(coupling),
        Float64(numerator_factor),
        denominator_value,
    )
end

include("meson_density/StableAndFixedWidth.jl")
include("meson_density/MomentumDependentPole.jl")
include("meson_density/PhaseShiftDomain.jl")
include("meson_density/PhaseShiftPropagator.jl")
include("meson_density/PhaseShiftDerivativeReference.jl")
include("meson_density/BethUhlenbeckDensity.jl")

end # module MesonDensity
