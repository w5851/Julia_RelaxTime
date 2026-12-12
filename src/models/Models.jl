"""Models

新架构 models 子系统统一入口。

推荐用法：

```julia
include("src/models/Models.jl")
using .Models

model = Models.create_model(:NJL)
```

该模块通过稳定的模型与工作流入口暴露计算能力；实现模块保持内部组织。
"""
module Models

include(joinpath(@__DIR__, "exports_public.jl"))

include(joinpath(@__DIR__, "abstract_model.jl"))

# State representation
include(joinpath(@__DIR__, "state.jl"))

# Concrete models
include(joinpath(@__DIR__, "njl", "NJLModel.jl"))
include(joinpath(@__DIR__, "njl", "NJL2Model.jl"))
if !isdefined(Main, :PNJLQuarkDistributions)
    Base.include(Main, joinpath(@__DIR__, "..", "QuarkDistribution.jl"))
end
using Main.PNJLQuarkDistributions: quark_distribution as pnjl_quark_distribution,
    antiquark_distribution as pnjl_antiquark_distribution,
    pnjl_quark_distribution_aniso, pnjl_antiquark_distribution_aniso
include(joinpath(@__DIR__, "pnjl_physics", "PNJLCore.jl"))
include(joinpath(@__DIR__, "pnjl_physics", "PNJLModel.jl"))
# Magnetic core must be defined inside Models before its adapter is loaded;
# this avoids injecting a second copy into Main during module initialization.
include(joinpath(@__DIR__, "pnjl_physics", "core", "MagneticIntegrals.jl"))
include(joinpath(@__DIR__, "pnjl_physics", "core", "MagneticThermodynamics.jl"))
include(joinpath(@__DIR__, "pnjl_physics", "PNJLMagneticModel.jl"))
include(joinpath(@__DIR__, "rpnjl", "RPNJLModel.jl"))
include(joinpath(@__DIR__, "variants", "gas_liquid", "GasLiquidModel.jl"))
include(joinpath(@__DIR__, "variants", "gas_liquid", "workflows", "GasLiquidWorkflow.jl"))
include(joinpath(@__DIR__, "variants", "rotation", "RotationModel.jl"))
include(joinpath(@__DIR__, "variants", "rotation", "workflows", "RotationWorkflow.jl"))

# Backward-compatible access path used by some tests/callers:
# Models.PNJLIntegrals.*
const PNJLIntegrals = PNJLCore.PNJLIntegrals

# Stable accessor contract for workflow-side thermal grid defaults.
@inline default_momentum_count() = PNJLCore.DEFAULT_MOMENTUM_COUNT
@inline default_theta_count() = PNJLCore.DEFAULT_THETA_COUNT
@inline default_momentum_nodes() = PNJLIntegrals.THERMAL_DEFAULT_NODES
@inline default_momentum_weights() = PNJLIntegrals.THERMAL_DEFAULT_WEIGHTS
@inline thermal_p_max_inv_fm(::AbstractQCDModel) = PNJLIntegrals.DEFAULT_THERMAL_P_MAX_INV_FM
@inline thermal_p_max_inv_fm(model::PNJLModel) = model.params.thermal_p_max_inv_fm
@inline thermal_p_max_inv_fm(model::PNJLMagneticModel) = model.base.params.thermal_p_max_inv_fm
@inline thermal_p_max_inv_fm(model::RPNJLModel) = model.base.params.thermal_p_max_inv_fm

@inline function cached_nodes(
	p_num::Int=PNJLCore.DEFAULT_MOMENTUM_COUNT,
	t_num::Int=PNJLCore.DEFAULT_THETA_COUNT,
	;
	p_max_inv_fm::Float64=PNJLIntegrals.DEFAULT_THERMAL_P_MAX_INV_FM,
)
	return PNJLCore.cached_nodes(p_num, t_num; p_max_inv_fm=p_max_inv_fm)
end

# Factory
include(joinpath(@__DIR__, "factory.jl"))

if !isdefined(Main, :RunManifest)
    Base.include(Main, joinpath(@__DIR__, "..", "utils", "RunManifest.jl"))
end
import Main.RunManifest
if !isdefined(Main, :NumericalErrors)
    Base.include(Main, joinpath(@__DIR__, "..", "utils", "NumericalErrors.jl"))
end
using Main.NumericalErrors: ConvergenceError, is_numerical_failure

# Ω assembly
include(joinpath(@__DIR__, "omega.jl"))
include(joinpath(@__DIR__, "thermo_kernel.jl"))
include(joinpath(@__DIR__, "pnjl_physics", "PNJLMoments.jl"))
include(joinpath(@__DIR__, "solver", "topology.jl"))
include(joinpath(@__DIR__, "derivatives", "TaylorDiffForwardDiffCompat.jl"))
include(joinpath(@__DIR__, "derivatives", "MixedTaylorJets.jl"))
include(joinpath(@__DIR__, "derivatives", "PNJLChiBTaylorDiff.jl"))
include(joinpath(@__DIR__, "derivatives", "ThermoDerivatives.jl"))
include(joinpath(@__DIR__, "derivatives", "HigherOrderDerivatives.jl"))
include(joinpath(@__DIR__, "derivatives", "AbstractSusceptibilityProvider.jl"))
include(joinpath(@__DIR__, "derivatives", "ConservedChargeSusceptibilities.jl"))
include(joinpath(@__DIR__, "scans", "ScanCommon.jl"))
include(joinpath(@__DIR__, "scans", "ScanConfig.jl"))
include(joinpath(@__DIR__, "scans", "ScanResultFinalize.jl"))
include(joinpath(@__DIR__, "scans", "FreezeoutProfiles.jl"))
include(joinpath(@__DIR__, "scans", "FreezeoutPathProfiles.jl"))
include(joinpath(@__DIR__, "scans", "IsentropicPathProfiles.jl"))
include(joinpath(@__DIR__, "scans", "FlavorChemicalProfiles.jl"))
include(joinpath(@__DIR__, "scans", "MesonChemicalProfiles.jl"))
include(joinpath(@__DIR__, "scans", "TmuScan.jl"))
include(joinpath(@__DIR__, "scans", "FreezeoutPathScan.jl"))
include(joinpath(@__DIR__, "scans", "TrhoScan.jl"))
include(joinpath(@__DIR__, "scans", "MagneticScan.jl"))

using .SeedStrategies
using .Conditions
const ConstraintModes = @__MODULE__
using .ThermoDerivatives
using .HigherOrderDerivatives
using .AbstractSusceptibilityProvider
using .ConservedChargeSusceptibilities
using .MagneticIntegrals
using .MagneticThermodynamics
using .FreezeoutProfiles
using .FreezeoutPathProfiles
using .IsentropicPathProfiles
using .FlavorChemicalProfiles
using .MesonChemicalProfiles
using .TmuScan
using .FreezeoutPathScan
using .TrhoScan
using .MagneticScan

# Transport provider (distribution/dispersion) for Stage-4 workflow decoupling
include(joinpath(@__DIR__, "transport_provider.jl"))

const ρ0 = Main.Constants_PNJL.ρ0_inv_fm3

# Unified scan/workflow entrypoints (Stage C compatibility layer)
include(joinpath(@__DIR__, "phase", "PhaseCore.jl"))
include(joinpath(@__DIR__, "phase", "RhoSupportRefinement.jl"))
include(joinpath(@__DIR__, "phase", "PhaseTypes.jl"))
include(joinpath(@__DIR__, "phase", "PhaseGridConvergence.jl"))
include(joinpath(@__DIR__, "phase", "PMPhaseTypes.jl"))
include(joinpath(@__DIR__, "phase", "PMPhaseSeeds.jl"))
include(joinpath(@__DIR__, "phase", "PMPhaseDiagnostic.jl"))
include(joinpath(@__DIR__, "phase", "PMPhaseArtifacts.jl"))
include(joinpath(@__DIR__, "phase", "AdaptiveRhoRefinement.jl"))
include(joinpath(@__DIR__, "phase", "PhaseIO.jl"))
include(joinpath(@__DIR__, "phase", "CEPDetector.jl"))
include(joinpath(@__DIR__, "phase", "CrossoverLine.jl"))
include(joinpath(@__DIR__, "phase", "PhaseArtifacts.jl"))
include(joinpath(@__DIR__, "phase", "PhasePipeline.jl"))
include(joinpath(@__DIR__, "phase", "ProductionPhasePipeline.jl"))
if !isdefined(Main, :ParameterAdapters)
    Base.include(Main, joinpath(@__DIR__, "..", "utils", "ParameterAdapters.jl"))
end
include(joinpath(@__DIR__, "workflow_apps", "TransportWorkflow.jl"))
include(joinpath(@__DIR__, "workflow_apps", "TransportSamplingProfiles.jl"))
include(joinpath(@__DIR__, "workflow_apps", "MesonMassWorkflow.jl"))
include(joinpath(@__DIR__, "workflow_apps", "MesonDensityWorkflow.jl"))
include(joinpath(@__DIR__, "workflow_apps", "MesonThermoWorkflow.jl"))
include(joinpath(@__DIR__, "workflow_apps", "ChargedGBUWorkflow.jl"))
include(joinpath(@__DIR__, "scans", "FreezeoutMesonDensityScan.jl"))
include(joinpath(@__DIR__, "scans", "MesonMassPathScan.jl"))
include(joinpath(@__DIR__, "scans", "CrossoverMesonDensityScan.jl"))
include(joinpath(@__DIR__, "scans", "ExternalPathMesonDensityScan.jl"))

include(joinpath(@__DIR__, "scans", "ScanPipeline.jl"))
include(joinpath(@__DIR__, "entrypoints.jl"))
include(joinpath(@__DIR__, "precompile", "registry.jl"))
include(joinpath(@__DIR__, "precompile_workload.jl"))

using .PrecompileRegistry: run_precompile_profile, run_precompile_capability
using .PrecompileRegistry: list_precompile_capabilities, list_precompile_profile

const Integrals = PNJLCore.PNJLIntegrals
const Constants_PNJL = Main.Constants_PNJL
const TmuScanConfig = ScanConfig.TmuScanConfig
const TrhoScanConfig = ScanConfig.TrhoScanConfig
const FreezeoutScanConfig = ScanConfig.FreezeoutScanConfig
const RhoSupportConfig = RhoSupportRefinement.RhoSupportConfig
const RhoSupportPrior = RhoSupportRefinement.RhoSupportPrior
const RhoSupportAssessment = RhoSupportRefinement.RhoSupportAssessment
const analyze_rho_support_cascade = RhoSupportRefinement.analyze_rho_support_cascade
const MesonChemicalProfile = MesonChemicalProfiles.MesonChemicalProfile
const update! = SeedStrategies.update!

@inline function vacuum_integral(mass)
	TT = typeof(mass)
	Λ = convert(TT, Main.Constants_PNJL.Λ_inv_fm)
	return PNJLCore.vacuum_integral_with_cutoff(convert(TT, mass), Λ)
end

@inline function calculate_energy_sum(masses)
	total = zero(eltype(masses))
	@inbounds for i in eachindex(masses)
		total += vacuum_integral(masses[i])
	end
	return -2 * Main.Constants_PNJL.N_color * total
end

end # module Models
