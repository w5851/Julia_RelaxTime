"""Ordered charged RPA and BU/GBU phase integration on a PNJL background."""
module ChargedGBU

using ..GaussLegendre: gauleg
using ..ChargedRPAKernel: charged_rpa_spec
using ..CausalSpectralBubble: CausalSpectralBubble, build_spectral_bubble
using ..OneLoopIntegrals: _spectral_two_line_support

const CHANNELS = (:pi_plus, :pi_minus, :K_plus, :K_minus)

include("charged_gbu/LoopQuadratures.jl")
include("charged_gbu/SpectralQuadrature.jl")
include("charged_gbu/InfiniteThermal.jl")
include("charged_gbu/RetardedProfile.jl")
include("charged_gbu/PhaseYield.jl")
include("charged_gbu/PhaseVerification.jl")

end
