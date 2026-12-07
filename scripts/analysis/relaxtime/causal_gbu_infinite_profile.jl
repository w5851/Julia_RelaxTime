module CausalGBUInfiniteProfile
include("causal_gbu_infinite_thermal.jl")
const I = CausalGBUInfiniteThermal
const R = I.R
using Main.RelaxTime.ChargedGBU: Profile, threshold_transform, threshold_terms, threshold_cut,
    threshold_value, panel_nodes, profile, residual_cut, cut, polarization,
    inverse_propagator as inverse
end
