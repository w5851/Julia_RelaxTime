# Analytic phase limits used by the frozen diagnostics.
isdefined(Main, :RelaxTime) || Base.include(Main,
    joinpath(@__DIR__, "..", "..", "..", "src", "relaxtime", "RelaxTime.jl"))
module CausalGBUInfiniteLimits
using Main.RelaxTime.ChargedGBU: gap_window, threshold_limit
end
