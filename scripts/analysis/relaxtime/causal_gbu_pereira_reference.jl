# Preserve the analysis name for the shared direct quadratures.
isdefined(Main, :RelaxTime) || Base.include(Main,
    joinpath(@__DIR__, "..", "..", "..", "src", "relaxtime", "RelaxTime.jl"))
const CausalGBUPereiraReference = Main.RelaxTime.ChargedGBU.LoopQuadratures
