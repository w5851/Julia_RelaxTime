"""Automatic Mott-aware outer integration checks, independent of phase unwrap."""
module CausalGBUInfiniteQGate
include("causal_gbu_infinite_acceptance.jl")
const A=CausalGBUInfiniteAcceptance
const Y=A.Y
const P=A.P
const I=A.I
const R=A.R

using Main.RelaxTime.ChargedGBU: mott_momenta, topology
end
