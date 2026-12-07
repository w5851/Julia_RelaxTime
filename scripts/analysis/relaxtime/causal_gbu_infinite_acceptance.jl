"""Numerical contour and weak-limit checks for the infinite-thermal candidate.

Finite resolution tests are not interval-arithmetic or global UV proofs.
"""
module CausalGBUInfiniteAcceptance
include("causal_gbu_infinite_yield.jl")
const Y=CausalGBUInfiniteYield
const P=Y.P
const I=Y.I
const R=Y.R

using Main.RelaxTime.ChargedGBU: nyquist, contour_audit, eta_shell
end
