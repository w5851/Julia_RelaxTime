"""Analysis-only infinite thermal integral; Lambda remains a vacuum model cutoff.

Semi-infinite quadrature is a coordinate map, not a finite thermal hard edge.
No phase folding, spectral clipping, or production default changes are made.
"""
module CausalGBUInfiniteThermal
include("causal_gbu_continuation_gate.jl")
const C=CausalGBUContinuationGate
const R=C.R
const A=C.A
const P=C.E.P

using Main.RelaxTime.ChargedGBU: integrate_range, thermal_range, infinite_intervals,
    thermal_cut, total_cut, radial_polarization, kernel, polarization

"""Conditional weighted phase-band bound; q measure is included.

Requires caller control of the actual phase branch, not merely small rho.
The derivative representation must include the corresponding boundary terms.
"""
function phase_band_bound(lower,upper,T,q;weight_bound=pi,branch_bound_verified=false)
    all(isfinite,(lower,upper,T,q,weight_bound)) && 0<lower<upper && T>0 && min(q,weight_bound)>=0 ||
        throw(ArgumentError("positive Bose-safe band and nonnegative q/weight bound required"))
    g(w)=inv(expm1(w/T))
    return (shell_absolute_bound_inv_fm2=q^2/(2pi^3)*weight_bound*(g(lower)-g(upper)),
        bound_verified=branch_bound_verified,production_authorized=false)
end
end
