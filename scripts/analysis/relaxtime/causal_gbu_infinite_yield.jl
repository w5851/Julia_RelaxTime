"""Restricted, fail-closed GBU partial-yield candidate on the infinite thermal kernel.

This is not the production provider. Normal-gap counts are independent of
phase extraction. Cases with additional cut winding require further analysis.
"""
module CausalGBUInfiniteYield
include("causal_gbu_infinite_profile.jl")
include("causal_gbu_infinite_limits.jl")
const P=CausalGBUInfiniteProfile
const Limits=CausalGBUInfiniteLimits
const I=P.I
const R=P.R
const O=I.C.E.O

import Main.RelaxTime.ChargedGBU
using Main.RelaxTime.ChargedGBU: bracket_roots, gap_roots, cut_phase, cut_integral

# Historical audit records use this flag for their own acceptance status.
shell(p; kwargs...) = merge(ChargedGBU.shell(p; kwargs...), (production_authorized=false,))

"""Finite-L numerical comparison, retaining its cut and endpoints (not a new model)."""
function finite_kernel(bg,ch,q,L;cut_nodes=64,split_inv_fm=36.)
    k=I.kernel(bg,ch,q;cut_nodes=cut_nodes,split_inv_fm=max(split_inv_fm,q+28bg.T+2.))
    i,j=R.charged_rpa_spec(ch).pair
    g=R.build_spectral_bubble(q,bg.m[i],bg.mu[i],bg.m[j],bg.mu[j],bg.T;
        Phi=bg.Phi,PhiBar=bg.PhiBar,vacuum_cutoff_inv_fm=bg.vacuum,
        thermal_cutoff_inv_fm=L,momentum_nodes=8,angle_nodes=8)
    edges=sort!(unique!(map(x->x==0 ? 0. : x,vcat(k.edges,I.A.cut_panels(g)))))
    split=max(k.split,last(edges)+1.)
    append!(edges,[-split,split]);sort!(unique!(edges))
    rho=x->k.landau<=abs(x)<=k.threshold ? zero(x) : x isa BigFloat ?
        I.C.wide_cut(bg,ch,q,x,L;nodes=cut_nodes) : I.A.direct_cut(bg,ch,q,x,L;nodes=cut_nodes).imaginary
    return merge(k,(rho=rho,edges=edges,split=split,thermal_limit=L))
end
end
