"""For rho(U+u)=A*sqrt(u)+o(sqrt(u)), F(U) is real and nonzero.

The sign of A sets the side of approach. The independent root count is NOT
an input. A supplied numerical error budget protects the real-inverse sign.
"""
function threshold_limit(inverse_at_threshold,A;inverse_error_budget=1e-6)
    all(isfinite,(inverse_at_threshold,A,inverse_error_budget)) && inverse_error_budget>=0 ||
        throw(ArgumentError("finite threshold data and nonnegative error budget required"))
    A!=0 || throw(ArgumentError("vanishing leading cut requires a higher-order limit"))
    abs(imag(inverse_at_threshold))<=inverse_error_budget || throw(ArgumentError("threshold inverse must be real"))
    f=real(inverse_at_threshold)
    abs(f)>inverse_error_budget || throw(ArgumentError("Mott threshold inside the kernel error budget"))
    return (phase=f>0 ? 0. : copysign(Float64(pi),A),inverse_margin=abs(f)-inverse_error_budget,
        leading_cut_sign=sign(A),count_used=false)
end

"""Keep an argument-principle rectangle inside a gap without excluding a found root."""
function gap_window(a,b,roots;maximum_margin=1e-7)
    all(isfinite,(a,b,maximum_margin)) && a<b && 0<maximum_margin<(b-a)/2 &&
        all(r->isfinite(r) && a<r<b,roots) || throw(ArgumentError("ordered gap and strictly interior roots required"))
    ml=min(maximum_margin,minimum((r-a)/8 for r in roots;init=maximum_margin))
    mr=min(maximum_margin,minimum((b-r)/8 for r in roots;init=maximum_margin))
    left,right=a+ml,b-mr
    a<left<right<b && all(r->left<r<right,roots) ||
        throw(ArgumentError("gap/root separation unresolved at this precision"))
    return (left=left,right=right,left_margin=ml,right_margin=mr)
end

"""Stable W(delta), including the small-phase cubic cancellation."""
function gbu_weight(delta)
    isfinite(delta) || throw(ArgumentError("finite phase required"))
    if abs(delta)<0.01
        return delta^3*(2/3+delta^2*(-2/15+delta^2*(4/315-2*delta^2/2835)))
    end
    return delta-sin(2delta)/2
end

function bracket_roots(f,a,b;nodes=128)
    a<b && nodes>=16 || throw(ArgumentError("ordered root interval and nodes>=16 required"))
    xs=[a+(b-a)*sinpi(i/(2nodes))^2 for i in 0:nodes]
    vals=real.(f.(xs)); roots=Float64[]
    all(isfinite,vals) || throw(ArgumentError("nonfinite root scan"))
    for j in 1:nodes
        l,h=xs[j],xs[j+1]; fl,fh=vals[j],vals[j+1]
        fl==0 && push!(roots,l)
        fl*fh<0 || continue
        for _ in 1:60
            mid=(l+h)/2; fm=real(f(mid))
            if fl*fm<=0; h=mid; else; l=mid;fl=fm;end
        end
        push!(roots,(l+h)/2)
    end
    last(vals)==0 && push!(roots,b)
    return unique(roots)
end

function gap_roots(p;nodes=128)
    k=p.kernel; d,U=k.landau,k.threshold
    gaps=((-U+1e-8,-d-1e-8),(d+1e-8,U-1e-8))
    return [bracket_roots(z->inverse_propagator(p,z),a,b;nodes=nodes) for (a,b) in gaps]
end

"""Principal cut phase ONLY; a negative-real zero-cut gap is counted separately."""
function cut_phase(p,w;eta=0.)
    f=inverse_propagator(p,complex(w+p.kernel.shift,eta))
    abs(f)>1e-12 || throw(ArgumentError("unresolved zero in cut integration"))
    return -angle(f)
end

"""Signed continuum term by parts on a finite window of the Bose frequency.

Use `:bu` for δ or `:gbu` for δ − sin(2δ)/2. The caller supplies boundary
terms and counts any isolated roots separately. Ordinary BU requires lo > 0
when the Landau cut reaches the Bose origin.
"""
function cut_integral(p,lo,hi,T;nodes=64,eta=0.,formulation::Symbol=:gbu)
    weight = formulation === :gbu ? gbu_weight : formulation === :bu ? identity :
        throw(ArgumentError("formulation must be :bu or :gbu"))
    all(isfinite, (lo, hi, T, eta)) && lo >= 0 && T > 0 && eta >= 0 ||
        throw(ArgumentError("finite nonnegative frequencies and eta, and positive T required"))
    lo<hi || return 0.
    lo == 0 && eta > 0 && throw(ArgumentError("finite eta requires a positive lower frequency"))
    if formulation === :bu && lo == 0 && abs(p.kernel.shift) <= p.kernel.landau
        throw(ArgumentError("BU on a Landau cut reaching the Bose origin requires a positive lower frequency"))
    end
    shift=p.kernel.shift
    edges=sort!(unique!(vcat([lo,hi],filter(x->lo<x<hi,p.kernel.edges.-shift),
        filter(x->lo<x<hi,[-p.threshold.U-p.threshold.H-shift,p.threshold.U+p.threshold.H-shift]))))
    # No Bose clipping: all ordinates are strictly positive and no endpoint is sampled.
    return real(mapped_integral(edges;nodes=nodes) do w
        g=inv(expm1(w/T))
        g*(1+g)/T*weight(cut_phase(p,w;eta=eta))/pi
    end)
end

"""Root term plus signed continuum with the unitary lower-boundary subtraction."""
function shell(p;nodes=64,upper=nothing,eta=0.,formulation::Symbol=:gbu)
    k=p.kernel; bg=k.bg; T=bg.T; shift=k.shift
    upper=upper===nothing ? max(24.,k.q+24T) : Float64(upper)
    rootsets=gap_roots(p)
    negative,positive=rootsets
    lower=max(0.,k.landau-shift); threshold=k.threshold-shift
    abs(shift)<k.threshold && threshold<upper<k.split-abs(shift) ||
        throw(ArgumentError("Bose-safe normal-gap geometry required"))
    f0=inverse_propagator(p,shift)
    real(f0)>0 && abs(imag(f0))<1e-8 || throw(ArgumentError("static instability or unresolved Bose endpoint"))
    roots=[x-shift for x in positive]
    all(>(0),roots) || throw(ArgumentError("nonpositive-energy root"))
    length(negative)<=1 && length(positive)<=1 || throw(ArgumentError("additional analytic-gap roots are outside the supported topology"))
    n=length(roots)
    # Independently compare both gap boundaries with the cut phase limits.
    landau_end=lower>1e-8 ? cut_phase(p,lower-1e-8) : 0.
    # A fixed offset is not the threshold limit near Mott. The sign is
    # certified independently of n, using the original Pi error budget.
    pair_start=threshold_limit(inverse_propagator(p,k.threshold),p.threshold.positive;
        inverse_error_budget=4bg.coupling[k.ch]*1e-6).phase
    abs(landau_end)<0.005 && abs(pair_start-n*pi)<0.005 ||
        throw(ArgumentError("independent root count and cut phase limits disagree"))
    highphase=cut_phase(p,upper)
    abs(highphase)<0.005 || throw(ArgumentError("UV phase not near zero"))
    landau=cut_integral(p,0.,lower,T;nodes,eta,formulation)
    pair=cut_integral(p,threshold,upper,T;nodes,eta,formulation)
    bound=sum(x->inv(expm1(x/T)),roots;init=0.)
    boundary=n*inv(expm1(threshold/T))
    measure=k.q^2/(2pi^2)
    return (density=measure*(bound+landau+pair-boundary),
        bound=measure*bound,landau=measure*landau,pair=measure*(pair-boundary),
        root_count=n,negative_root_count=length(negative),roots=roots,
        landau_phase=landau_end,threshold_phase=pair_start,high_phase=highphase,
        omega_tail_conditional_bound=measure*inv(expm1(upper/T)),
        static_inverse=real(f0))
end
