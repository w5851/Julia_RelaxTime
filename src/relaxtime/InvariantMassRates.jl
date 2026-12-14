# Continuous invariant-mass thermal scattering averages on w = sqrt(s).
# Included inside AverageScatteringRate after quadrature helpers are defined.
# All energies and momenta are in fm^-1. Angle-dependent final blocking stays in sigma.

using LinearAlgebra: eigvals
using ..PairLoopQuadrature: PairLoopPlan, pair_b0_pv
using ..PolarizationCache: PointScatteringContext
using ..TotalCrossSection: _bound_rows!, _total_cross_section_core

struct InvariantMassSamplingConfig
    rtol::Float64
    atol::Float64
    max_evaluations::Int
    max_nodes::Int
    max_rounds::Int
    relative_velocity::Symbol
    transfer_map::Symbol
    function InvariantMassSamplingConfig(;
        rtol::Real=6e-5,
        atol::Real=1e-12,
        max_evaluations::Integer=40_000,
        max_nodes::Integer=12_000,
        max_rounds::Integer=40,
        relative_velocity=:cm,
        transfer_map::Symbol=:affine,
    )
        rtol_f = Float64(rtol)
        atol_f = Float64(atol)
        all(isfinite, (rtol_f, atol_f)) && rtol_f >= 0.0 && atol_f >= 0.0 && rtol_f + atol_f > 0.0 ||
            throw(ArgumentError("invariant-mass sampling requires finite nonnegative tolerances"))
        !(max_evaluations isa Bool) && !(max_nodes isa Bool) && !(max_rounds isa Bool) &&
            max_evaluations > 0 && max_nodes >= 2 && max_rounds > 0 ||
            throw(ArgumentError("invalid invariant-mass sampling node/evaluation/round budget"))
        velocity_mode = _normalize_relative_velocity_policy(relative_velocity)
        transfer_map in (:affine, :cubic) || throw(ArgumentError("invalid transfer_map: $transfer_map"))
        new(rtol_f, atol_f, Int(max_evaluations), Int(max_nodes), Int(max_rounds), velocity_mode, transfer_map)
    end
end

const DEFAULT_INVARIANT_MASS_CONFIG = InvariantMassSamplingConfig()
_shape_tolerance(cfg::InvariantMassSamplingConfig) = min(1e-5, cfg.rtol / 5)

struct SigmaSampleTable
    nodes::Vector{Float64}
    sigma::Vector{Float64}
end

"""A qualified invariant-mass thermal rate cache and its sampled sigma(s) nodes.

Its identity covers external distributions, propagator inputs, quadrature
parameters, cutoff, t-integral order, relative-velocity convention and error
budgets. This cache is immutable; callers must treat its table arrays as
read-only.
"""
struct InvariantMassRateCache{I,C,S}
    process::Symbol
    table::SigmaSampleTable
    rate::Float64
    estimated_error::Float64
    identity::I
    context::C
    statistics::S
end

function _invariant_sampling_identity(config::InvariantMassSamplingConfig)
    return NamedTuple{fieldnames(InvariantMassSamplingConfig)}(
        Tuple(getfield(config, k) for k in fieldnames(InvariantMassSamplingConfig)))
end

"""Locate real-axis denominator crossings and seed their estimated width.

These are numerical feature anchors, not complex poles or Mott diagnoses.
"""
function _regular_feature_seeds(denominator, grid)
    samples = denominator.(grid)
    invalid = findall(z -> !isfinite(real(z)) || !isfinite(imag(z)), samples)
    isempty(invalid) || throw(DomainError([(s=grid[i], value=samples[i]) for i in invalid],
        "nonfinite propagator feature scan"))
    roots = NamedTuple[]
    seeds = Float64[]
    for i in 1:length(grid)-1
        a, b = grid[i], grid[i+1]
        fa, fb = real(samples[i]), real(samples[i+1])
        (fa == 0 || fb == 0 || signbit(fa) != signbit(fb)) || continue
        if fa == 0
            b = a
        elseif fb == 0
            a = b
        else
            for _ in 1:48
                mid = (a + b) / 2
                a < mid < b || break
                fm = real(denominator(mid))
                if signbit(fm) == signbit(fa)
                    a = mid
                    fa = fm
                else
                    b = mid
                end
            end
        end
        root = (a + b) / 2
        h = max(256 * eps(root), 1e-6 * max(1.0, abs(root)))
        left = max(first(grid), root - h)
        right = min(last(grid), root + h)
        slope = (real(denominator(right)) - real(denominator(left))) / (right - left)
        value = denominator(root)
        width = abs(slope) > 0 ? max(abs(imag(value)), 1e-12) / abs(slope) : grid[i+1] - grid[i]
        width = max(width, 128 * eps(root))
        push!(roots, (location=root, width=width, real_denominator=real(value), imag_denominator=imag(value)))
        push!(seeds, root)
        for factor in (-16.0, -8.0, -4.0, -2.0, -1.0, -0.5, -0.25, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
            s = root + factor * width
            first(grid) < s < last(grid) && push!(seeds, s)
        end
    end
    return (seeds=sort!(unique(seeds)), features=roots)
end

function real_axis_feature_seeds(denominator, grid; breakpoints=Float64[])
    length(grid) >= 2 && issorted(grid) && all(isfinite, grid) ||
        throw(ArgumentError("feature grid must contain ordered finite points"))
    lower, upper = first(grid), last(grid)
    lower < upper || throw(ArgumentError("feature grid must span a nonempty interval"))
    all(isfinite, breakpoints) || throw(ArgumentError("feature breakpoints must be finite"))
    cuts = sort!(unique(filter(s -> lower <= s <= upper, Float64.(breakpoints))))
    isempty(cuts) && return _regular_feature_seeds(denominator, grid)
    # A sharp regulator endpoint is a known singularity, not a denominator
    # zero. Keep both one-sided limits and never bisect across the singularity.
    margin(c) = 512 * eps(max(abs(c), 1.0))
    probes = Float64[]
    for cut in cuts, exponent in -12:-2, side in (-1.0, 1.0)
        s = cut + side * max(margin(cut), max(1.0, abs(cut)) * 10.0^exponent)
        lower <= s <= upper && all(c -> abs(s - c) >= margin(c), cuts) && push!(probes, s)
    end
    augmented = sort!(unique(vcat(Float64.(grid), probes)))
    filter!(s -> all(c -> abs(s - c) >= margin(c), cuts), augmented)
    edges = sort!(unique(vcat(lower, cuts, upper)))
    roots = NamedTuple[]
    seeds = copy(probes)
    for (lo, hi) in zip(edges[1:end-1], edges[2:end])
        local_grid = filter(s -> lo <= s <= hi, augmented)
        length(local_grid) >= 2 || continue
        found = _regular_feature_seeds(denominator, local_grid)
        append!(seeds, found.seeds)
        append!(roots, found.features)
    end
    return (seeds=sort!(unique(seeds)), features=roots)
end

function _scattering_feature_grid(process, state, grid)
    rt = parentmodule(@__MODULE__)
    qp, tp, kc = state.quark_params, state.thermo_params, state.K_coeffs
    channels = rt.TotalPropagator.SCATTERING_MESON_MAP[process][:channels]
    haskey(channels, :s) || return (seeds=Float64[], features=NamedTuple[])
    info = channels[:s]
    direction = get(tp, :b0_direction, :aligned)
    # Equal-mass k=0 discovery uses the endpoint-subtracted PV representation.
    # Discovery only proposes integration breakpoints; sigma retains the
    # production kernel.
    pair_plans = Dict((m, mu) => PairLoopPlan(m, mu, tp; n_nodes=128)
        for (m, mu) in ((qp.m.u, qp.μ.u), (qp.m.d, qp.μ.d), (qp.m.s, qp.μ.s)))
    function polarization(channel, m1, m2, mu1, mu2, a1, a2, ns, s)
        if m1 == m2 && mu1 == mu2
            b0 = pair_b0_pv(pair_plans[(m1, mu1)], s)
            coefficient = channel === :P ? -s : 4 * m1^2 - s
            return -Main.Constants_PNJL.N_color / (8 * pi^2) * (a1 + a2 + coefficient * b0)
        end
        return complex(rt.PolarizationAniso.polarization_aniso(channel, sqrt(s), 0.0,
            m1, m2, mu1, mu2, tp.T, tp.Φ, tp.Φbar, tp.ξ, a1, a2, ns;
            b0_direction=direction)...)
    end
    seeds = Float64[]
    features = NamedTuple[]
    function collect_family(family, denominator, breakpoints)
        found = real_axis_feature_seeds(denominator, grid; breakpoints=breakpoints)
        append!(seeds, found.seeds)
        append!(features, [merge((family=String(family),), r) for r in found.features])
    end
    for meson in info[:simple]
        pp = rt.TotalPropagator.get_polarization_params(meson, qp)
        coupling = meson === :pi ? kc.K123_plus : meson === :K ? kc.K4567_plus :
            meson === :sigma_pi ? kc.K123_minus : kc.K4567_minus
        denominator = s -> 1 - 4 * coupling * polarization(pp.channel, pp.m1, pp.m2, pp.μ1, pp.μ2,
            pp.A1, pp.A2, pp.num_s_quark, s)
        cutoff = Main.Constants_PNJL.Λ_inv_fm
        e1, e2 = sqrt(cutoff^2 + pp.m1^2), sqrt(cutoff^2 + pp.m2^2)
        delta_mu = pp.μ1 - pp.μ2
        cuts = [(energy + shift)^2 for energy in (e1 + e2, e1 - e2) for shift in (-delta_mu, delta_mu)]
        collect_family(meson, denominator, cuts)
    end
    for channel in (:P, :S)
        info[channel === :P ? :mixed_P : :mixed_S] || continue
        function denominator(s)
            pu = polarization(channel, qp.m.u, qp.m.u, qp.μ.u, qp.μ.u, qp.A.u, qp.A.u, 0, s)
            ps = polarization(channel, qp.m.s, qp.m.s, qp.μ.s, qp.μ.s, qp.A.s, qp.A.s, 2, s)
            mm = rt.EffectiveCouplings.mixing_matrix_elements(pu, ps, kc, channel)
            return (mm.M00 * mm.M88 - mm.M08^2) / (channel === :P ? kc.det_K_plus : kc.det_K_minus)
        end
        cutoff = Main.Constants_PNJL.Λ_inv_fm
        collect_family(Symbol(:mixed_, channel), denominator,
            [4 * (cutoff^2 + qp.m.u^2), 4 * (cutoff^2 + qp.m.s^2)])
    end
    return (seeds=sort!(unique(seeds)), features=features)
end


# P(z)=1+3Φz+3Φbar*z²+z³ = ∏(1+r*z). The PNJL occupation is the
# mean of the three Fermi factors. The CM flux needs its first energy
# moment; that moment, too, has a primitive (a real sum of dilogarithms).
const _DILOG_COEFFS=let bern=(1/6,-1/30,1/42,-1/30,5/66,-691/2730,
    7/6,-3617/510,43867/798,-174611/330,854513/138,-236364091/2730)
    ntuple(i->bern[i]/Float64(factorial(big(2i+1))),length(bern))
end
function _dilog(z::ComplexF64)
    iszero(z) && return z
    z==1 && return complex(π^2/6)
    abs2(z)>1 && return -_dilog(inv(z))-π^2/6-log(-z)^2/2
    real(z)>0.5 && return π^2/6-log(z)*log1p(-z)-_dilog(1-z)
    u=-log1p(-z)
    return u-u^2/4+u^3*evalpoly(u^2,_DILOG_COEFFS)
end
function _occupation_roots(phi,bar)
    phi==bar==1 && return (1.0+0im,1.0+0im,1.0+0im)
    return Tuple(ComplexF64.(eigvals([0. 0. 1.; 1. 0. -3bar; 0. 1. 3phi])))::NTuple{3,ComplexF64}
end
@inline function _moment_tail(e,mu,T,roots,first_moment)
    x=(mu-e)/T
    z=exp(-abs(x))
    total=0.0
    for r in roots
        if x<=0
            l=real(log1p(r*z))
            total+=first_moment ? e*l-T*real(_dilog(-r*z)) : l
        else
            # Invert z before exponentiating; the sum of the logarithms is real.
            h=log(r)+x
            l=real(h+log1p(z/r))
            total+=first_moment ? e*l+T*(real(_dilog(-z/r)+h*h/2)+π^2/6) : l
        end
    end
    return total*T/3
end

struct OccupationMoments{N}
    step::Float64
    ylimit::Float64
    values::Vector{NTuple{N,Float64}}
end

# Coefficients <f P_l> on the half sphere (only even l survive). Store them
# against sqrt((E-m)/T), the smooth variable at zero momentum. The addition
# theorem performs the orientation integral without sampling a second axis.
@inline function _even_legendre(x,::Val{N}) where N
    p0=1.; p1=x; out=ntuple(_->0.,Val(N))
    out=Base.setindex(out,1.,1)
    for j in 2:N
        l=2j-2
        p0=((2l-1)*x*p1-(l-1)*p0)/l
        out=Base.setindex(out,p0,j)
        p1=((2l+1)*x*p0-l*p1)/(l+1)
    end
    return out
end

function _occupation_moments(m,mu,T,phi,bar,xi,n,order::Val{N}) where N
    ymax=sqrt((60+max(mu/T,0.))/sqrt(min(1.,1+xi)))
    dx=ymax/(max(160,4n))
    ang,wt=_cached_interval_grid(0.,1.,max(2N,n))
    P=[_even_legendre(c,order) for c in ang]
    values=map(0:max(160,4n)) do i
        q=T*(dx*i)^2
        f=[w*quark_distribution(sqrt((m+q)^2+xi*q*(q+2m)*c^2),mu,T,phi,bar) for (c,w) in zip(ang,wt)]
        ntuple(j->sum(f[k]*P[k][j] for k in eachindex(f)),order)
    end
    return OccupationMoments(dx,ymax,values)
end

@inline function _moment_stencil(t,y)
    u=y/t.step
    i=clamp(floor(Int,u),1,length(t.values)-3)
    x=u-i
    w0=-x*(x-1)*(x-2)/6; w1=(x+1)*(x-1)*(x-2)/2
    w2=-(x+1)*x*(x-2)/2; w3=(x+1)*x*(x-1)/6
    return i,(w0,w1,w2,w3)
end

@inline function _coefficient(v,i,h,j)
    @inbounds return h[1]*v[i][j]+h[2]*v[i+1][j]+h[3]*v[i+2][j]+h[4]*v[i+3][j]
end

@inline function _orientation_series(a::OccupationMoments{N},b::OccupationMoments{N},y1,y2,c) where N
    (y1>=a.ylimit || y2>=b.ylimit) && return 0.0
    i,h=_moment_stencil(a,y1)
    k,g=_moment_stencil(b,y2)
    even=1.; odd=c
    v=_coefficient(a.values,i,h,1)*_coefficient(b.values,k,g,1)
    @inbounds for j in 2:N
        l=2j-2
        even=((2l-1)*c*odd-(l-1)*even)/l
        v+=(2l+1)*_coefficient(a.values,i,h,j)*_coefficient(b.values,k,g,j)*even
        odd=((2l+1)*c*even-l*odd)/(l+1)
    end
    return v
end

struct PairWeight{R,D,A,M}
    m1::Float64
    m2::Float64
    mu1::Float64
    mu2::Float64
    T::Float64
    phi1::Float64
    bar1::Float64
    phi2::Float64
    bar2::Float64
    xi::Float64
    cm::Bool
    norm::Float64
    radial::R
    direction::D
    axis::A
    azimuth::Vector{Float64}
    boosted::Bool
    moments::M
    roots::NTuple{3,ComplexF64}
end

function pair_weight(process,qp,tp,cfg,np,nc;boosted=false)
    i,j,_,_=parse_particles_from_process(process)
    # The laboratory energy window is best conditioned with the heavier
    # particle as leg 1. Reversing the *incoming pair* leaves the flux invariant.
    get_mass(i,qp)<get_mass(j,qp) && ((i,j)=(j,i))
    function leg(f)
        anti=is_antiquark(f)
        return (get_mass(f,qp),anti ? -get_mu(f,qp) : get_mu(f,qp),
            anti ? tp.Φbar : tp.Φ,anti ? tp.Φ : tp.Φbar)
    end
    m1,u1,a1,b1=leg(i)
    m2,u2,a2,b2=leg(j)
    p,pw=_cached_semi_infinite_momentum_grid(max(64,np),5.0)
    radial(m,u,a,b)=sum(w*q^2*quark_distribution(hypot(q,m),u,tp.T,a,b) for (q,w) in zip(p,pw))
    # Exact Jacobian of p_parallel -> sqrt(1+xi)*p_parallel for each RS density.
    norm=radial(m1,u1,a1,b1)*radial(m2,u2,a2,b2)/(1+tp.ξ)
    norm>0 && isfinite(norm) || throw(ArgumentError("invalid invariant-mass pair density"))
    n=max(16,np)
    d=max(12,cld(nc,2))
    moments=if !iszero(tp.ξ) && abs(tp.ξ)<=0.8 && !boosted
        L=Val(nc>=48 ? 12 : 9)
        (_occupation_moments(m1,u1,tp.T,a1,b1,tp.ξ,d,L),
         _occupation_moments(m2,u2,tp.T,a2,b2,tp.ξ,d,L))
    else
        nothing
    end
    return PairWeight(m1,m2,u1,u2,tp.T,a1,b1,a2,b2,tp.ξ,cfg.relative_velocity===:cm,norm,
        _cached_interval_grid(0.,1.,n),_cached_interval_grid(-1.,1.,d),
        _cached_interval_grid(0.,1.,d),[cospi(2k/(2d)) for k in 0:2d-1],boosted,moments,
        _occupation_roots(a2,b2))
end

# Conditional SO(3) average of f_i f_j given their relative cosine.
@inline function _oriented_pair(p,e1,e2,p1,p2,c)
    if iszero(p.xi)
        return quark_distribution(e1,p.mu1,p.T,p.phi1,p.bar1)*
            quark_distribution(e2,p.mu2,p.T,p.phi2,p.bar2)
    end
    if p.moments!==nothing
        return _orientation_series(p.moments...,sqrt(max(0.,(e1-p.m1)/p.T)),
            sqrt(max(0.,(e2-p.m2)/p.T)),c)
    end
    sn=sqrt(max(0.,(1-c)*(1+c)))
    total=0.
    nodes,weights=p.axis
    @inbounds for j in eachindex(nodes)
        z=nodes[j]
        f1=quark_distribution(sqrt(e1^2+p.xi*(p1*z)^2),p.mu1,p.T,p.phi1,p.bar1)
        a=c*z; b=sn*sqrt(1-z^2)
        other=0.
        for co in p.azimuth
            z2=a+b*co
            other+=quark_distribution(sqrt(e2^2+p.xi*(p2*z2)^2),p.mu2,p.T,p.phi2,p.bar2)
        end
        total+=weights[j]*f1*other
    end
    return total/length(p.azimuth)
end

# Weight divided by w*pstar^2; this has a finite nonzero incoming-threshold
# limit. In boost coordinates the remaining invariant Jacobian is P dE du.
function _boost_shape(p,w,pstar,e1c,e2c)
    slow=sqrt(min(1.,1+p.xi))
    ymax=sqrt((47+max(0.,(p.mu1+p.mu2)/p.T))/slow)
    x,wx=p.radial
    u,wu=p.direction
    total=0.
    @inbounds for k in eachindex(x)
        y=x[k]*ymax
        d=p.T*y*y
        E=w+d
        P=sqrt(d*(2w+d))
        inner=0.
        for h in eachindex(u)
            e1=(E*e1c+P*pstar*u[h])/w
            e2=E-e1
            p1=sqrt(max(0.,(e1-p.m1)*(e1+p.m1)))
            p2=sqrt(max(0.,(e2-p.m2)*(e2+p.m2)))
            dot=(w*w-p.m1^2-p.m2^2)/2
            c=p1*p2>0 ? clamp((e1*e2-dot)/(p1*p2),-1.,1.) : 1.
            occ=_oriented_pair(p,e1,e2,p1,p2,c)
            inner+=wu[h]*occ*(p.cm ? e1*e2/(e1c*e2c) : 1.)
        end
        total+=wx[k]*y*P*inner
    end
    return ymax*p.T/p.norm*total
end

# For the medium Moller flux the inner energy integral is a log difference.
# For CM its additional E2 moment can also be preintegrated once per species.
# Here it is integrated in thermally scaled coordinates with an independent
# boost representation available as a convergence check.
function _lab_shape(p,w,pstar,e1c,e2c)
    small_ps=pstar < 1e-6
    small_ps && !iszero(p.xi) && return _boost_shape(p,w,pstar,e1c,e2c)
    slow=sqrt(min(1.,1+p.xi))
    ymax=sqrt((47+max(0.,(p.mu1-p.m1)/p.T))/slow)
    x,wx=p.radial
    dot=p.m1*p.m2+(w-p.m1-p.m2)*(w+p.m1+p.m2)/2
    F=w*pstar
    inv_sqrt3=1/sqrt(3.0)
    total=0.
    for k in eachindex(x)
        y=ymax*x[k]; kinetic=p.T*y*y
        e1=p.m1+kinetic
        p1=sqrt(kinetic*(kinetic+2p.m1))
        lo=(dot^2+(p1*p.m2)^2)/(e1*dot+p1*F)
        span=2p1*F/p.m1^2
        if iszero(p.xi)
            f1=quark_distribution(e1,p.mu1,p.T,p.phi1,p.bar1)
            if small_ps
                # Use the exact small-pstar lab limit on the same radial grid to
                # avoid a step discontinuity against _boost_shape at small p_nodes.
                half=0.5*span
                mid=lo+half
                dx=half*inv_sqrt3
                ea=mid-dx; eb=mid+dx
                fa=quark_distribution(ea,p.mu2,p.T,p.phi2,p.bar2)*(p.cm ? ea : 1.)
                fb=quark_distribution(eb,p.mu2,p.T,p.phi2,p.bar2)*(p.cm ? eb : 1.)
                integ=(2p1*w/p.m1^2)*0.5*(fa+fb)
            else
                integ=_moment_tail(lo,p.mu2,p.T,p.roots,p.cm)-_moment_tail(lo+span,p.mu2,p.T,p.roots,p.cm)
            end
            total+=wx[k]*y*f1*integ*(p.cm ? e1/(e1c*e2c) : 1.)
        else
            endy=sqrt(min(span/p.T,(47+max(0.,p.mu2/p.T))/slow))
            v,wv=p.radial
            inner=0.
            for j in eachindex(v)
                z=v[j]*endy
                e2=lo+p.T*z*z
                p2=sqrt(max(0.,(e2-p.m2)*(e2+p.m2)))
                c=p1*p2>0 ? clamp((e1*e2-dot)/(p1*p2),-1.,1.) : 1.
                f=_oriented_pair(p,e1,e2,p1,p2,c)
                inner+=wv[j]*z*f*(p.cm ? e1*e2/(e1c*e2c) : 1.)
            end
            total+=wx[k]*y*(2p.T*endy)*inner
        end
    end
    return total*(p.T*ymax*w/(small_ps ? p.norm : p.norm*pstar))
end

@inline function _pair_kinematics(p,w)
    ps=sqrt(max(0.,(w-p.m1-p.m2)*(w+p.m1+p.m2)*(w-p.m1+p.m2)*(w+p.m1-p.m2)))/(2w)
    return ps,hypot(ps,p.m1),hypot(ps,p.m2)
end

function _pair_shape(p,w)
    ps,e1,e2=_pair_kinematics(p,w)
    return p.boosted || !iszero(p.xi) ? _boost_shape(p,w,ps,e1,e2) : _lab_shape(p,w,ps,e1,e2)
end

struct PairShapeTable{P}
    pair::P
    edges::Vector{Float64}
    values::Vector{NTuple{9,Float64}}
end

const _SHAPE_NODES=ntuple(k->(1-cospi((k-1)/8))/2,9)
@inline function _log_shape_at(v,t)
    top=0.; bot=0.
    @inbounds for k in 1:9
        d=t-_SHAPE_NODES[k]
        abs(d)<=2eps() && return v[k]
        b=(isodd(k) ? 1. : -1.)*((k==1 || k==9) ? 0.5 : 1.)/d
        top+=b*v[k]; bot+=b
    end
    return top/bot
end

function _shape_table(p,cutoff;tol=1e-5)
    w0=p.m1+p.m2
    hi=hypot(p.m1,cutoff)+hypot(p.m2,cutoff)
    edges=[w0]; panels=NTuple{9,Float64}[]
    function build(lo,hi,depth)
        v=ntuple(k->log(_pair_shape(p,lo+(hi-lo)*_SHAPE_NODES[k])),9)
        for j in 1:8
            t=(1-cospi((2j-1)/16))/2
            exact=_pair_shape(p,lo+(hi-lo)*t)
            if !(abs(exp(_log_shape_at(v,t))-exact)<=tol*abs(exact)+1e-15)
                depth < 14 || throw(ArgumentError("incoming pair weight interpolation did not converge"))
                mid=(lo+hi)/2
                build(lo,mid,depth+1); build(mid,hi,depth+1)
                return
            end
        end
        push!(edges,hi); push!(panels,v)
    end
    build(w0,hi,0)
    return PairShapeTable(p,edges,panels)
end

@inline function _shape_at(t::PairShapeTable,w)
    i=clamp(searchsortedlast(t.edges,w),1,length(t.values))
    return exp(_log_shape_at(t.values[i],(w-t.edges[i])/(t.edges[i+1]-t.edges[i])))
end



function _prepare_rate_problem(
    process, quark_params, thermo_params, K_coeffs;
    p_nodes=DEFAULT_P_NODES,
    angle_nodes=DEFAULT_ANGLE_NODES,
    phi_nodes=DEFAULT_PHI_NODES,
    p_grid=nothing, p_w=nothing,
    cos_grid=nothing, cos_w=nothing,
    phi_grid=nothing, phi_w=nothing,
    scale=DEFAULT_SEMI_INF_SCALE,
    density_p_grid=nothing, density_p_w=nothing,
    density_p_nodes=DEFAULT_SEMI_INF_NODES,
    density_scale=DEFAULT_SEMI_INF_SCALE,
    sigma_cutoff=Λ_inv_fm,
    apply_s_domain_cut=true,
    n_sigma_points=DEFAULT_N_SIGMA_POINTS,
    propagator_xi_policy=:match_thermo,
    propagator_quark_params=nothing,
    sigma_cache_policy::Symbol=:invariant_mass,
    sampling_config::InvariantMassSamplingConfig=DEFAULT_INVARIANT_MASS_CONFIG,
    boosted::Bool=false,
)
    _normalize_sigma_cache_policy(sigma_cache_policy)
    qp = normalize_quark_input(quark_params)
    tp = normalize_thermo_input(thermo_params)
    policy = _normalize_propagator_xi_policy(propagator_xi_policy)
    pt = _resolve_propagator_thermo_params(tp, policy)
    pq = _resolve_propagator_quark_params(qp, pt, policy, propagator_quark_params)
    pq = ensure_quark_params_has_A(pq, pt; cos_nodes=DEFAULT_A_COS_NODES, warn_on_auto=false)
    all(n -> n > 0, (p_nodes, angle_nodes, phi_nodes, density_p_nodes, n_sigma_points)) ||
        throw(ArgumentError("quadrature node counts must be positive"))
    all(v -> isfinite(v) && v > 0, (scale, density_scale, tp.T)) && isfinite(tp.ξ) && tp.ξ > -1 ||
        throw(ArgumentError("invariant-mass cache requires positive finite scales/T and xi > -1"))
    apply_s_domain_cut || throw(ArgumentError("invariant-mass sampling requires the physical s-domain cut"))
    cutoff = sigma_cutoff === nothing ? Λ_inv_fm : Float64(sigma_cutoff)
    isfinite(cutoff) && cutoff > 0 || throw(ArgumentError("sigma_cutoff must be positive and finite"))
    for (gn, g, wn, w) in (
        ("p_grid", p_grid, "p_w", p_w),
        ("cos_grid", cos_grid, "cos_w", cos_w),
        ("phi_grid", phi_grid, "phi_w", phi_w),
        ("density_p_grid", density_p_grid, "density_p_w", density_p_w),
    )
        validate_grid_weight_pair("invariant-mass cache", gn, g, wn, w)
    end
    p, pw = p_grid === nothing ? _cached_semi_infinite_momentum_grid(p_nodes, Float64(scale)) : (p_grid, p_w)
    c, cw = cos_grid === nothing ? _cached_interval_grid(-1.0, 1.0, angle_nodes) : (cos_grid, cos_w)
    az, aw = phi_grid === nothing ? _cached_interval_grid(0.0, TWO_PI, phi_nodes) : (phi_grid, phi_w)
    dp, dw = density_p_grid === nothing ?
        _cached_semi_infinite_momentum_grid(density_p_nodes, Float64(density_scale)) : (density_p_grid, density_p_w)
    all(v -> all(isfinite, v), (p, pw, c, cw, az, aw, dp, dw)) &&
        all(v -> all(>(0), v), (pw, cw, aw, dw)) && all(>=(0), p) && all(>=(0), dp) && all(x -> -1 <= x <= 1, c) ||
        throw(ArgumentError("quadrature requires finite nodes, positive weights and physical cosines"))
    incoming_i, incoming_j, outgoing_i, outgoing_j = parse_particles_from_process(process)
    mi, mj, mc, md = (get_mass(s, qp) for s in (incoming_i, incoming_j, outgoing_i, outgoing_j))
    _, lo, hi = _resolve_sigma_support_bounds(mi, mj, mc, md, cutoff, p_grid, p_w)
    lo < hi || throw(ArgumentError("empty invariant mass support: s_bo=$(lo) >= s_up=$(hi)"))
    identity = (
        version=3,
        algorithm=:invariant_mass,
        boosted=boosted,
        process=process,
        outer_quark=_quark_fingerprint(_base_quark_params_without_A(qp)),
        outer_thermo=_thermo_fingerprint(tp),
        propagator_quark=_quark_fingerprint(pq),
        propagator_thermo=_thermo_fingerprint(pt),
        couplings=_fingerprint_value(K_coeffs),
        propagator_xi_policy=policy,
        n_sigma_points=n_sigma_points,
        cutoff=cutoff,
        bounds=(lo, hi),
        momentum=(_s_grid_fingerprint(p), _s_grid_fingerprint(pw)),
        polar=(_s_grid_fingerprint(c), _s_grid_fingerprint(cw)),
        azimuth=(_s_grid_fingerprint(az), _s_grid_fingerprint(aw)),
        density=(_s_grid_fingerprint(dp), _s_grid_fingerprint(dw), angle_nodes),
        sampling=_invariant_sampling_identity(sampling_config),
    )
    outer = (quark_params=qp, thermo_params=tp, np=length(p), nc=length(cw))
    context = (quark_params=pq, thermo_params=pt, K_coeffs=K_coeffs, n_sigma_points=n_sigma_points,
        transfer_map=sampling_config.transfer_map, bounds=(lo, hi))
    return (outer=outer, identity=identity, context=context, sampling=sampling_config, boosted=boosted)
end

function _build_invariant_mass_cache(
    process, problem;
    point_context::Union{Nothing,PointScatteringContext}=nothing,
    us_amplitudes=nothing,
    shapes::Union{Nothing,Dict{Tuple{Float64,Float64,Bool,Float64,Float64,Bool},PairShapeTable}}=nothing,
)
    ctx, cfg = problem.context, problem.sampling
    qp, tp = ctx.quark_params, ctx.thermo_params
    outer_q, outer_t = problem.outer.quark_params, problem.outer.thermo_params
    point = point_context === nothing ? PointScatteringContext(interpolate_static=true) : point_context
    shape_cache = shapes === nothing ? Dict{Tuple{Float64,Float64,Bool,Float64,Float64,Bool},PairShapeTable}() : shapes
    a, b = sqrt.(ctx.bounds)
    i, j, _, _ = parse_particles_from_process(process)
    key = (get_mass(i, outer_q), get_mu(i, outer_q), is_antiquark(i),
        get_mass(j, outer_q), get_mu(j, outer_q), is_antiquark(j))
    tab = get!(shape_cache, key) do
        pair = pair_weight(process, outer_q, outer_t, cfg, problem.outer.np, problem.outer.nc;
            boosted=problem.boosted)
        _shape_table(pair, problem.identity.cutoff; tol=_shape_tolerance(cfg))
    end
    state = (quark_params=qp, thermo_params=tp, K_coeffs=ctx.K_coeffs)
    breaks = Float64[a, b]
    L = Main.Constants_PNJL.Λ_inv_fm
    for m in (qp.m.u, qp.m.d, qp.m.s), w in (2m, 2 * hypot(m, L))
        a < w < b && push!(breaks, w)
    end
    grid = Float64[]
    sort!(unique!(breaks))
    # The numerical u and d gap roots can differ by an ulp. Their threshold
    # interval then contains no representable interior point. Never probe the
    # logarithmic cutoff endpoint when two physical cuts coalesce.
    discover = filter(w -> a + 64 * eps(a) < w < b - 64 * eps(b), breaks)
    edges = Float64[a]
    for w in discover
        w - last(edges) > 64 * eps(w) && push!(edges, w)
    end
    push!(edges, b)
    for (lo, hi) in zip(edges, @view(edges[2:end]))
        for n in 1:127
            push!(grid, (lo + (hi - lo) * sinpi(n / 256)^2)^2)
        end
    end
    # Keep the discovery scan off the singular mass-shell endpoints themselves.
    margin = 2e-10 * max(1.0, b * b)
    filter!(s -> a * a + margin < s < b * b - margin, grid)
    push!(grid, a * a + margin, b * b - margin)
    found = _scattering_feature_grid(process, state, sort!(unique!(grid)))
    for f in found.features
        for d in (-16.0, -4.0, -1.0, 0.0, 1.0, 4.0, 16.0)
            s = f.location + d * f.width
            a * a < s < b * b && push!(breaks, sqrt(s))
        end
    end
    sort!(unique!(breaks))
    ts = merge(tp, (point_scattering=point, split_transfer=true))
    rows = _bound_rows!(us_amplitudes, process, ctx)
    samples = Dict{Float64,Float64}()
    function integrand(w)
        ps, _, _ = _pair_kinematics(tab.pair, w)
        s = w * w
        sig = get!(samples, s) do
            length(samples) < cfg.max_evaluations ||
                throw(ArgumentError("invariant mass evaluation budget exhausted"))
            length(samples) < cfg.max_nodes ||
                throw(ArgumentError("invariant mass node budget exhausted"))
            z = _total_cross_section_core(process, s, qp, ts, ctx.K_coeffs;
                n_points=ctx.n_sigma_points, transfer_map=ctx.transfer_map, us_rows=rows)
            isfinite(z) && z >= 0 || throw(DomainError((s, z), "invalid cross section"))
            z
        end
        return sig * w * ps^2 * _shape_at(tab, w)
    end
    low = _cached_interval_grid(0.0, 1.0, 8)
    high = _cached_interval_grid(0.0, 1.0, 16)
    function rule(lo, hi, quad)
        x, weights = quad
        acc = 0.0
        h = hi - lo
        for j in eachindex(x)
            w = lo + h * sinpi(x[j] / 2)^2
            acc += weights[j] * sinpi(x[j]) * integrand(w)
        end
        return acc * (π * h / 2)
    end
    function cell(lo, hi, depth)
        coarse = rule(lo, hi, low)
        fine = rule(lo, hi, high)
        return (; lo, hi, depth, value=fine, error=2 * abs(coarse - fine))
    end
    cells = [cell(lo, hi, 0) for (lo, hi) in zip(breaks, @view(breaks[2:end])) if hi - lo > 16 * eps(hi)]
    isempty(cells) && throw(ArgumentError("empty invariant mass support"))
    # Allocate the rate's total budget to the largest remaining absolute defect.
    # Never accept a depth/budget exit.
    rate = sum(c -> c.value, cells)
    err = sum(c -> c.error, cells)
    while err > cfg.atol + cfg.rtol * abs(rate)
        j = argmax([c.error for c in cells])
        worst = cells[j]
        lo, hi, depth = worst.lo, worst.hi, worst.depth
        depth < min(24, cfg.max_rounds) && length(cells) < cfg.max_nodes ||
            throw(ArgumentError("invariant mass interval failed to converge: $process $lo $hi"))
        mid = (lo + hi) / 2
        cells[j] = cell(lo, mid, depth + 1)
        push!(cells, cell(mid, hi, depth + 1))
        rate = sum(c -> c.value, cells)
        err = sum(c -> c.error, cells)
    end
    ns = sort!(collect(keys(samples)))
    table = SigmaSampleTable(ns, [samples[s] for s in ns])
    stats = (
        evaluations=length(ns),
        nodes=length(ns),
        feature_count=length(found.features),
        reason="invariant_mass_gauss",
        weight_nodes=8 * length(tab.values) + 1,
    )
    return InvariantMassRateCache(process, table, rate, err, problem.identity, ctx, stats)
end

"""Build an invariant-mass rate cache; failure to reach the requested budget throws."""
function build_invariant_mass_cache(process::Symbol, quark_params, thermo_params, K_coeffs; kwargs...)
    problem = _prepare_rate_problem(process, quark_params, thermo_params, K_coeffs; kwargs...)
    return _build_invariant_mass_cache(process, problem)
end

function _invariant_mass_average(process, qp, tp, kc, cache; kwargs...)
    problem = _prepare_rate_problem(process, qp, tp, kc; kwargs...)
    if cache === nothing
        cache = _build_invariant_mass_cache(process, problem)
    elseif !(cache isa InvariantMassRateCache)
        throw(ArgumentError("invariant-mass sampling requires an InvariantMassRateCache"))
    elseif !isequal(cache.identity, problem.identity)
        throw(ArgumentError("invariant-mass cache context or quadrature/error budget changed; rebuild the cache"))
    end
    return cache.rate
end

"""Query a cross section on the cached physical support.

Returns 0.0 outside the physical s-domain bounds. Inside the bounds, evaluates
`total_cross_section` directly with `split_transfer=true` (or returns the exact
recorded sample when `direct=false` hits a sampled node).
"""
function get_sigma(cache::InvariantMassRateCache, s::Float64; direct::Bool=true)
    isfinite(s) || throw(ArgumentError("s must be finite"))
    ctx = cache.context
    first(ctx.bounds) < s < last(ctx.bounds) || return 0.0
    if !direct
        idx = searchsortedfirst(cache.table.nodes, s)
        if idx <= length(cache.table.nodes) && cache.table.nodes[idx] == s
            return cache.table.sigma[idx]
        end
    end
    tp = merge(ctx.thermo_params, (split_transfer=true,))
    value = total_cross_section(cache.process, s, ctx.quark_params, tp, ctx.K_coeffs;
        n_points=ctx.n_sigma_points, transfer_map=get(ctx, :transfer_map, :affine))
    isfinite(value) && value >= 0 || throw(DomainError((s, value), "invalid direct cross section"))
    return value
end

export InvariantMassSamplingConfig, DEFAULT_INVARIANT_MASS_CONFIG, SigmaSampleTable,
       InvariantMassRateCache, build_invariant_mass_cache, get_sigma, real_axis_feature_seeds
