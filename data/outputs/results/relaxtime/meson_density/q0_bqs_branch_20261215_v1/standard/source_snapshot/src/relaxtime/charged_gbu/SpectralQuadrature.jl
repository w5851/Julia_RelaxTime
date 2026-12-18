"""Boundaries and breakpoints of the regulated two-line cut."""
function cut_panels(g)
    q,a,b=g.q_inv_fm,g.m1_inv_fm,g.m2_inv_fm
    upper=hypot(a,g.thermal_cutoff_inv_fm)+hypot(b,g.thermal_cutoff_inv_fm)
    edges=Float64[-upper,0.,upper,g.mu1_inv_fm-g.mu2_inv_fm]
    for e in (hypot(q,a+b),hypot(q,a-b))
        e<upper && append!(edges,[-e,e])
    end
    for cutoff in (g.vacuum_cutoff_inv_fm,g.thermal_cutoff_inv_fm)
        q<2cutoff || continue
        s=_spectral_two_line_support(q,a,b,cutoff)
        for e in (s.pair...,s.landau...)
            -upper<e<upper && append!(edges,[-e,e])
        end
        for (p,r) in ((cutoff,cutoff),(cutoff,abs(cutoff-q)),(abs(cutoff-q),cutoff)),
                si in (-1,1),ti in (-1,1)
            e=si*hypot(a,p)-ti*hypot(b,r)
            -upper<e<upper && push!(edges,e)
        end
    end
    filter!(x->-upper<=x<=upper,edges)
    return sort!(unique!(edges))
end

"""Integrate cut panels with a sine-squared map to resolve endpoint cusps."""
function mapped_integral(f,edges;nodes=48)
    nodes>=8 && length(edges)>=2 && all(isfinite,edges) && all(diff(edges).>0) ||
        throw(ArgumentError("ordered panels and nodes>=8 required"))
    ts,ws=gauleg(0.,1.,nodes)
    total=0.0im
    for j in 1:length(edges)-1
        a,b=edges[j],edges[j+1]
        for (t,w) in zip(ts,ws)
            # sin^2 avoids subtractive loss at a square-root endpoint.
            x=a+(b-a)*sinpi(t/2)^2
            value=if !(a<x<b) || min(x-a,b-x)<8eps(max(abs(a),abs(b),1.))
                setprecision(128) do
                    xx=BigFloat(a)+(BigFloat(b)-BigFloat(a))*sinpi(BigFloat(t)/2)^2
                    a<xx<b || throw(ArgumentError("mapped panel has an unrepresentable wide ordinate"))
                    f(xx)
                end
            else
                f(x)
            end
            isfinite(value) || throw(ArgumentError("nonfinite mapped integrand"))
            total+=w*(b-a)*pi/2*sinpi(t)*ComplexF64(value)
        end
    end
    return total
end

"""PV/retarded boundary using the original cut, not interpolated ordinates."""
function mapped_cauchy(rho,edges,z;nodes=48)
    isfinite(z) && imag(z)>=0 || throw(ArgumentError("closed UHP required"))
    left,right=first(edges),last(edges)
    x=real(z)
    interior=left<x<right
    # At a global endpoint only a genuinely vanishing one-sided cut is allowed.
    r=interior ? rho(x) : 0.
    ps=copy(edges)
    interior && push!(ps,x)
    sort!(unique!(ps))
    integrand(t)=t isa BigFloat ? (rho(t)-(interior ? rho(BigFloat(x)) : 0))/(t-Complex{BigFloat}(z)) : (rho(t)-r)/(t-z)
    value=mapped_integral(integrand,ps;nodes=nodes)
    if r!=0
        lg=imag(z)>0 ? log(complex(right)-z)-log(complex(left)-z) :
            complex(log(abs((right-x)/(left-x))),pi)
        value+=r*lg
    end
    return value/pi
end

"""Numerical argument-principle count on a rectangle."""
function contour_count(f, left, right, bottom, top; nodes=128, boundary_tol=1e-9,max_nodes=2048)
    all(isfinite, (left,right,bottom,top)) && left < right && bottom < top && 8<=nodes<=max_nodes ||
        throw(ArgumentError("invalid counting rectangle"))
    function one(n)
        corners = ComplexF64[left+bottom*im,right+bottom*im,right+top*im,left+top*im]
        zs = ComplexF64[]
        for j in 1:4
            a,b = corners[j],corners[mod1(j+1,4)]
            # Cluster near the real-axis crossing without shrinking the counting domain.
            knots = real(a)==real(b) && imag(a)*imag(b)<0 ? [a,complex(real(a),0.0),b] : [a,b]
            for k in 1:length(knots)-1
                m = length(knots)==2 ? n : k==1 ? div(n,2) : n-div(n,2)
                start,stop = knots[k],knots[k+1]
                append!(zs,[start+(stop-start)*(1-cospi(t/m))/2 for t in 0:m-1])
            end
        end
        values = f.(zs)
        all(isfinite, values) || return (winding=NaN, max_step=Inf, minimum=0.0)
        increments = [angle(values[mod1(j+1,length(values))]/values[j]) for j in eachindex(values)]
        return (winding=sum(increments)/(2pi),max_step=maximum(abs,increments),minimum=minimum(abs,values))
    end
    n=nodes
    a,b = one(n),one(2n)
    function verdict(a,b)
        safe = all(isfinite, (a.winding,b.winding)) && min(a.minimum,b.minimum)>boundary_tol &&
            max(a.max_step,b.max_step)<pi/2
        count = safe ? round(Int,b.winding) : -1
        passed = safe && count >= 0 && abs(a.winding-count)<1e-7 && abs(b.winding-count)<1e-7
        return count,passed
    end
    count,passed=verdict(a,b)
    while !passed && n<max_nodes && min(a.minimum,b.minimum)>boundary_tol
        n*=2
        a,b=b,one(2n)
        count,passed=verdict(a,b)
    end
    return (count=count,passed=passed,coarse_winding=a.winding,fine_winding=b.winding,
        max_step=max(a.max_step,b.max_step),boundary_minimum=min(a.minimum,b.minimum),nodes_per_edge=2n)
end
