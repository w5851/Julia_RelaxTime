# Included by PolarizationCache. Four interior samples define each local cubic;
# the knots need not have a finite value (the sharp regulator has cut ends).
struct StaticLoopCell
    lo::Float64
    hi::Float64
    values::NTuple{4,ComplexF64}
    direct::Bool
end

@inline function _cubic4(v,t)
    x=4t-0.5
    a=x-1; b=x-2; c=x-3
    return (-a*b*c*v[1]+3x*b*c*v[2]-3x*a*c*v[3]+x*a*b*v[4])/6
end

function _static_loop_table(f,m1,m2,Λ)
    # At lambda=0 the logarithmic root is at p=|m1²-m2²-k²|/(2k).
    # It reaches p=0 or p=Λ on either of the two ordered lines.
    upper=2Λ
    lower=1e-4
    edges=Float64[lower,upper]
    for d in (m1^2-m2^2,m2^2-m1^2)
        d>0 && push!(edges,sqrt(d))
        if Λ^2+d>=0
            for x in (abs(Λ-sqrt(Λ^2+d)),Λ+sqrt(Λ^2+d))
                lower<x<upper && push!(edges,x)
            end
        end
    end
    sort!(unique!(filter!(x->lower<=x<=upper,edges)))
    cells=StaticLoopCell[]
    function build(a,b,depth)
        h=b-a
        v=ntuple(i->f(a+h*((2i-1)/8)),4)
        ok=all((0.015625,0.25,0.5,0.75,0.984375)) do t
            exact=f(a+h*t)
            abs(_cubic4(v,t)-exact)<=3e-9*(1+abs(exact))
        end
        if ok || depth==10
            push!(cells,StaticLoopCell(a,b,v,!ok))
        else
            c=a+h/2
            build(a,c,depth+1);build(c,b,depth+1)
        end
    end
    for (a,b) in zip(edges,@view(edges[2:end]))
        build(a,b,0)
    end
    return cells
end

@inline function _lookup_static(cells,k)
    isempty(cells) && return nothing
    first(cells).lo<k<last(cells).hi || return nothing
    l=1; r=length(cells)
    while l<r
        mid=(l+r)>>>1
        if k>cells[mid].hi
            l=mid+1
        else
            r=mid
        end
    end
    c=cells[l]
    (c.direct || k==c.lo || k==c.hi) && return nothing
    z=_cubic4(c.values,(k-c.lo)/(c.hi-c.lo))
    return real(z),imag(z)
end
