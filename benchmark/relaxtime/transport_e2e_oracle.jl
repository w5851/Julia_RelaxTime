# Independent heat integral for the end-to-end panel. Use the explicitly
# stacked benchmark environment for QuadGK; never load it in production.
push!(LOAD_PATH,normpath(joinpath(@__DIR__,"..")))
using QuadGK
const ORACLE_AS = Main.AverageScatteringRate

# Laboratory energies and a direct average over two rotations, with no
# Legendre expansion or tabulation of angular occupations.
function oracle_shape(p,w,np,nd,na)
    ps,e1c,e2c=ORACLE_AS._pair_kinematics(p,w)
    x,wx=ORACLE_AS._cached_interval_grid(0.,1.,np)
    z,wz=ORACLE_AS._cached_interval_grid(0.,1.,nd)
    cs=[cospi((2j-1)/na) for j in 1:na]
    T=p.T; slow=sqrt(min(1.,1+p.xi)); F=w*ps
    dot=p.m1*p.m2+(w-p.m1-p.m2)*(w+p.m1+p.m2)/2
    y1max=sqrt((52+max(0.,(p.mu1-p.m1)/T))/slow)
    acc=0.
    for k in eachindex(x)
        y=y1max*x[k]; ek=T*y^2
        e1=p.m1+ek; p1=sqrt(ek*(ek+2p.m1))
        lo=(dot^2+(p1*p.m2)^2)/(e1*dot+p1*F)
        span=2p1*F/p.m1^2
        f1=map(z) do u
            ORACLE_AS.quark_distribution(sqrt(e1^2+p.xi*(p1*u)^2),p.mu1,T,p.phi1,p.bar1)
        end
        # Integrate (dE2/span) to retain the exact finite threshold limit.
        dE=min(span,T*(52+max(0.,p.mu2/T))/slow)
        inner=0.
        @inbounds for j in eachindex(x)
            e2=lo+dE*x[j]^2
            p2=sqrt(max(0.,(e2-p.m2)*(e2+p.m2)))
            c=p1*p2>0 ? clamp((e1*e2-dot)/(p1*p2),-1.,1.) : 1.
            oc=0.
            if p.xi==0
                oc=f1[1]*ORACLE_AS.quark_distribution(e2,p.mu2,T,p.phi2,p.bar2)
            else
                st=sqrt(max(0.,1-c*c))
                for h in eachindex(z)
                    zc=c*z[h]; zs=st*sqrt(1-z[h]^2)
                    av=0.
                    for ca in cs
                        du=zc+zs*ca
                        av+=ORACLE_AS.quark_distribution(sqrt(e2^2+p.xi*(p2*du)^2),p.mu2,T,p.phi2,p.bar2)
                    end
                    oc+=wz[h]*f1[h]*av/na
                end
            end
            inner+=2wx[j]*x[j]*oc*(p.cm ? e1*e2/(e1c*e2c) : 1.)
        end
        acc+=wx[k]*y*inner*(iszero(span) ? 1. : dE/span)*(2p1*w/p.m1^2)
    end
    return T*y1max*w/p.norm*acc
end

# Independent interpolation in log W: local four-point uniform cubic in w,
# doubling until the half-step holdouts converge. No candidate weight table,
# cosine outer rule or its error estimator is used here.
function oracle_table(p,cutoff,np,nd,na,tol)
    lo=p.m1+p.m2; hi=hypot(p.m1,cutoff)+hypot(p.m2,cutoff)
    sample(w)=log(oracle_shape(p,w,np,nd,na))
    vals=sample.(range(lo,hi;length=17))
    for depth in 0:10
        n=length(vals)-1; step=(hi-lo)/n
        function at(w)
            u=(w-lo)/step; i=clamp(floor(Int,u),1,n-2); t=u-i
            a,b,c,d=vals[i],vals[i+1],vals[i+2],vals[i+3]
            return exp(-t*(t-1)*(t-2)*a/6+(t+1)*(t-1)*(t-2)*b/2-
                       (t+1)*t*(t-2)*c/2+(t+1)*t*(t-1)*d/6)
        end
        mid=lo .+ ((1:n).-0.5).*step
        exact=sample.(mid)
        maximum(abs.(at.(mid)./exp.(exact).-1))<tol && return at
        interp=Vector{Float64}(undef,2n+1)
        interp[1:2:end]=vals;interp[2:2:end]=exact; vals=interp
    end
    error("oracle heat-weight table did not converge")
end

function oracle_transport(rt,eq,tf,mf;xi,compute_bulk,on_channel)
    fine=endswith(rt.profile.id,"_oracle_dense")
    state=PANEL_SP.point_state(rt.profile,eq,tf,mf;xi)
    qp,tp,kc=state.quark_params,state.thermo_params,state.K_coeffs
    shapes=Dict(); rows=NamedTuple[]; rates=Dict{Symbol,Float64}()
    for proc in Main.RelaxTime.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU
        t=@timed begin
            i,j,c,d=ORACLE_AS.parse_particles_from_process(proc)
            m1,m2,m3,m4=map(f->ORACLE_AS.get_mass(f,qp),(i,j,c,d))
            cut=rt.sigma_cutoff; _,aa,bb=ORACLE_AS._resolve_sigma_support_bounds(m1,m2,m3,m4,cut,nothing,nothing)
            a,b=sqrt(aa),sqrt(bb)
            key=map(f->(ORACLE_AS.get_mass(f,qp),ORACLE_AS.get_mu(f,qp),ORACLE_AS.is_antiquark(f)),(i,j))
            pair,shape=get!(shapes,key) do
                p=ORACLE_AS.pair_weight(proc,qp,tp,rt.profile.sampling,96,48;boosted=true)
                (p,oracle_table(p,cut,fine ? 96 : 72,fine ? 12 : 9,fine ? 24 : 18,fine ? 3e-6 : 1.2e-5))
            end
            # Geometric one-sided offsets resolve threshold peaks even without
            # a denominator sign change. A separate uniform scan finds interior poles.
            cuts=[a,b]
            for m in (qp.m.u,qp.m.s)
                for w in (2m,2hypot(m,cut))
                    a+1e-11<w<b-1e-11 && push!(cuts,w)
                end
            end
            sort!(unique!(cuts))
            scan=collect(range(aa+1e-9,bb-1e-9;length=fine ? 641 : 401))
            found=ORACLE_AS._scattering_feature_grid(proc,state,scan)
            endpoints=copy(cuts)
            for (l,r) in zip(cuts,@view(cuts[2:end])), k in (2,4,6,8,10)
                h=(r-l)*10.0^-k
                push!(endpoints,l+h,r-h)
            end
            for f in found.features, v in (-8.,-2.,0.,2.,8.)
                s=f.location+v*f.width
                aa<s<bb && push!(endpoints,sqrt(s))
            end
            sort!(unique!(endpoints)); n=Ref(0)
            # This reference calls the direct loop path, with no static 1D table.
            ctx=Main.RelaxTime.PolarizationCache.PointScatteringContext()
            pt=merge(tp,(point_scattering=ctx,split_transfer=true,))
            function integrand(w)
                n[]+=1
                ps,_,_=ORACLE_AS._pair_kinematics(pair,w)
                sig=ORACLE_AS.total_cross_section(proc,w*w,qp,pt,kc;n_points=rt.profile.tau_integral.t_nodes)
                isfinite(sig) && sig>=0 || error("invalid oracle cross section")
                return w*ps^2*shape(w)*sig
            end
            tol=fine ? 2e-6 : 9e-6
            val,err=quadgk(integrand,endpoints...;rtol=tol,atol=1e-12,maxevals=180000)
            err<=max(tol*abs(val),1e-12) || error("independent quadrature budget exhausted")
            (;rate=val,estimated_error=err,evaluations=n[],feature_count=length(found.features))
        end
        rates[proc]=t.value.rate
        row=merge((channel=String(proc),seconds=t.time,allocated_bytes=t.bytes),t.value)
        push!(rows,row);on_channel(row)
    end
    result=Main.Models.TransportWorkflow.solve_transport_from_equilibrium(eq,tf,mf;xi,
        compute_tau=true,compute_bulk,K_coeffs=kc,tau_kwargs=(existing_rates=rates,),
        p_num=rt.profile.background.p_nodes,t_num=rt.profile.background.cos_nodes,
        workflow_cache=rt.workflow_cache,transport_config=rt.transport_config)
    ks=Main.RelaxTime.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU
    return merge(result,(rates=NamedTuple{ks}(Tuple(rates[k] for k in ks)),sampling_diagnostics=rows))
end
