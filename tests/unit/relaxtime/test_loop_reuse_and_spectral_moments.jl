using Test
isdefined(Main,:RelaxTime) || Base.include(Main,joinpath(@__DIR__,"../../../src/relaxtime/RelaxTime.jl"))

@testset "Closed occupation integral including the Fermi sea and infinite tail" begin
    C = Main.RelaxTime.ChargedGBU
    for anti in (false,true), mu in (-1.6,.45,1.6), hi in (1.1,5.,Inf)
        T,lo = .7,.35
        a,b,u = anti ? (.4,.3,-mu) : (.3,.4,mu)
        value = C._occupation_range(lo,hi,mu,T,.3,.4,anti)
        wide = C._occupation_range(big(lo),big(hi),big(mu),big(T),big(.3),big(.4),anti)
        @test value ≈ wide atol=2e-15
        for nodes in (96,256)
            direct = C.thermal_range(lo,hi,T;nodes) do E
                z = exp((u-E)/T)
                (a*z+2b*z^2+z^3)/(1+3a*z+3b*z^2+z^3)
            end
            @test value ≈ direct atol=1e-12 rtol=0
        end
    end
end

@testset "Far Cauchy moments against uncompressed real PV and UHP cells" begin
    C = Main.RelaxTime.ChargedGBU
    bg=(m=(u=1.1,d=1.3,s=1.9),mu=(u=0.2,d=0.3,s=0.1),T=0.8,Phi=0.3,PhiBar=0.4,vacuum=2.5)
    p = C.profile(C.kernel(bg,:K_plus,.6);mesh=128)
    for z in (p.kernel.threshold, -p.kernel.landau, .62, p.left[129], .1im, .8+1e-6im,-3.0 + .6im)
        r = isreal(z) ? C.residual_cut(p,z) : 0.
        full = C._near_cauchy(p,1,length(p.left),z,r)/pi
        tail = sum(p.tailpositive[j]/(p.tailx[j]-z)+p.tailnegative[j]/(-p.tailx[j]-z)
                   for j in eachindex(p.tailx))
        @test C._profile_integral(p,z,r) ≈ full+tail atol=1e-11 rtol=1e-11
    end
end

@testset "Mass loop reuse is local to the background and independent of width" begin
    P = Main.RelaxTime.PolarizationAniso
    tp=(T=.9,Φ=.33,Φbar=.41)
    for (m,mp,mu,mup,ns) in ((1.,1.,.1,.1,0),(1.,1.7,.1,.1,1),(1.,1.7,.1,-.2,1)),
            xi in (0.,-.3,.4), k in (0.,.8)
        cache = P.mass_loop_cache(k,m,mp,mu,mup,tp,xi)
        for w in (.61,2.25,3.1,5.1,.61,1.15), g in (.01,.03), channel in (:P,:S)
            args = (channel,w,g,k,m,mp,mu,mup,tp.T,tp.Φ,tp.Φbar,xi,-2.1,-3.1,ns)
            direct = P.polarization_with_width(args...)
            for actual in (P.polarization_with_width(args...;_cache=cache),
                           P.polarization_with_width(args...;_combine=true))
                @test all(isapprox.(actual,direct;atol=5e-13,rtol=5e-13))
            end
        end
    end
end
