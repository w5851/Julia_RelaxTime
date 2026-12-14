using Test
if !isdefined(Main,:RelaxTime)
    include(joinpath(@__DIR__,"..","..","..","src","relaxtime","RelaxTime.jl"))
end

@testset "Continuous thermal measure: laboratory and boost coordinates" begin
    as=Main.RelaxTime.AverageScatteringRate
    for (phi,bar) in ((0.4,0.63),(1.,1.),(0.,0.)), mu in (-0.8,1.9)
        r=as._occupation_roots(phi,bar)
        lo,hi,T=0.36,3.,0.55
        x,wx=as._cached_interval_grid(lo,hi,80)
        for moment in (false,true)
            v=sum(w*as.quark_distribution(e,mu,T,phi,bar)*(moment ? e : 1.) for (e,w) in zip(x,wx))
            got=as._moment_tail(lo,mu,T,r,moment)-as._moment_tail(hi,mu,T,r,moment)
            @test got ≈ v rtol=2e-12
        end
    end
    q=(m=(u=0.7,d=0.7,s=1.68),μ=(u=0.52,d=0.52,s=0.26))
    for flux in (:cm,:medium_moller), xi in (0.,-0.3,0.37)
        t=(T=0.78,Φ=0.54,Φbar=0.64,ξ=xi)
        cfg=as.InvariantMassSamplingConfig(relative_velocity=flux)
        pair=as.pair_weight(:usbar_to_usbar,q,t,cfg,64,40)
        exact=as.pair_weight(:usbar_to_usbar,q,t,cfg,76,48;boosted=true)
        for h in (1e-6,0.21,2.8)
            w=pair.m1+pair.m2+h
            @test as._pair_shape(pair,w) ≈ as._pair_shape(exact,w) rtol=3e-5
        end
    end
end

@testset "Shared scalar and pseudoscalar loop; light/strange exchange" begin
    rt=Main.RelaxTime
    for xi in (0.,-0.3,0.32), dir in (:aligned,:sphere_average), (w,k) in ((0.37,0.81),(0.58,1.42))
        args=(w,k,0.71,1.75,0.28,0.28,0.86,0.51,0.6,xi)
        ctx=rt.PolarizationCache.PointScatteringContext(interpolate_static=true)
        for channel in (:S,:P)
            direct=rt.PolarizationAniso.polarization_aniso(channel,args...,-11.3,-8.7,1;b0_direction=dir)
            fast=rt.PolarizationCache.point_polarization(ctx,channel,args...,-11.3,-8.7,1,dir)
            @test complex(fast...) ≈ complex(direct...) rtol=1e-11 atol=1e-12
        end
    end
end

@testset "Invariant-mass cache binds physical inputs, quadrature and accuracy" begin
    as=Main.RelaxTime.AverageScatteringRate
    rt=Main.RelaxTime
    tp=(T=0.9,Φ=0.4,Φbar=0.55,ξ=0.27)
    qp0=(m=(u=0.73,d=0.73,s=1.51),μ=(u=0.2,d=0.2,s=0.5))
    av=rt.AFieldBuilder.build_A_triplet(qp0,tp;cos_nodes=4)
    qp=merge(qp0,(A=av,))
    gu=rt.EffectiveCouplings.calculate_G_from_A(av.u,qp.m.u)
    gs=rt.EffectiveCouplings.calculate_G_from_A(av.s,qp.m.s)
    kc=rt.EffectiveCouplings.calculate_effective_couplings(Main.Constants_PNJL.G_fm2,
        Main.Constants_PNJL.K_fm5,gu,gs)
    process=:us_to_us
    cfg=as.InvariantMassSamplingConfig(rtol=1e-3)
    options=(p_nodes=4,angle_nodes=3,phi_nodes=5,n_sigma_points=4,sigma_cutoff=2.0,sampling_config=cfg)
    @testset "Exact transfer reuse does not alias charge-dependent blocking" begin
        cs = rt.TotalCrossSection
        pair = cs._us_amplitudes()
        anti = :ubarsbar_to_ubarsbar
        context = as._prepare_rate_problem(process, qp, tp, kc; options...).context
        @test cs._bound_rows!(pair, anti, context) === nothing
        @test cs._bound_rows!(pair, process, context) === pair
        @test cs._bound_rows!(pair, :ss_to_ss, context) === nothing
        @test cs._bound_rows!(pair, anti, merge(context, (n_sigma_points=8,))) === nothing
        @test cs._bound_rows!(pair, anti, merge(context, (transfer_map=:cubic,))) === nothing
        @test cs._bound_rows!(pair, anti, merge(context, (thermo_params=merge(tp, (ξ=-0.3,)),))) === nothing
        @test cs._bound_rows!(pair, anti, context) === pair
        s = 9.5
        direct(k, w=s) = cs.total_cross_section(k, w, qp, tp, kc; n_points=4)
        paired(k, w=s) = cs._total_cross_section_core(k, w, qp, tp, kc; n_points=4, us_rows=pair)
        @test paired(process) === direct(process)
        @test length(pair.rows[s]) == 4
        @test direct(anti) != direct(process)
        @test paired(anti) === direct(anti)
        @test paired(anti, nextfloat(s)) === direct(anti, nextfloat(s))
        # Trap approximate hits, partially filled rows and capacity overflow.
        t0 = pair.rows[s][1][1]
        pair.rows[s][1] = (nextfloat(t0), NaN)
        @test paired(anti) === direct(anti)
        pop!(pair.rows[s])
        @test paired(anti) === direct(anti)
        pair.remaining = 0
        @test paired(process, 10.0) === direct(process, 10.0)
        @test !haskey(pair.rows, 10.0)
    end
    cache=as.build_invariant_mass_cache(process,qp,tp,kc;options...)
    @test cache.statistics.reason=="invariant_mass_gauss"
    @test cache.estimated_error<=cfg.atol+cfg.rtol*cache.rate
    @test cache.rate>0
    @test cache.identity.sampling.relative_velocity === :cm
    @test as.InvariantMassSamplingConfig(relative_velocity="medium_moller").relative_velocity === :medium_moller
    @test as.average_scattering_rate(process,qp,tp,kc;options...,cs_cache=cache,
        sigma_cache_policy=:invariant_mass)==cache.rate
    @test as.average_scattering_rate(process,qp0,tp,kc;options...,cs_cache=cache,
        sigma_cache_policy=:invariant_mass)==cache.rate

    direct=s->rt.TotalCrossSection.total_cross_section(process,s,qp,merge(tp,(split_transfer=true,)),kc;n_points=4)
    mid_idx=length(cache.table.nodes)÷2
    middle=cache.table.nodes[mid_idx]
    @test as.get_sigma(cache,middle;direct=false)==cache.table.sigma[mid_idx]
    @test as.get_sigma(cache,middle;direct=true)==direct(middle)
    @test cache.context.transfer_map === :affine
    cubic_cfg = as.InvariantMassSamplingConfig(rtol=cfg.rtol, transfer_map=:cubic)
    alt = merge(options, (sampling_config=cubic_cfg,))
    @test_throws ArgumentError as.average_scattering_rate(process,qp,tp,kc;
        alt...,cs_cache=cache,sigma_cache_policy=:invariant_mass)
    cubic = as.build_invariant_mass_cache(process,qp,tp,kc;alt...)
    @test cubic.identity.sampling.transfer_map === cubic.context.transfer_map === :cubic
    j = length(cubic.table.nodes) ÷ 2
    s = cubic.table.nodes[j]
    exact = rt.TotalCrossSection.total_cross_section(process,s,qp,merge(tp,(split_transfer=true,)),kc;
        n_points=4, transfer_map=:cubic)
    @test exact == as.get_sigma(cubic,s;direct=true)
    # Table construction (unlike the direct API) interpolates static loops.
    # Check both paths bit-for-bit with their own scattering context.
    point = as.PointScatteringContext(interpolate_static=true)
    sampled = rt.TotalCrossSection.total_cross_section(process,s,qp,
        merge(tp,(split_transfer=true,point_scattering=point)),kc;n_points=4,transfer_map=:cubic)
    @test sampled == as.get_sigma(cubic,s;direct=false) == cubic.table.sigma[j]
    @test exact != direct(s)
    @test_throws ArgumentError as.InvariantMassSamplingConfig(transfer_map=:quadratic)
    @test as.get_sigma(cache,first(cache.context.bounds))==0
    @test as.get_sigma(cache,last(cache.context.bounds))==0
    before=copy(cache.table.sigma)
    outside=(first(cache.context.bounds)+first(cache.table.nodes))/2
    @test as.get_sigma(cache,outside;direct=false)>=0
    @test as.get_sigma(cache,outside;direct=true)>=0
    @test cache.table.sigma==before

    for changed in ((p_nodes=5,),(angle_nodes=4,),(phi_nodes=6,),
        (density_p_nodes=48,),(scale=5.0,),(density_scale=5.0,),
        (n_sigma_points=6,),(sigma_cutoff=2.1,),
        (sampling_config=as.InvariantMassSamplingConfig(rtol=5e-4),))
        @test_throws ArgumentError as.average_scattering_rate(process,qp,tp,kc;
            merge(options,changed)...,cs_cache=cache,sigma_cache_policy=:invariant_mass)
    end
    for changed in (merge(tp,(T=0.91,)),merge(tp,(ξ=0.28,)),merge(tp,(Φbar=0.54,)))
        @test_throws ArgumentError as.average_scattering_rate(process,qp,changed,kc;
            options...,cs_cache=cache,sigma_cache_policy=:invariant_mass)
    end
    changed_q=merge(qp,(A=merge(qp.A,(u=qp.A.u+1e-3,)),))
    @test_throws ArgumentError as.average_scattering_rate(process,changed_q,tp,kc;
        options...,cs_cache=cache,sigma_cache_policy=:invariant_mass)
    @test_throws ArgumentError as.average_scattering_rate(:ud_to_ud,qp,tp,kc;
        options...,cs_cache=cache,sigma_cache_policy=:invariant_mass)
    @test as.average_scattering_rate(process,qp,tp,kc;options...,cs_cache=cache)==cache.rate
    @test_throws ArgumentError as.average_scattering_rate(process,qp,tp,kc;
        merge(options,(sampling_config=as.InvariantMassSamplingConfig(
            relative_velocity=:medium_moller),))...,
        cs_cache=cache,sigma_cache_policy=:invariant_mass)
    for bad_policy in (:thermal_weighted,:default,:validated_anchored)
        @test_throws ArgumentError as.average_scattering_rate(process,qp,tp,kc;
            options...,cs_cache=cache,sigma_cache_policy=bad_policy)
    end
    @test_throws ArgumentError as.average_scattering_rate(process,qp,tp,kc;
        options...,cs_cache=cache,sigma_cache_policy=:invariant_mass,interpolation_mode=:linear)
    @test_throws ArgumentError as.build_invariant_mass_cache(process,qp,tp,kc;
        merge(options,(sampling_config=as.InvariantMassSamplingConfig(max_evaluations=1),))...)
    @test_throws ArgumentError as.InvariantMassSamplingConfig(rtol=0,atol=0)
    @test_throws ArgumentError as.InvariantMassSamplingConfig(max_rounds=0)

    existing=Dict(p=>0.5 for p in rt.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU if p!=process)
    densities=(u=0.6,d=0.6,s=0.2,ubar=0.3,dbar=0.3,sbar=0.1)
    answer=rt.RelaxationTime.relaxation_times(qp,tp,kc;densities=densities,
        existing_rates=existing,cs_caches=Dict(process=>cache),options...,
        sigma_cache_policy=:invariant_mass)
    @test answer.rates.us_to_us==cache.rate
    @test answer.tau.u==1/rt.RelaxationTime.relaxation_rates(densities,answer.rates).u
end

@testset "Known regulator singularities split feature discovery" begin
    as=Main.RelaxTime.AverageScatteringRate
    grid=[0.0,0.2,0.5,1.0,1.5,2.0]
    visited=Float64[]
    denominator=s->begin
        push!(visited,s)
        s==1 && error("singular endpoint must not be evaluated")
        complex(log(abs(s-1))+8,1e-3)
    end
    found=as.real_axis_feature_seeds(denominator,grid;breakpoints=[1.0])
    @test all(!=(1.0),visited)
    for root in (1-exp(-8),1+exp(-8))
        @test any(r->isapprox(r.location,root;atol=1e-12),found.features)
    end
    @test all(r->abs(r.location-1)>1e-5,found.features)
    pole=as.real_axis_feature_seeds(s->complex((s-0.3)/(s-1),1e-4),grid;breakpoints=[1.0])
    @test length(pole.features)==1
    @test isapprox(only(pole.features).location,0.3;atol=1e-12)
    @test all(isfinite,pole.seeds)
end

@testset "Isotropic lab pair shape is continuous across pstar=1e-6 at coarse p_nodes" begin
    as = Main.RelaxTime.AverageScatteringRate
    q = (m=(u=0.73, d=0.73, s=1.51), μ=(u=0.2, d=0.2, s=0.5))
    t = (T=0.9, Φ=0.4, Φbar=0.55, ξ=0.0)
    for vel in (:cm, :medium_moller)
        cfg = as.InvariantMassSamplingConfig(rtol=1e-3, relative_velocity=vel)
        pair = as.pair_weight(:uu_to_uu, q, t, cfg, 4, 3)
        tab = as._shape_table(pair, Main.Constants_PNJL.Λ_inv_fm; tol=1e-5)
        @test !isempty(tab.values)
        w_lo = hypot(pair.m1, 0.999e-6) + hypot(pair.m2, 0.999e-6)
        w_hi = hypot(pair.m1, 1.001e-6) + hypot(pair.m2, 1.001e-6)
        v_lo = as._pair_shape(pair, w_lo)
        v_hi = as._pair_shape(pair, w_hi)
        @test isapprox(v_lo, v_hi; rtol=1e-9)
        pair_fine = as.pair_weight(:uu_to_uu, q, t, cfg, 48, 36)
        w0 = pair_fine.m1 + pair_fine.m2
        ps0, e10, e20 = as._pair_kinematics(pair_fine, w0)
        @test isapprox(as._pair_shape(pair_fine, w0), as._boost_shape(pair_fine, w0, ps0, e10, e20); rtol=1e-13)
    end
end
