using Test
if !isdefined(Main,:RelaxTime)
    include(joinpath(@__DIR__,"..","..","..","src","relaxtime","RelaxTime.jl"))
end
if !isdefined(Main,:ThermalAverageCandidates)
    include(joinpath(@__DIR__,"..","..","..","scripts","analysis","relaxtime","ThermalAverageCandidates.jl"))
end

@testset "Thermal cache agrees with independent research quadrature" begin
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
    cfg=as.ThermalSamplingConfig(rtol=1e-3,seed_order=8)
    options=(p_nodes=4,angle_nodes=3,phi_nodes=5,n_sigma_points=4,sigma_cutoff=2.0,sampling_config=cfg)
    cache=as.build_thermal_weighted_cache(process,qp,tp,kc;options...)
    state=(quark_params=qp,thermo_params=tp,K_coeffs=kc)
    direct=s->rt.TotalCrossSection.total_cross_section(process,s,qp,tp,kc;n_points=4)
    reference=Main.ThermalAverageCandidates.prepared_rate(direct,process,state;
        p_nodes=4,angle_nodes=3,phi_nodes=5,sigma_cutoff=2.0,velocity=:legacy)
    @test isapprox(cache.rate,reference;rtol=1e-3)
end
