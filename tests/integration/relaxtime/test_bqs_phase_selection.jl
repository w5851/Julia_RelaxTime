using Test, TOML, StaticArrays
isdefined(Main, :ChargedGBUFreezeoutComparison) || include(joinpath(@__DIR__, "..", "..", "..",
    "scripts", "analysis", "relaxtime", "run_charged_gbu_freezeout_comparison.jl"))

@testset "BQS phase verification rejects singular gap roots, not a missing kaon" begin
    fc=Main.ChargedGBUFreezeoutComparison
    w=fc.Workflow
    m=Models.create_model(:PNJL)
    cfg=w.validate_config(TOML.parsefile(w.DEFAULT_CONFIG))
    # Archived failed 20261017 background, used only as an adversarial seed.
    bad=[-5.289467228270646,-5.289441043118705,1.8164613921796897,
         .03424442067481269,.04580341678775043,.34805148497678967,
         .38057118753271507,.0922401125433778]
    for item in fc.comparison_points(["andronic2018"],[17.27,14.5])
        trace=Any[]
        b=w.background(m,item.point,cfg;seed=bad,bqs_branch_trace=t->push!(trace,t))
        t=only(trace)
        @test t.reason===:unique_bqs_phase
        @test length(t.eligible)==1
        @test only(t.eligible)==t.selected_index
        @test any(c->:condensate_inconsistent in c.failed_constraints &&
            c.residual_norm<1e-7 && c.condensate_error_inv_fm3>1, t.candidates)
        @test t.candidates[t.selected_index].condensate_error_inv_fm3 < 1e-8
        @test b.bg.residual < 1e-8
        @test b.bg.m.s > max(b.bg.m.u,b.bg.m.d)
        for c in fc.Scan.CHANNELS
            r=fc.Scan._channel_record(b.bg,c,fc.numerical_settings("fine");route=fc.ROUTE)
            @test r.passed && isfinite(r.density_inv_fm3) && r.density_inv_fm3>0
        end
        @test_throws ArgumentError w.background(m,item.point,cfg;bqs_branch_policy=:unknown)
    end
end

@testset "Competing PNJL roots at the same chemical potentials" begin
    m=Models.create_model(:PNJL)
    hc=Main.Constants_PNJL.ħc_MeV_fm
    T=120/hc;mu=308/hc
    path=Models.FixedMuPath(T,collect(296.0:0.5:318.0)./hc;p_num=24,t_num=8)
    result=Models.solve_path(m,path;continuation_strategy=Models.PALCContinuation())
    roots=[p for b in result.branches for p in b.points if p.param_value==mu && p.converged]
    @test length(roots)==3
    params=Models.GapParams(T,Models.cached_nodes(24,8),0.;p_num=24,t_num=8,model_kind=:PNJL)
    settings=(;p_num=24,t_num=8,xi=0.)
    seeds=[p.x_state for p in roots]
    muv=SVector(mu,mu,mu)
    f! = Models.Conditions.build_residual!(Models.FixedMu(),muv,params,m)
    checks=NamedTuple[]
    for s in seeds
        z=Models.nlsolve(f!,copy(s); autodiff=:forward, method=:trust_region,
            xtol=1e-13,ftol=1e-12,iterations=300)
        @test z.f_converged
        x=SVector{5}(z.zero)
        om=Models.omega(m,x,T,muv;settings...)
        c=(;x_state=x,mu_vec=muv,omega=om)
        check=Models._bqs_phase_check(m,c,params,settings,seeds,1e-7,1e-7,300)
        push!(checks,(;x,om,check))
    end
    @info "three phases at T=120, μq=308 MeV" [(c.check.state,c.om,c.check.curvature) for c in checks]
    @test count(c->c.check.state===:accepted,checks)==1
    @test count(c->c.check.state===:metastable,checks)==1
    @test count(c->c.check.state===:nonpositive_chiral_curvature,checks)==1
    @test checks[argmin([c.om for c in checks])].check.state===:accepted
end
