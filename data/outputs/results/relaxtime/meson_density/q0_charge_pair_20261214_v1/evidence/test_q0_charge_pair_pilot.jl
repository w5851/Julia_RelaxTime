using LinearAlgebra, SHA, Dates, Printf, Test
BLAS.set_num_threads(1)
root=abspath(ARGS[1]); kernel=abspath(ARGS[2]); out=abspath(ARGS[3])
ispath(out) && error("fresh folder needed");mkpath(out)
include(joinpath(kernel,"scripts","analysis","relaxtime","run_charged_gbu_freezeout_comparison.jl"))
using JSON3, CSV
const S=Main.ChargedGBUContourScan
const W=S.Workflow
const cfg=Main.ChargedGBUFreezeoutComparison.numerical_settings("fine")
const route="q0_lambda_reference"
const rawpath="data/outputs/results/relaxtime/meson_density/freezeout_defaults_20261017_fine"
const ref=joinpath(root,rawpath)
const h=Main.Constants_PNJL.ħc_MeV_fm
function bgpoint(p)
    x=p.background.bg; trio(q)=(u=Float64(q.u),d=Float64(q.d),s=Float64(q.s))
    (;m=trio(x.m),mu=trio(x.mu),T=Float64(x.T),Phi=Float64(x.Phi),PhiBar=Float64(x.PhiBar),
      coupling=Dict(c=>Float64(x.coupling[c]) for c in S.CHANNELS),vacuum=Float64(x.vacuum),
      T_MeV=Float64(p.T_MeV),muB_MeV=Float64(p.muB_MeV),residual=Float64(x.residual))
end
function calculate(bg,name)
    channels=Dict{Symbol,Any}()
    for ch in S.CHANNELS
        c=S._channel_record(bg,ch,cfg;route)
        println(name," ",ch," ",c.status," ",c.density_inv_fm3," seconds=",c.elapsed_s," ",c.reason)
        flush(stdout)
        channels[ch]=c
        if !c.passed
            k=W.I.kernel(bg,ch,0.;cut_nodes=cfg.cut_nodes,split_inv_fm=max(36.,28*bg.T+2.))
            v=W.P.inverse(W.P.profile(k;mesh=cfg.mesh,tail_nodes=cfg.tail_nodes),0.)
            println("origin=",v," shift=",k.shift," landau=",k.landau," threshold=",k.threshold)
        end
    end
    ratios=S._ratios(S.CHANNELS,channels)
    println(name," ",ratios);flush(stdout)
    W.writejson(joinpath(out,name*".json"),(;bg,channels,ratios))
    (;channels,ratios)
end
function pilot()
    println("Julia=",VERSION," cpu=",Sys.CPU_NAME," threads=",Threads.nthreads()," BLAS=",BLAS.get_num_threads()," hc=",h," ",cfg);flush(stdout)
    manifest=W.readjson(joinpath(ref,"manifest.json"))
    run=W.readjson(joinpath(ref,"run.json"))
    @assert all(W.hashfile(joinpath(kernel,String(p)))==v for (p,v) in pairs(run.source_hashes))
    @assert all(W.hashfile(joinpath(ref,String(p)))==v for (p,v) in pairs(manifest.outputs))
    @assert all(run.settings[k]==cfg[k] for k in keys(cfg))
    files=[joinpath(ref,"points",item.profile_name,@sprintf("energy_%03d.json",item.energy_index)) for item in run.points]
    points=W.readjson.(files)
    @assert length(points)==100 && count(p->p.ratios.plus_passed,points)==99
    println("Source + output hashes PASS; background n=",length(points),
        " max_residual=",maximum(p->p.background.bg.residual,points),
        " max_muB_error_MeV=",maximum(p->abs((p.background.bg.mu.u+2p.background.bg.mu.d)*h-p.muB_MeV),points));flush(stdout)
    rows=NamedTuple[]
    for p in filter(x->x.sqrt_s_NN_GeV ∈ (7.7,17.27),points)
        bg=bgpoint(p); id=string(p.profile_name,"_",p.sqrt_s_NN_GeV)
        r=calculate(bg,id)
        @test r.ratios.plus_passed == p.ratios.plus_passed
        if p.ratios.plus_passed
            @test isapprox(p.ratios.Kplus_over_pi_plus,r.ratios.Kplus_over_pi_plus;rtol=1e-9,atol=1e-12)
        end
        push!(rows,(;profile_name=String(p.profile_name),sqrt_s_NN_GeV=p.sqrt_s_NN_GeV,T_MeV=p.T_MeV,muB_MeV=p.muB_MeV,
            muQ_MeV=(bg.mu.u-bg.mu.d)*h,muS_MeV=(bg.mu.d-bg.mu.s)*h,
            r.ratios...,pi_plus_density_inv_fm3=r.channels[:pi_plus].density_inv_fm3,
            K_plus_density_inv_fm3=r.channels[:K_plus].density_inv_fm3,pi_minus_density_inv_fm3=r.channels[:pi_minus].density_inv_fm3,
            K_minus_density_inv_fm3=r.channels[:K_minus].density_inv_fm3))
    end
    CSV.write(joinpath(out,"pilot.csv"),rows)
    p=only(filter(x->x.sqrt_s_NN_GeV==7.7 && x.profile_name=="cleymans2006",points))
    bg=bgpoint(p)
    sym=merge(bg,(mu=(u=0.,d=0.,s=0.),Phi=(bg.Phi+bg.PhiBar)/2,PhiBar=(bg.Phi+bg.PhiBar)/2,muB_MeV=0.))
    cc=merge(bg,(mu=map(-,bg.mu),Phi=bg.PhiBar,PhiBar=bg.Phi,muB_MeV=-bg.muB_MeV))
    rs=calculate(sym,"symmetric_control");rc=calculate(cc,"conjugate_control")
    @testset "frozen controls" begin
        for (plus,minus) in ((:pi_plus,:pi_minus),(:K_plus,:K_minus))
            @test isapprox(rs.channels[plus].density_inv_fm3,rs.channels[minus].density_inv_fm3;rtol=1e-9,atol=1e-12)
            @test isapprox(rc.channels[minus].density_inv_fm3,p.channels[plus].density_inv_fm3;rtol=1e-9,atol=1e-12)
        end
    end
    println("Pilot passed")
end
pilot()

