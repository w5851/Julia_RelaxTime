#!/usr/bin/env julia
# Recompute all four channels with the archived fine kernel. Run only against a
# fresh isolated archive reconstruction; see the calculation sidecar README.
using SHA, LinearAlgebra, Dates, Printf, JSON3, CSV
length(ARGS)==3 || error("usage: run_q0_charge_pair.jl ARCHIVE_ROOT FROZEN_KERNEL_ROOT NEW_OUTPUT")
const QROOT = abspath(ARGS[1])
const QKERNEL = abspath(ARGS[2])
const QOUT = abspath(ARGS[3])
ispath(QOUT) && error("fresh output required")
const QOLD = "data/outputs/results/relaxtime/meson_density/freezeout_defaults_20261017_fine"
const QZIP = "data/outputs/results/relaxtime/meson_density/freezeout_review_20261022/freezeout_defaults_20261017_raw.zip"
const QREF = joinpath(QROOT,QOLD)
digest(f) = bytes2hex(sha256(read(f)))
const PINS = (zip="9955ac3038e571c0b7f6454dc64706d15512698497140b473c648a78363562b7",
    run="686385ed03425ac8a8fe59589113c57a1efb1a46f79c1f5e30896b39f99598d8",
    csv="d309b78c23d01bb2974c5539a1ce558de995bc4a7cdbf385c5922021e00be225",
    manifest="b4add4deb5160c4f08459ade789d1980e1d434ad9c07074a62c241c407b2d7a8")
@assert digest(joinpath(QROOT,QZIP))==PINS.zip
for (name,sha) in (("run.json",PINS.run),("manifest.json",PINS.manifest),("freezeout_ratios.csv",PINS.csv))
    digest(joinpath(QREF,name))==sha || error("changed frozen input: $name")
end
const OLD_RUN = JSON3.read(read(joinpath(QREF,"run.json"),String))
const OLD_MAN = JSON3.read(read(joinpath(QREF,"manifest.json"),String))
for (name,sha) in pairs(OLD_RUN.source_hashes)
    digest(joinpath(QKERNEL,String(name)))==sha || error("changed frozen source: $name")
end
for (name,sha) in pairs(OLD_MAN.outputs)
    digest(joinpath(QREF,String(name)))==sha || error("changed frozen output: $name")
end
include(joinpath(QKERNEL,"scripts","analysis","relaxtime","run_charged_gbu_freezeout_comparison.jl"))
const SC = Main.ChargedGBUContourScan
const WF = SC.Workflow
const ROUTE04 = "q0_lambda_reference"
const CFG = Main.ChargedGBUFreezeoutComparison.numerical_settings("fine")
const HC = Main.Constants_PNJL.ħc_MeV_fm
const CHARGE_PAIRS=(pi_plus=(:u,:d),pi_minus=(:d,:u),K_plus=(:u,:s),K_minus=(:s,:u))
const RTOL04=1e-9
const ATOL04=1e-12
same04(x,y) = isapprox(x,y;rtol=RTOL04,atol=ATOL04)
pointfile(x) = "points/$(x.profile_name)/" * @sprintf("energy_%03d.json",x.energy_index)

function saved04(p)
    # Consume the four complete saved couplings, not a new gap solution.
    x=p.background.bg
    trio(v)=(u=Float64(v.u),d=Float64(v.d),s=Float64(v.s))
    return (;m=trio(x.m),mu=trio(x.mu),T=Float64(x.T),Phi=Float64(x.Phi),PhiBar=Float64(x.PhiBar),
        coupling=Dict(c=>Float64(x.coupling[c]) for c in SC.CHANNELS),vacuum=Float64(x.vacuum),
        T_MeV=Float64(x.T_MeV),muB_MeV=Float64(x.muB_MeV),residual=Float64(x.residual))
end

function preflight04()
    @assert Threads.nthreads()<=4 && BLAS.get_num_threads()==1
    @assert VERSION==v"1.12.5" && length(OLD_RUN.points)==100 && OLD_MAN.successful_points==99
    @assert all(OLD_RUN.settings[k]==CFG[k] for k in keys(CFG)) && OLD_RUN.density_route==ROUTE04
    @assert all(WF.R.charged_rpa_spec(c).pair==CHARGE_PAIRS[c] for c in SC.CHANNELS)
    model=Models.create_model(:PNJL)
    points=map(OLD_RUN.points) do x
        p=WF.readjson(joinpath(QREF,pointfile(x)))
        @assert p.scan_identity==OLD_RUN.scan_identity && p.profile_name==x.profile_name && p.energy_index==x.energy_index
        @assert p.sqrt_s_NN_GeV==x.point.sqrt_s_NN_GeV && p.source_tag==x.source_tag
        b=saved04(p)
        @assert p.T_MeV==b.T_MeV==x.point.T_MeV && p.muB_MeV==b.muB_MeV==x.point.muB_MeV
        @assert 0<=b.residual<=OLD_RUN.config.gates.background_residual
        @assert abs(Models.conserved_mu_from_flavor(b.mu...).mu_B*HC-p.muB_MeV)<1e-9
        # Independent algebraic seed check. The actual calculation still uses b.
        r=SC.SavedBackgrounds.restore_seed(model,p.background.seed,p.T_MeV,p.muB_MeV,b.residual)
        @assert all(same04(r.m[k],b.m[k]) && r.mu[k]==b.mu[k] for k in keys(b.m))
        @assert r.T==b.T && r.vacuum==b.vacuum && r.Phi==b.Phi && r.PhiBar==b.PhiBar
        @assert all(same04(r.coupling[k],b.coupling[k]) for k in SC.CHANNELS)
        p
    end
    @assert length(unique((p.profile_name,p.sqrt_s_NN_GeV) for p in points))==100
    @assert count(p->p.ratios.plus_passed,points)==99
    bad=only(filter(p->!p.ratios.plus_passed,points))
    @assert bad.profile_name=="andronic2018" && bad.sqrt_s_NN_GeV==17.27
    return points
end

function origin04(bg,ch)
    kernel=WF.I.kernel(bg,ch,0.;cut_nodes=CFG.cut_nodes,split_inv_fm=max(36.,28bg.T+2.))
    profile=WF.P.profile(kernel;mesh=CFG.mesh,tail_nodes=CFG.tail_nodes)
    f=WF.P.inverse(profile,0.)
    return (;real=real(f),imag=imag(f),shift_inv_fm=kernel.shift,
        threshold_inv_fm=kernel.threshold,landau_inv_fm=kernel.landau,
        accepted=real(f)>0 && abs(imag(f))<1e-8)
end

function solve04(p,id)
    bg=saved04(p)
    mu=Models.conserved_mu_from_flavor(bg.mu...)
    records=Dict(c=>SC._channel_record(bg,c,CFG;route=ROUTE04) for c in SC.CHANNELS)
    ratios=SC._ratios(SC.CHANNELS,records)
    rejected=Dict(c=>origin04(bg,c) for c in SC.CHANNELS if !records[c].passed)
    # This gate compares against the archived point without replacing any value.
    valid=ratios.plus_passed==p.ratios.plus_passed &&
        (!ratios.plus_passed || same04(ratios.Kplus_over_pi_plus,p.ratios.Kplus_over_pi_plus))
    for c in (:pi_plus,:K_plus)
        orig=p.channels[c]; fresh=records[c]
        valid &= fresh.passed==orig.passed && fresh.reason==orig.reason &&
            fresh.endpoint_warning_shells==orig.endpoint_warning_shells && length(fresh.rows)==length(orig.rows)
        if fresh.passed
            valid &= same04(fresh.density_inv_fm3,orig.density_inv_fm3)
            for (a,b) in zip(fresh.rows,orig.rows)
                valid &= a.q_inv_fm==b.q_inv_fm && a.weight==b.weight && same04(a.density,b.density) &&
                    a.root_count==b.root_count && a.endpoint_warning==b.endpoint_warning
            end
        end
    end
    point=pointfile(p)
    passed=ratios.plus_passed && ratios.minus_passed
    channels=NamedTuple{SC.CHANNELS}(Tuple(records[c] for c in SC.CHANNELS))
    pp,pm,kp,km=channels.pi_plus,channels.pi_minus,channels.K_plus,channels.K_minus
    status(ok)=ok ? "screened" : "gate_failed"
    # JSON3 may parse a whole-number energy as Int even when the archived
    # token was 5020.0. Normalize units to Float64 before typing the table.
    meta=(profile_name=String(p.profile_name),family=String(p.family),source_tag=String(p.source_tag),
        energy_index=Int(p.energy_index),sqrt_s_NN_GeV=Float64(p.sqrt_s_NN_GeV),T_MeV=Float64(p.T_MeV),muB_MeV=Float64(p.muB_MeV),
        muQ_MeV=mu.mu_Q*HC,muS_MeV=mu.mu_S*HC,mu_u_inv_fm=bg.mu.u,mu_d_inv_fm=bg.mu.d,mu_s_inv_fm=bg.mu.s,
        background_residual=bg.residual,background_source=QZIP*"!/"*QOLD*"/"*point,
        background_source_sha256=OLD_MAN.outputs[Symbol(point)],point_path=point,
        density_route=ROUTE04,endpoint_policy=CFG.endpoint_policy,production_authorized=false,diagnostic_only=true)
    row=(;meta...,ratios...,paired_passed=passed,status=status(passed),
        plus_status=status(ratios.plus_passed),minus_status=status(ratios.minus_passed),
        pi_plus_density_inv_fm3=pp.density_inv_fm3,K_plus_density_inv_fm3=kp.density_inv_fm3,
        pi_minus_density_inv_fm3=pm.density_inv_fm3,K_minus_density_inv_fm3=km.density_inv_fm3,
        pi_plus_endpoint_warning_shells=pp.endpoint_warning_shells,K_plus_endpoint_warning_shells=kp.endpoint_warning_shells,
        pi_minus_endpoint_warning_shells=pm.endpoint_warning_shells,K_minus_endpoint_warning_shells=km.endpoint_warning_shells,
        pi_plus_failure_reason=pp.reason,K_plus_failure_reason=kp.reason,pi_minus_failure_reason=pm.reason,
        K_minus_failure_reason=km.reason,failure_reason=join([c.reason for c in channels if !c.passed],"; "),
        original_plus_passed=Bool(p.ratios.plus_passed),positive_regression_passed=valid)
    WF.writejson(joinpath(QOUT,point),(;schema="q0_charge_pair_point_v1",scan_identity=id,meta...,
        background=p.background,channels,ratios,failed_channel_origin=rejected,status=row.status,
        positive_regression_passed=valid))
    println(point," ",p.sqrt_s_NN_GeV," ",ratios," original_match=",valid);flush(stdout)
    return row
end

function execute04()
    BLAS.set_num_threads(1)
    t0=time()
    points=preflight04()
    println("checked 100 frozen backgrounds and 18 snapshot sources; ",VERSION," ",Sys.CPU_NAME,
        " threads=",Threads.nthreads()," BLAS=",BLAS.get_num_threads());flush(stdout)
    for name in OLD_MAN.profiles
        mkpath(joinpath(QOUT,"points",name))
    end
    script="scripts/analysis/relaxtime/run_q0_charge_pair.jl"
    hashes=Dict(String(k)=>String(v) for (k,v) in pairs(OLD_RUN.source_hashes))
    hashes[script]=digest(@__FILE__)
    src=Dict(replace(relpath(joinpath(d,f),QKERNEL),'\\'=>'/')=>digest(joinpath(d,f))
        for (d,_,files) in walkdir(QKERNEL) for f in files if endswith(f,".jl") || endswith(f,".toml"))
    source_hash=bytes2hex(sha256(join((k*":"*src[k] for k in sort!(collect(keys(src)))),"\n")))
    id=bytes2hex(sha256(join((PINS.run,PINS.zip,source_hash,hashes[script]),":")))
    common=(;scan_identity=id,prescription_id=ROUTE04,density_route=ROUTE04,settings=CFG,resolution="fine",
        profiles=OLD_MAN.profiles,endpoint_policy=CFG.endpoint_policy,diagnostic_only=true,
        production_authorized=false,point_count=100,full_grid=true)
    run=(;schema="q0_charge_pair_run_v1",common...,original_scan_identity=OLD_RUN.scan_identity,
        original_inputs=PINS,original_directory=QOLD,background_archive=QZIP,
        background_contract=OLD_RUN.background_contract,coordinate_contract=OLD_RUN.coordinate_contract,
        parameter_policy=OLD_RUN.parameter_policy,points=OLD_RUN.points,config=OLD_RUN.config,
        solver_called=false,source_hashes=hashes,frozen_kernel_hash=source_hash,git_head=OLD_RUN.git_head,
        runner_base_head="20809cf37f5683d1305755fa32055c8577ba9a64",runner_uncommitted=true,
        threads=Threads.nthreads(),blas=BLAS.get_num_threads(),cpu=Sys.CPU_NAME,julia_version=string(VERSION),
        hc_MeV_fm=HC,channels=CHARGE_PAIRS,rtol=RTOL04,atol=ATOL04,generated_at_utc=string(now(UTC)),
        command="julia -t4 --gcthreads=1 --startup-file=no --project=kernel run_q0_charge_pair_v2.jl raw kernel full2")
    WF.writejson(joinpath(QOUT,"run.json"),run)
    WF.writejson(joinpath(QOUT,"kernel_files.json"),src)
    rows=Vector{Any}(undef,length(points))
    Threads.@threads :dynamic for i in eachindex(points)
        rows[i]=solve04(points[i],id)
    end
    sorted=sort!(convert(Vector{typeof(first(rows))},rows);by=r->(r.profile_name,r.sqrt_s_NN_GeV))
    CSV.write(joinpath(QOUT,"freezeout_ratios.csv"),sorted)
    failures=filter(r->!r.paired_passed || !r.positive_regression_passed,sorted)
    CSV.write(joinpath(QOUT,"failures.csv"),failures)
    outputs=Dict(rel=>digest(joinpath(QOUT,rel)) for rel in vcat(pointfile.(points),
        ["freezeout_ratios.csv","failures.csv","kernel_files.json"]))
    summary=(;plus_successful_points=count(r->r.plus_passed,sorted),
        minus_successful_points=count(r->r.minus_passed,sorted),
        paired_successful_points=count(r->r.paired_passed,sorted),
        plus_warning_points=count(r->r.pi_plus_endpoint_warning_shells+r.K_plus_endpoint_warning_shells>0,sorted),
        minus_warning_points=count(r->r.pi_minus_endpoint_warning_shells+r.K_minus_endpoint_warning_shells>0,sorted),
        positive_regression_passed=all(r->r.positive_regression_passed,sorted))
    WF.writejson(joinpath(QOUT,"manifest.json"),(;schema="q0_charge_pair_manifest_v1",common...,summary...,
        generated_at_utc=string(now(UTC)),elapsed_seconds=time()-t0,run_file="run.json",
        run_sha256=digest(joinpath(QOUT,"run.json")),outputs,
        gate_scope=OLD_MAN.gate_scope,warning_policy=OLD_MAN.warning_policy))
    println("COMPLETE ",summary," seconds=",time()-t0)
    @assert summary.positive_regression_passed
end
execute04()

