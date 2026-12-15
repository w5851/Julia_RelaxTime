#!/usr/bin/env julia
#= Recompute the two historical grids; do not reuse their BQS backgrounds.

  julia --project=. scripts/analysis/relaxtime/run_q0_bqs_branch_pair.jl \
       FINE_RUN_JSON STANDARD_RUN_JSON NEW_OUTPUT [EXTRA_CURRENT_OUTPUT]

Only the sqrt(s_NN) grids are imported. Both profile parametrizations, the BQS
roots and all four q0 spectra are evaluated by the current solver. The optional
current grid checks the default (no 16 GeV intermediate point) continuation.
=#
using JSON3, CSV, SHA, Printf
include(joinpath(@__DIR__,"run_charged_gbu_freezeout_comparison.jl"))
const FC = Main.ChargedGBUFreezeoutComparison
const GW = FC.Workflow
const GS = FC.Scan
const HBARC_MEV_FM = Main.Constants_PNJL.ħc_MeV_fm

function energies(file,n)
    rows=GW.readjson(file).points
    es=[sort(Float64[p.point.sqrt_s_NN_GeV for p in rows if p.profile_name==line])
        for line in FC.DEFAULT_PROFILES]
    @assert length(rows)==2n && length(unique(first(es)))==n && es[1]==es[2]
    return first(es)
end
function original_point(bg,c,settings)
    kernel=GW.ChargedGBU.kernel(bg,c,0.;cut_nodes=settings.cut_nodes,split_inv_fm=max(36.,28bg.T+2.))
    profile=GW.ChargedGBU.profile(kernel;mesh=settings.mesh,tail_nodes=settings.tail_nodes)
    f=GW.ChargedGBU.inverse_propagator(profile,0.)
    return (;real=real(f),imag=imag(f),shift_inv_fm=kernel.shift,
        threshold_inv_fm=kernel.threshold,landau_inv_fm=kernel.landau)
end
function paired(out,item,identity,settings)
    file=@sprintf("energy_%03d.json",item.energy_index)
    ref=joinpath("fine","points",item.profile_name,file)
    src=GW.readjson(joinpath(out,ref))
    src.status=="screened" || error("q0 positive channel failed: $ref")
    bg=GW.restore_background(src.background)
    mu=Models.conserved_mu_from_flavor(bg.mu...)
    records=Dict(c=>GS._channel_record(bg,c,settings;route=FC.ROUTE) for c in GS.CHANNELS)
    ratios=GS._ratios(GS.CHANNELS,records)
    @assert ratios.plus_passed && ratios.minus_passed
    @assert isapprox(ratios.Kplus_over_pi_plus,src.ratios.Kplus_over_pi_plus;rtol=1e-11)
    onset=Dict(c=>original_point(bg,c,settings) for c in GS.CHANNELS)
    @assert all(r->isfinite(r.real)&&r.real>0,values(onset))
    rel=joinpath("points",item.profile_name,file)
    row=(;item.profile_name,item.family,item.source_tag,item.energy_index,
        sqrt_s_NN_GeV=Float64(item.point.sqrt_s_NN_GeV),bg.T_MeV,bg.muB_MeV,
        muQ_MeV=mu.mu_Q*HBARC_MEV_FM,muS_MeV=mu.mu_S*HBARC_MEV_FM,
        mu_u_inv_fm=bg.mu.u,mu_d_inv_fm=bg.mu.d,mu_s_inv_fm=bg.mu.s,
        background_residual=bg.residual,background_source=replace(ref,'\\'=>'/'),
        background_source_sha256=GW.hashfile(joinpath(out,ref)),point_path=replace(rel,'\\'=>'/'),
        density_route=FC.ROUTE,endpoint_policy="finite_window",production_authorized=false,
        diagnostic_only=true,ratios...,paired_passed=true,status="screened",
        (Symbol(c,"_density_inv_fm3")=>records[c].density_inv_fm3 for c in GS.CHANNELS)...,
        (Symbol(c,"_endpoint_warning_shells")=>records[c].endpoint_warning_shells for c in GS.CHANNELS)...)
    mkpath(dirname(joinpath(out,rel)))
    GW.writejson(joinpath(out,rel),(;row...,schema="q0_bqs_paired_v1",scan_identity=identity,
        background=src.background,channels=records,ratios,onset))
    return row
end
function main(args)
    length(args) in (3,4) || error("usage: FINE_RUN_JSON STANDARD_RUN_JSON NEW_OUTPUT [EXTRA_CURRENT_OUTPUT]")
    out=abspath(args[3])
    ispath(out) && error("choose an absent output path")
    es=energies(args[1],50); standard=energies(args[2],48)
    @assert setdiff(es,standard)==[9.25,9.75]
    for (resolution,grid) in (("fine",es),("standard",standard))
        man=FC.run_scan(output=joinpath(out,resolution),energies=grid,resolution=resolution)
        @assert man.point_count==man.successful_points==2length(grid)
    end
    fine=GW.readjson(joinpath(out,"fine","run.json"))
    config=(;schema="q0_bqs_branch_recompute_v1",profiles=FC.DEFAULT_PROFILES,energies=es,
        fine_grid_sha256=GW.hashfile(args[1]),standard_grid_sha256=GW.hashfile(args[2]),
        fine_identity=fine.scan_identity,standard_identity=GW.readjson(joinpath(out,"standard","run.json")).scan_identity,
        generator_sha256=GW.hashfile(@__FILE__),settings=FC.numerical_settings("fine"),
        branch_policy="verified",bqs_homogeneous_only=true,diagnostic_only=true,production_authorized=false)
    identity=bytes2hex(sha256(JSON3.write(config)))
    GW.writejson(joinpath(out,"run.json"),(;config...,scan_identity=identity))
    table=[paired(out,item,identity,config.settings) for item in FC.comparison_points(FC.DEFAULT_PROFILES,es)]
    sort!(table;by=r->(r.profile_name,r.sqrt_s_NN_GeV))
    CSV.write(joinpath(out,"freezeout_ratios.csv"),table)
    files=vcat([r.point_path for r in table],["run.json","freezeout_ratios.csv","fine/manifest.json","standard/manifest.json"])
    GW.writejson(joinpath(out,"manifest.json"),(;schema="q0_bqs_paired_manifest_v1",scan_identity=identity,
        outputs=Dict(s=>GW.hashfile(joinpath(out,s)) for s in files),point_count=length(table),
        warning_points=count(r->r.K_plus_endpoint_warning_shells>0,table),
        warning_shells=sum(r.K_plus_endpoint_warning_shells for r in table)))
    println("Paired: ",length(table)," ",identity)
    flush(stdout)
    if length(args)==4
        now=FC.run_scan(output=abspath(args[4]),resolution="fine")
        @assert now.point_count==now.successful_points==2length(FC.DEFAULT_ENERGIES)
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    main(ARGS)
end
