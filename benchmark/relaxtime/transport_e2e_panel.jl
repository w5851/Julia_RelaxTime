#= Single-thread steady point timings (same physics entrypoint as the phase-guided CLI).

julia -t1 --startup-file=no --project=. benchmark/relaxtime/transport_e2e_panel.jl NEW_DIR stock [point_id...]
Use a fresh process and output directory per implementation. The first evaluation
of each profile/branch path is retained separately; no point results are reused.
=#
using LinearAlgebra, JSON3, SHA, TOML
isdefined(Main, :PhaseGuidedCLI) || include(joinpath(@__DIR__, "../../scripts/relaxtime/run_phase_guided_transport_scan.jl"))

const PANEL_SP = Models.TransportSamplingProfiles
const PANEL = [
    ("iso_crossover", 200.08890140807532, 0., 0., :stable, "invariant_mass_v1"),
    ("negative", 200.08890140807532, 0., -0.22, :stable, "invariant_mass_v1"),
    ("positive_finite_mu", 182.76306553605758, 450., 0.26, :stable, "invariant_mass_v1"),
    ("dense_pi", 125.7360002645551, 900., -0.041, :stable, "invariant_mass_v1"),
    ("dense_K", 125.7360002645551, 900., -0.060, :stable, "invariant_mass_v1"),
    ("high_mass", 125.73725802686799, 900., 0., :high, "invariant_mass_v1"),
    ("low_mass", 125.73725802686799, 900., 0., :low, "invariant_mass_v1"),
    ("ward_iso_pi", 207.4131411933899, 0., 0., :stable, "ward_moller_sphere_invariant_v1"),
    ("ward_negative_K", 194.89318937301636, 0., -0.3, :stable, "ward_moller_sphere_invariant_v1"),
    ("ward_dense_pi", 125.7360002645551, 900., -0.0391, :stable, "ward_moller_sphere_invariant_v1"),
    ("ward_positive_K", 138.3096002910106, 900., 0.16, :stable, "ward_moller_sphere_invariant_v1"),
    ("iso_hot", 240.10668168969036, 0., 0., :stable, "invariant_mass_v1"),
]

function panel_point(point, runtime, on_channel)
    id, T, muB, xi, branch, _ = point
    tf, mf = T / ħc_MeV_fm, muB / (3ħc_MeV_fm)
    bg = runtime.profile.background
    opts = (; model=runtime.model, p_num=bg.p_nodes, t_num=bg.cos_nodes, residual_norm_max=1e-9)
    eqtime = @timed if branch === :stable
        GapTransportScanPhaseEquilibrium.solve_with_multiseed_governance(tf,mf,xi,opts)
    else
        branches = GapTransportScanPhaseEquilibrium.solve_two_branch_candidates(tf,mf,xi,opts)
        branches.distinct || error("both seeds gave the same phase for $id")
        branch === :high ? branches.high_mass_hadron : branches.low_mass_quark
    end
    eq = eqtime.value
    !isnothing(eq) && eq.converged && eq.residual_norm <= 1e-9 || error("gap residual failed for $id")
    isoracle=occursin("_oracle",runtime.profile.id)
    trtime = @timed if isoracle
        oracle_transport(runtime,eq,tf,mf;xi,compute_bulk=true,on_channel)
    elseif hasproperty(runtime.profile,:algorithm) && runtime.profile.algorithm===:invariant_mass
        PANEL_SP.solve_profile_transport(runtime,eq,tf,mf;xi,compute_bulk=true,on_channel,
            channel_workers=Threads.nthreads())
    else
        PANEL_SP.solve_profile_transport(runtime,eq,tf,mf;xi,compute_bulk=true,on_channel)
    end
    r = trtime.value
    r.bulk_coeffs.branch_locked || error("bulk derivatives changed branch")
    ks = RelaxTime.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU
    keys(r.rates) == ks && all(x -> isfinite(x) && x >= 0,r.rates) || error("invalid or incomplete rates")
    obs = merge((; (Symbol("tau_",k)=>v for (k,v) in pairs(r.tau))...),
        (eta_over_s=r.transport.eta/r.thermo_background.entropy,
        zeta_over_s=r.transport.zeta/r.thermo_background.entropy,sigma_over_T=r.transport.sigma/tf))
    all(v->isfinite(v) && v>0,obs) || error("nonpositive endpoint")
    return (; id,T_MeV=T,muB_MeV=muB,xi,branch,profile=runtime.profile.id,
        residual=eq.residual_norm,masses=Tuple(eq.masses),omega=eq.omega,observables=obs,rates=r.rates,
        channels=r.sampling_diagnostics,stages=get(r,:stage_profile,nothing),
        derivative_residual=r.bulk_coeffs.base_residual_norm,
        gap_seconds=eqtime.time,gap_bytes=eqtime.bytes,transport_seconds=trtime.time,
        transport_bytes=trtime.bytes,bulk_branch_locked=r.bulk_coeffs.branch_locked)
end

function run_panel(args)
    length(args)>=2 || error("usage: NEW_OUTPUT_DIRECTORY LABEL [POINT_IDS...]")
    (Threads.nthreads()==1 || args[2]=="threaded") || error("use one thread except for the separate threaded benchmark")
    BLAS.set_num_threads(1)
    out, label = abspath(args[1]),args[2]
    ispath(out) && error("use a new output directory: $out")
    points = isempty(args[3:end]) ? PANEL : [only(p for p in PANEL if first(p)==id) for id in args[3:end]]
    mkpath(out)
    warmed = Set{Tuple{String,Bool}}()
    write_json(path,v) = open(io->JSON3.pretty(io,v),path,"w")
    revision = isfile(joinpath(PROJECT_ROOT,"source_commit.txt")) ? strip(read(joinpath(PROJECT_ROOT,"source_commit.txt"),String)) : readchomp(`git -C $PROJECT_ROOT rev-parse HEAD`)
    source_files=String[]
    for (dir,_,names) in walkdir(joinpath(PROJECT_ROOT,"src")), name in names
        endswith(name,".jl") && push!(source_files,joinpath(dir,name))
    end
    source_hash=bytes2hex(sha256(join((relpath(f,PROJECT_ROOT)*":"*bytes2hex(sha256(read(f))) for f in sort!(source_files)),"\n")))
    write_json(joinpath(out,"run.json"),(;label,julia=string(VERSION),cpu=Sys.CPU_NAME,
        threads=Threads.nthreads(),blas=BLAS.get_num_threads(),head=revision,
        source_hash,hostname=gethostname(),
        points,benchmark_sha256=bytes2hex(sha256(read(@__FILE__)))))
    for p in points
        profile = if label in ("oracle","oracle_dense")
            raw=TOML.parsefile(PANEL_SP.load_profile(p[6]).source_path)
            raw["id"]=p[6]*"_"*label
            raw["tau_integral"]["t_nodes"]=label=="oracle_dense" ? 80 : 56
            raw["background"]["residual_norm_max"]=1e-9
            path=joinpath(out,raw["id"]*".toml")
            open(io->TOML.print(io,raw),path,"w")
            PANEL_SP.load_profile(path)
        elseif label in ("final","threaded")
            PANEL_SP.load_profile(startswith(p[6],"ward") ? "ward_moller_sphere_invariant_v1" : "invariant_mass_v1")
        elseif label in ("candidate","refined")
            raw=TOML.parsefile(PANEL_SP.load_profile(p[6]).source_path)
            raw["algorithm"]="invariant_mass"
            raw["id"]=p[6]*"_"*label
            raw["sampling"]["rtol"]=label=="refined" ? 1e-5 : 6e-5
            raw["tau_integral"]["t_nodes"]=label=="refined" ? 96 : 48
            if label=="refined"
                merge!(raw["background"],Dict("thermal_p_max_inv_fm"=>35.0,"p_nodes"=>160,"cos_nodes"=>40))
                raw["a_integral"]["p_nodes"]=96
                raw["terminal_integral"]["p_nodes"]=96
                raw["tau_integral"]["p_nodes"]=96
                raw["tau_integral"]["cos_nodes"]=48
            end
            path=joinpath(out,raw["id"]*".toml")
            open(io->TOML.print(io,raw),path,"w")
            PANEL_SP.load_profile(path)
        else
            PANEL_SP.load_profile(p[6])
        end
        rt = PANEL_SP.build_runtime(profile)
        write_json(joinpath(out,profile.id*".json"),PANEL_SP.effective_config(profile))
        tag = (profile.id,p[5]!==:stable)
        isref = label in ("oracle","oracle_dense")
        roles = !isref && !(tag in warmed) ? ["warmup","steady"] : ["steady"]
        retries = 0
        for role in roles
            println("START ",label," ",p[1]," ",role);flush(stdout)
            channels = joinpath(out,p[1]*"_"*role*"_channels.jsonl")
            callback = row -> open(io->println(io,JSON3.write(row)),channels,"a")
            try
                GC.gc()
                t = @timed panel_point(p,rt,callback)
                if !isref && role == "steady" && t.compile_time > 0
                    # Julia specializes on the numerical path as well as the profile.
                    # Retain that invocation separately and time the complete point again.
                    retries += 1
                    retries <= 4 || error("could not obtain a JIT-free timing for $(p[1])")
                    role = "precompile$retries"
                    mv(channels,joinpath(out,p[1]*"_"*role*"_channels.jsonl"))
                    push!(roles,"steady")
                end
                write_json(joinpath(out,p[1]*"_"*role*".json"),merge(t.value,(;
                    total_seconds=t.time,allocated_bytes=t.bytes,gc_seconds=t.gctime,
                    compile_seconds=t.compile_time)))
                println("DONE ",p[1]," ",role," ",t.time," s");flush(stdout)
            catch err
                write_json(joinpath(out,p[1]*"_"*role*"_failed.json"),(;error=sprint(showerror,err,catch_backtrace())))
                rethrow()
            end
        end
        push!(warmed,tag)
    end
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)>=2 && ARGS[2] in ("oracle","oracle_dense") && include("transport_e2e_oracle.jl")
    run_panel(ARGS)
end
