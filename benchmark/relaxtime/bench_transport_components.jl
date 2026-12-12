# Replay small components at the same branch and rates as a full point. This
# independent diagnostic does not contribute any time to the end-to-end gate.
# julia -t1 --project=SOURCE bench_transport_components.jl SOURCE RUN_DIR NEW.csv
using LinearAlgebra, CSV, JSON3, Statistics
length(ARGS)==3 || error("usage: SOURCE_ROOT MEASURED_PANEL_DIR NEW_OUTPUT.csv")
const COMPONENT_ROOT=abspath(ARGS[1])
include(joinpath(COMPONENT_ROOT,"benchmark","relaxtime","transport_e2e_panel.jl"))
const COMPONENT_WF=Models.TransportWorkflow
const COMPONENT_TC=RelaxTime.TransportCoefficients

function measure_component(f)
    f()
    times=Float64[]
    alloc=Int[]
    for _ in 1:9
        m=@timed f()
        iszero(m.compile_time) || continue
        push!(times,m.time)
        push!(alloc,m.bytes)
        length(times)==5 && break
    end
    length(times)==5 || error("component measurements still compiling")
    return median(times),Int(median(alloc))
end

function measured_point(p,record)
    id,T,muB,xi,branch,_=p
    T/=ħc_MeV_fm
    mu=muB/(3ħc_MeV_fm)
    pr=PANEL_SP.load_profile(String(record.profile))
    rt=PANEL_SP.build_runtime(pr)
    bg=pr.background
    opts=(model=rt.model,p_num=bg.p_nodes,t_num=bg.cos_nodes,residual_norm_max=1e-9)
    eq=if branch===:stable
        GapTransportScanPhaseEquilibrium.solve_with_multiseed_governance(T,mu,xi,opts)
    else
        branches=GapTransportScanPhaseEquilibrium.solve_two_branch_candidates(T,mu,xi,opts)
        branches.distinct || error("missing coexistence branch")
        branch===:high ? branches.high_mass_hadron : branches.low_mass_quark
    end
    eq.residual_norm<=1e-9 && maximum(abs.(collect(eq.masses).-record.masses))<1e-6 ||
        error("replay selected a different equilibrium: $id")
    state()=PANEL_SP.point_state(pr,eq,T,mu;xi)
    inputs=COMPONENT_WF._transport_inputs_from_equilibrium(rt.workflow_cache,eq,T,mu;
        xi,p_num=bg.p_nodes,t_num=bg.cos_nodes)
    keys17=RelaxTime.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU
    rates=NamedTuple{keys17}(Tuple(Float64(record.rates[k]) for k in keys17))
    taus()=map(inv,RelaxTime.RelaxationTime.relaxation_rates(inputs.densities,rates))
    tau=taus()
    isnew=hasproperty(pr,:algorithm) && pr.algorithm===:invariant_mass
    tolerances=isnew ? (series_residual_tol=1e-10,base_residual_tol=1e-9) : (;)
    bulk()=COMPONENT_WF.bulk_viscosity_coefficients(T,mu;xi,p_num=bg.p_nodes,t_num=bg.cos_nodes,
        model=rt.model,base_state=eq.x_state,base_masses=eq.masses,base_mu_vec=eq.mu_vec,
        base_state_source=:workflow_equilibrium,tolerances...)
    b=bulk()
    b.branch_locked && b.base_residual_norm<=1e-9 || error("bulk branch/residual: $id")
    legacy=COMPONENT_WF.as_relaxtime_inputs(inputs.quark_params,inputs.thermo_params)
    q=COMPONENT_TC.normalize_quark_input(legacy.quark_params)
    t=COMPONENT_TC.normalize_thermo_input(legacy.thermo_params)
    pref=COMPONENT_WF._default_prefer_energy_aniso_from_toml(rt.workflow_cache)
    prov=COMPONENT_WF._apply_prefer_energy_aniso(Models.transport_provider(rt.model),pref)
    provider=Models.prepare_transport_provider(prov,eq;legacy...,masses=eq.masses)
    config=rt.transport_config
    function terminal()
        if isnew
            return COMPONENT_TC._terminal_triplet(q,t,tau,b,COMPONENT_TC.default_charges(),
                COMPONENT_TC.degeneracy_default(),provider,config)
        end
        return (COMPONENT_TC.shear_viscosity(q,t;tau,provider,config),
            COMPONENT_TC.electric_conductivity(q,t;tau,provider,config),
            COMPONENT_TC.bulk_viscosity_isentropic(q,t;tau,provider,config,bulk_coeffs_isentropic=b))
    end
    entropy=COMPONENT_WF._thermo_background_from_equilibrium(rt.workflow_cache,eq,T;
        xi,p_num=bg.p_nodes,t_num=bg.cos_nodes).entropy
    eta,sigma,zeta=terminal()
    obs=(;(Symbol("tau_",k)=>v for (k,v) in pairs(tau))...,
        eta_over_s=eta/entropy,zeta_over_s=zeta/entropy,sigma_over_T=sigma/T)
    drift=maximum(abs(v/record.observables[k]-1) for (k,v) in pairs(obs))
    drift<1e-8 || error("component replay does not reproduce its source: $id ($drift)")
    components=(a_couplings=state,tau=taus,bulk=bulk,eta_zeta_sigma=terminal)
    return map(keys(components)) do name
        seconds,allocated_bytes=measure_component(components[name])
        (;point=id,profile=pr.id,component=String(name),seconds,allocated_bytes,repeats=5,
          max_replay_relative_error=drift)
    end
end

function run_components(panel_dir,dest)
    Threads.nthreads()==1 || error("use one Julia thread")
    BLAS.set_num_threads(1)
    ispath(dest) && error("use a new output file")
    meta=JSON3.read(read(joinpath(panel_dir,"run.json"),String))
    meta.threads==meta.blas==1 && meta.hostname==gethostname() || error("unmatched source host")
    rows=NamedTuple[]
    for p in PANEL
        file=joinpath(panel_dir,first(p)*"_steady.json")
        append!(rows,measured_point(p,JSON3.read(read(file,String))))
    end
    CSV.write(dest,rows)
    println("Replayed ",length(PANEL)," branches (",length(rows)," component timings): ",dest)
end
run_components(abspath(ARGS[2]),abspath(ARGS[3]))
