# Measure the inner |M|² loop after building point tables and the s-channel
# propagator. Varying t is essential: repeating one point tests only a cache hit.
# julia -t1 --project=. benchmark/relaxtime/bench_transport_amplitude_allocations.jl NEW.csv
using CSV
include(joinpath(pwd(),"benchmark","relaxtime","transport_e2e_panel.jl"))
const AMP=RelaxTime.ScatteringAmplitude

function sum_amplitudes(ctx,s,ts,q,t,k,sp,repeats)
    total=0.0
    for _ in 1:repeats, transfer in ts
        total+=AMP.scattering_amplitude_squared_prepared(ctx,s,transfer,q,t,k,sp)
    end
    return total
end

# Specialize the measuring frame on the prepared types. Otherwise the caller's
# runtime choice of qq / qqbar can box these arguments once per measured call.
@noinline function allocated_sweep(ctx::C,s,ts::V,q::Q,t::T,k::K,sp::S,n) where {C,V,Q,T,K,S}
    return @allocated sum_amplitudes(ctx,s,ts,q,t,k,sp,n)
end

function measure_amplitude(proc,state,cut)
    q,k=state.quark_params,state.K_coeffs
    t=merge(state.thermo_params,(point_scattering=RelaxTime.PolarizationCache.PointScatteringContext(
        interpolate_static=true),))
    ctx=AMP.prepare_scattering_context(proc,q)
    _,lo,hi=Main.AverageScatteringRate._resolve_sigma_support_bounds(
        ctx.m1,ctx.m2,ctx.m3,ctx.m4,cut,nothing,nothing)
    s=lo+0.37*(hi-lo)
    bounds=RelaxTime.TotalCrossSection.calculate_t_bounds(s,ctx.m1,ctx.m2,ctx.m3,ctx.m4)
    a=ctx.particle_c===ctx.particle_d ? bounds.t_min/2 : bounds.t_min
    b=bounds.t_max
    ts=ntuple(i->a+(b-a)*(i-0.5)/16,16)
    sp=ctx.scattering_type===:qqbar ? AMP.prepare_s_propagator(proc,s,q,t,k) : nothing
    v=sum_amplitudes(ctx,s,ts,q,t,k,sp,1)
    isfinite(v) && v>0 || error("invalid amplitude sum for $proc")
    allocated_sweep(ctx,s,ts,q,t,k,sp,1)
    one=allocated_sweep(ctx,s,ts,q,t,k,sp,1)
    many=allocated_sweep(ctx,s,ts,q,t,k,sp,32)
    return (;channel=String(proc),t_nodes=length(ts),allocated_bytes=one,
        bytes_for_32_sweeps=many,s_inv_fm2=s)
end

function measure_amplitudes(dest)
    Threads.nthreads()==1 || error("use a single thread")
    BLAS.set_num_threads(1)
    ispath(dest) && error("use a new output file")
    rows=NamedTuple[]
    for (id,T,muB,xi,_,_) in filter(p->p[1] in ("iso_crossover","positive_finite_mu","ward_negative_K"),PANEL)
        pr=PANEL_SP.load_profile(startswith(id,"ward") ? "ward_moller_sphere_invariant_v1" : "invariant_mass_v1")
        rt=PANEL_SP.build_runtime(pr); bg=pr.background
        tf,mf=T/ħc_MeV_fm,muB/(3ħc_MeV_fm)
        opts=(model=rt.model,p_num=bg.p_nodes,t_num=bg.cos_nodes,residual_norm_max=1e-9)
        eq=GapTransportScanPhaseEquilibrium.solve_with_multiseed_governance(tf,mf,xi,opts)
        eq.converged && eq.residual_norm<=1e-9 || error("invalid equilibrium")
        state=PANEL_SP.point_state(pr,eq,tf,mf;xi)
        for proc in RelaxTime.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU
            push!(rows,merge((point=id,profile=pr.id,),measure_amplitude(proc,state,rt.sigma_cutoff)))
        end
    end
    CSV.write(dest,rows)
    println("Measured ",length(rows)," kernels; largest allocation at 16 / 512 t nodes: ",
        maximum(r->r.allocated_bytes,rows)," / ",maximum(r->r.bytes_for_32_sweeps,rows)," bytes")
end
length(ARGS)==1 || error("usage: NEW_OUTPUT.csv")
measure_amplitudes(abspath(only(ARGS)))
