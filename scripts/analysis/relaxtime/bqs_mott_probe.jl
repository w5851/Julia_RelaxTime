# julia --project=. -t8 scripts/analysis/relaxtime/bqs_plane.jl pilot|rays|plane|survey|verify output_tag [shard count resolution]
using LinearAlgebra, TOML
include("run_q0_bqs_branch_pair.jl")
BLAS.set_num_threads(1)
const cfg=GW.validate_config(TOML.parsefile(GS.DEFAULT_CONFIG))
const mode,tag=ARGS[1:2]
const fine=FC.numerical_settings("fine")
const opt=mode=="verify" ? merge(fine,(mesh=512,cut_nodes=128,tail_nodes=128,omega_nodes=192,q_nodes=48,
    omega_lower_inv_fm=parse(Float64,ARGS[5]))) : FC.numerical_settings(get(ARGS,5,"fine"))
const C=GW.ChargedGBU
const h=HBARC_MEV_FM
const channels=(:pi_plus,:pi_minus,:K_plus,:K_minus)
function spectrum(bg,ch,idx)
    k=C.kernel(bg,ch,0.;cut_nodes=opt.cut_nodes,split_inv_fm=max(36.,28bg.T+2.))
    p=C.profile(k;mesh=opt.mesh,tail_nodes=opt.tail_nodes)
    roots=last(C.gap_roots(p))
    origin=C.inverse_propagator(p,0.)
    if (bg.T_MeV,bg.muB_MeV) in ((150.,0.),(180.,450.),(200.,500.))
        CSV.write(joinpath(tag,"phase_$(Int(bg.T_MeV))_$ch.csv"),[(;lambda=L,delta=-angle(C.inverse_propagator(p,L/h))) for L in 0.:1.:1800.])
    end
    return (;threshold=k.threshold*h,shift=k.shift*h,landau=k.landau*h,nroots=length(roots),
        pole=isempty(roots) ? NaN : (minimum(roots)-k.shift)*h,re0=real(origin),im0=imag(origin))
end
function calculate(model,t,b,idx,seed)
    sol=GW.background(model,GS.point(t,b),cfg;seed)
    bg=sol.bg
    mu=Models.conserved_mu_from_flavor(bg.mu...)
    rows=map(channels) do ch
        spec=spectrum(bg,ch,idx)
        rec=GS._channel_record(bg,ch,opt;route=FC.ROUTE)
        (;T=t,B=b,Q=h*mu.mu_Q,S=h*mu.mu_S,residual=bg.residual,ch,spec...,density=rec.density_inv_fm3,
          bound=sum(x.weight*x.bound for x in rec.rows),pair=sum(x.weight*x.pair for x in rec.rows),scattering=sum(x.weight*x.landau for x in rec.rows),passed=rec.passed,warnings=rec.endpoint_warning_shells,reason=rec.reason)
    end
    return rows,sol.seed
end

mkdir(tag)
const paths=[(0.,203:212),(1.,201:210),(2.,193:201),(2.5,180:196),(3.,171:190),(4.,158:178),(0.,150:150),(2.5,200:200),(1.,140:145),(2.,155:161),(2.5,145:163),(3.,138:161),(4.,129:154)]
Threads.@threads :greedy for i in eachindex(paths)
    x,ts=paths[i]
    model=Models.create_model(:PNJL)
    rows=NamedTuple[]
    for t in ts
        result,_=calculate(model,Float64(t),t*x,i,nothing)
        append!(rows,result)
    end
    CSV.write(joinpath(tag,"path$i.csv"),rows)
    println(i);flush(stdout)
end
println("DONE")

