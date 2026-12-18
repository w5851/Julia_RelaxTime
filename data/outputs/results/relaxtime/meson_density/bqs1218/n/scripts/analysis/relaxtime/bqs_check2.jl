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
    if mode=="pilot"
        CSV.write(joinpath(tag,"phase_$(idx)_$ch.csv"),[(;lambda=L,delta=-angle(C.inverse_propagator(p,L/h))) for L in 0.:1.:1500.])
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
          passed=rec.passed,warnings=rec.endpoint_warning_shells,reason=rec.reason)
    end
    return rows,sol.seed
end
function path(i)
    if mode=="verify"
        return [(t,t*2.5) for t in (139.75+i/4):1.:153.75] |> a -> vcat(a,[(t,t*2.5) for t in (185.75+i/4):1.:196.75])
    elseif mode=="pilot"
        return [[(146.6536850827839,363.99053847224155),(20.,0.),(100.,0.),(150.,0.),(200.,0.),(220.,0.),
             (140.,350.),(160.,400.),(180.,450.),(200.,500.),(220.,900.),(180.,800.),(100.,800.),(40.,160.)][i]]
    elseif mode=="rays" || i>101
        i>101 && (i-=101)
        return [(Float64(t),t*(0.,1.,2.,2.5,3.,4.)[i]) for t in reverse(20:220)]
    end
    @assert mode in ("plane","survey")
    return [(20. + 2*(i-1),b) for b in 0.:5.:900.]
end
function runpath(i)
    file=joinpath(tag,"path$i.csv")
    isfile(file) && return
    model=Models.create_model(:PNJL)
    seed=nothing
    table=NamedTuple[]
    for (t,b) in path(i)
        try
            rows,seed=calculate(model,t,b,i,seed)
            append!(table,rows)
        catch err
            err isa InterruptException && rethrow()
            seed=nothing
            open(joinpath(tag,"fail$i.txt"),"a") do io
                println(io,(t,b,sprint(showerror,err)))
            end
        end
    end
    if !isempty(table)
        CSV.write(file*".part",table)
        mv(file*".part",file)
    end
    println((time(),i,length(table)));flush(stdout)
end
mkpath(tag)
println((VERSION,Threads.nthreads(),opt,time()));flush(stdout)
ids=collect(parse(Int,get(ARGS,3,"1")):parse(Int,get(ARGS,4,"1")):(mode=="verify" ? 4 : mode=="pilot" ? 14 : mode=="rays" ? 6 : 101))
mode=="survey" && append!(ids,101 .+ collect(parse(Int,ARGS[3]):parse(Int,ARGS[4]):6))
reverse!(ids)
mode!="pilot" && calculate(Models.create_model(:PNJL),146.6536850827839,363.99053847224155,1,nothing)
Threads.@threads :greedy for i in ids
    runpath(i)
end
println("DONE")
