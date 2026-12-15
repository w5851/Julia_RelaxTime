using TOML, LinearAlgebra, JSON3, ForwardDiff, StaticArrays, CSV
const WORK=abspath(ARGS[1]); println((VERSION,BLAS.get_num_threads(),pwd()));flush(stdout)
include(joinpath(WORK,"scripts/analysis/relaxtime/run_charged_gbu_freezeout_comparison.jl"))
const F=ChargedGBUFreezeoutComparison
const W=F.Workflow
const S=F.Scan
const h=Main.Constants_PNJL.ħc_MeV_fm
const cfg=W.validate_config(TOML.parsefile(W.DEFAULT_CONFIG))
const fine=F.numerical_settings("fine")
const pnum=Int(cfg["numerics"]["background_nodes"])
function gapD(m,sol,T)
  x=sol[1:5];mu=SVector{3}(sol[6:8])
  phi=SVector{3}(sol[1:3])
  masses=Models.calculate_mass_vec(m,phi)
  J=ForwardDiff.jacobian(z->Models.calculate_mass_vec(m,z),phi)
  condensate=ForwardDiff.gradient(y->Models.vacuum_contribution(m,y) + Models.thermal_contribution(m,y,x[4],x[5],mu,T;p_num=pnum,t_num=8,xi=0.), masses)
  return (;sing=svdvals(Matrix(J)), diff=condensate-phi, condensate)
end

function main()
 pts=JSON3.read(read("old.json",String)).points
 m=Models.create_model(:PNJL)
 dir="sensitivity3";mkpath(dir)
 for (i,item) in enumerate(pts)
    pt=item.point;e=pt.sqrt_s_NN_GeV
    trace=Any[]
    b=try W.background(m,pt,cfg;bqs_branch_trace=t->push!(trace,t))
    catch err
       isempty(trace) && rethrow()
       println("FAIL ",i," ",e," ",err);nothing
    end
    t=only(trace)
    if b===nothing
      write(joinpath(dir,"failure$i.json"),JSON3.write((;pt,t);allow_inf=true));continue
    end
    rows=NamedTuple[]
    for lo in (1e-6,1e-5,1e-4), n in (128,256)
        settings=merge(fine,(omega_lower_inv_fm=lo,omega_nodes=n))
        chs=Dict(ch=>S._channel_record(b.bg,ch,settings;route=F.ROUTE) for ch in S.CHANNELS)
        ratios=S._ratios(S.CHANNELS,chs)
        push!(rows,(;lo,n,ratios,channels=chs))
    end
    write(joinpath(dir,"s$i.json"),JSON3.write((;name=item.profile_name,e,b,rows,t.reason);allow_inf=true))
    if i==1 || i%5==0
        println((i,e,t.reason));flush(stdout)
    end
 end
 for item in pts
    pt=item.point;e=pt.sqrt_s_NN_GeV
    e in (14.5,17.27,9.25) && item.profile_name=="andronic2018" || continue
    b=W.background(m,pt,cfg)
    for ch in S.CHANNELS
       g=try W.channel_density(b.bg,ch,cfg,identity)
          catch err
            (;passed=false,reason=sprint(showerror,err),stack=sprint(Base.show_backtrace,catch_backtrace()))
          end
       write(joinpath(dir,"finite_$(e)_$(ch).json"),JSON3.write((;pt,b,ch,g);allow_inf=true))
       println(("finite",e,ch,g.passed));flush(stdout)
    end
 end
end
@time main()
