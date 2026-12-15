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

function details(m,c,pt,pn)
    jp = Models.GapParams(Float64(pt.T_MeV/h),Models.cached_nodes(pn,8),0.;p_num=pn,t_num=8,model_kind=:PNJL)
    mode = Models.FixedMuBConservedCharges(pt.muB_MeV/h,.4,0.)
    cv=Models.conserved_mu_from_flavor(c.mu_vec...)
    r=Models.Conditions._joint_conditions(m,mode,c.x_state,c.mu_vec,jp)
    phi = SVector{3}(c.x_state[1:3])
    J = ForwardDiff.jacobian(z->Models.calculate_mass_vec(m,z),phi)
    (; candidate=c,muB=Float64(cv.mu_B*h),muQ=Float64(cv.mu_Q*h),muS=Float64(cv.mu_S*h),
        field=r[1:5],charge=r[6:8],Jmin=minimum(svdvals(Matrix(J))))
end

using Printf
function main()
  cfgfile=W.readjson("old.json")
  m=Models.create_model(:PNJL); out="adversarial3"; mkpath(out)
  events=NamedTuple[]
  for item in cfgfile.points
    pt=item.point; e=pt.sqrt_s_NN_GeV
    f=@sprintf("energy_%03d.json",item.energy_index)
    raw=joinpath("raw","data","outputs","results","relaxtime","meson_density","freezeout_defaults_20261017_fine","points",item.profile_name,f)
    old=JSON3.read(read(raw,String))
    archived_seed=Float64.(old.background.seed)
    modern=W.readjson(joinpath("pair_v3","fine","points",item.profile_name,f))
    diag=gapD(m,archived_seed,pt.T_MeV/h)
    fstate=(;x_state=SVector{5}(archived_seed[1:5]),mu_vec=SVector{3}(archived_seed[6:8]))
    archive_res=details(m,fstate,pt,pnum)
    newres=details(m,(;x_state=SVector{5}(modern.background.seed[1:5]),mu_vec=SVector{3}(modern.background.seed[6:8])),pt,pnum)
    push!(events,(;name=item.profile_name,e,archive_res,newres,diag))
    if e in (2.35,2.4,2.7,7.7,9.25,9.5,12.32,14.5,16.,17.27,19.6)
      seed=archived_seed
      if item.profile_name=="andronic2018" && e in (14.5,17.27)
          seed=Float64.(JSON3.read(read("b2_current_$e.json",String);allow_inf=true).b.seed)
      end
      for pn in (48,96,192)
        cc=deepcopy(cfg);cc["numerics"]["background_nodes"]=pn
        trace=Any[]
        b=W.background(m,pt,cc;seed=seed,bqs_branch_trace=t->push!(trace,t))
        dt=maximum(abs,b.seed-Float64.(modern.background.seed))
        channels=Dict(c=>S._channel_record(b.bg,c,fine;route=F.ROUTE) for c in S.CHANNELS)
        ratios=S._ratios(S.CHANNELS,channels)
        t=only(trace)
        attempts=map(c->details(m,c,pt,pn),t.candidates)
        write(joinpath(out,"$(item.profile_name)_$(e)_$(pn).json"),JSON3.write((;pt,pn,seed,b,dt,ratios,attempts,t.roots,t.checks,t.reason,t.selected_index);allow_inf=true))
        println((item.profile_name,e,pn,dt,t.reason,ratios.plus_passed,ratios.minus_passed))
      end
      flush(stdout)
    end
  end
  write(joinpath(out,"archive_recheck.json"),JSON3.write(events;allow_inf=true))
end
@time main()
