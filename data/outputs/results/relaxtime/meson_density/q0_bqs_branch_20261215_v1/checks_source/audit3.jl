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
function pass!(id,m,pts,seed,pn,with_channels)
 cc=deepcopy(cfg);cc["numerics"]["background_nodes"]=pn
 dir=joinpath("records3",id);mkpath(dir)
 for (i,item) in enumerate(pts)
    pt=item.point;e=pt.sqrt_s_NN_GeV
    trace=Any[]
    b=try W.background(m,pt,cc;seed=seed,bqs_branch_trace=t->push!(trace,t))
    catch err
       isempty(trace) && rethrow()
       println("FAIL ",id," ",e," ",err);nothing
    end
    t=only(trace)
    attempts=map(c->details(m,c,pt,pn),t.candidates)
    channels=b===nothing || !with_channels ? nothing : Dict(ch=>S._channel_record(b.bg,ch,fine;route=F.ROUTE) for ch in S.CHANNELS)
    ratios=channels===nothing ? nothing : S._ratios(S.CHANNELS,channels)
    ok=channels===nothing ? false : all(r.passed for r in values(channels))
    obj=(;id,pn,pt,energy=e,profile_name=item.profile_name,background=b,seed,channels,ratios,ok,attempts,
         t.roots,t.checks,t.eligible,t.selected_index,t.reason)
    write(joinpath(dir,string(i)*".json"),JSON3.write(obj;allow_inf=true))
    if i==1 || i%10==0 || !ok && with_channels || t.reason!==:unique_bqs_phase
        println((id,i,e,t.reason,b===nothing ? nothing : b.bg.residual,ok));flush(stdout)
    end
    b!==nothing && (seed=b.seed)
 end
end
function main()
 oldrun=JSON3.read(read("old.json",String))
 m=Models.create_model(:PNJL)
 for scope in ("pub","live"), profile in F.DEFAULT_PROFILES
    pts=scope=="pub" ? filter(x->x.profile_name==profile,oldrun.points) : F.comparison_points([profile],F.DEFAULT_ENERGIES)
    name=scope*"_"*profile
    pass!(name*"_down",m,pts,copy(Models.QUARK_SEED_5),pnum,true)
    pass!(name*"_up",m,reverse(pts),copy(Models.HADRON_SEED_5),pnum,true)
 end
 for profile in F.DEFAULT_PROFILES
    es=[12.32,13.,13.5,14.,14.4,14.5,14.6,15.,15.5,16.,16.5,17.,17.17,17.27,17.37,17.5,18.,19.,19.6,20.]
    pts=F.comparison_points([profile],es)
    for pn in (48,96,192)
        pass!("dense_$(profile)_$(pn)_down",m,pts,copy(Models.QUARK_SEED_5),pn,true)
        pass!("dense_$(profile)_$(pn)_up",m,reverse(pts),copy(Models.HADRON_SEED_5),pn,true)
    end
 end
end
@time main()
