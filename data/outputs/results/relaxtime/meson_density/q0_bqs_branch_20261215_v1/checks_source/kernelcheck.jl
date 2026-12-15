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

using Printf
function run()
  dir="kernelcheck";mkpath(dir)
  for item in W.readjson("old.json").points
    f=@sprintf("energy_%03d.json",item.energy_index)
    raw=joinpath("raw","data","outputs","results","relaxtime","meson_density","freezeout_defaults_20261017_fine","points",item.profile_name,f)
    old=JSON3.read(read(raw,String));bg=W.restore_background(old.background)
    channels=Dict(c=>S._channel_record(bg,c,fine;route=F.ROUTE) for c in S.CHANNELS)
    ratios=S._ratios(S.CHANNELS,channels)
    write(joinpath(dir,item.profile_name*"_"*f),JSON3.write((;item,channels,ratios);allow_inf=true))
    if item.energy_index%10==0
        println((item.profile_name,item.energy_index,ratios));flush(stdout)
    end
  end
end
@time run()
