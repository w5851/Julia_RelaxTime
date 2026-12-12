# Single-thread, all production gates enabled. Run from the repository root.
using JSON3, LinearAlgebra, TOML
include(joinpath(@__DIR__, "../../src/models/Models.jl"))
BLAS.set_num_threads(1)
Threads.nthreads() == 1 || error("use -t1")
const WF = Models.ChargedGBUWorkflow
const settings = TOML.parsefile(WF.DEFAULT_CONFIG)
const dense = "--dense" in ARGS
const config = if dense
    n = settings["numerics"]
    merge!(n,Dict("mesh"=>1024,"omega_nodes"=>192,"background_nodes"=>96,
        "q_orders"=>[32,64],"tail_order"=>16))
    path = tempname()*".toml"
    open(io -> TOML.print(io,settings),path,"w")
    path
else
    WF.DEFAULT_CONFIG
end
finite(x) = x isa Real && !isfinite(x) ? nothing : x
function measure(pt)
    m = @timed Models.solve_charged_meson_density_point(pt.T_MeV, pt.muB_MeV; config)
    r = m.value
    channels = map(pairs(r.channels) |> collect) do (ch,c)
        (; ch, density=finite(c.density), passed=c.passed, status=c.status,
            local_gate=get(c,:local_gate,nothing), q_relative=get(c,:q_relative,nothing),
            tail_fraction=get(c,:final_tail_fraction,nothing), omega_tail=get(c,:omega_tail_fraction,nothing),
            component=get(c,:component_relative,nothing), order=get(c,:final_order,nothing), reason=get(c,:reason,nothing))
    end
    (; T=pt.T_MeV, muB=pt.muB_MeV, seconds=m.time, bytes=m.bytes, compilation=m.compile_time,
        plus=finite(r.Kplus_over_pi_plus), minus=finite(r.Kminus_over_pi_minus), channels,
        accepted=r.plus_passed && r.minus_passed, residual=r.background.residual)
end
function run(points)
    println(JSON3.write((; host=gethostname(), cpu=Sys.CPU_NAME, julia=VERSION,
        threads=Threads.nthreads(), blas=BLAS.get_num_threads())))
    for (i,pt) in enumerate(dense ? points : Iterators.flatten(((first(points),),points)))
        row = try
            measure(pt)
        catch err
            err isa InterruptException && rethrow()
            (; T=pt.T_MeV, muB=pt.muB_MeV, accepted=false, reason=sprint(showerror,err))
        end
        println(JSON3.write(merge((; warmup=!dense && i==1,dense,),row)))
        flush(stdout)
    end
end
energies = filter(!=("--dense"),ARGS)
try
    run(Models.build_freezeout_scan_points(isempty(energies) ? settings["energies_GeV"] : parse.(Float64,energies)))
finally
    dense && rm(config;force=true)
end
