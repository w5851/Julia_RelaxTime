# Run with -t1 --gcthreads=1 --startup-file=no --project=. from a fresh process.
using JSON3, LinearAlgebra, Statistics
include(joinpath(@__DIR__, "../../src/models/Models.jl"))
BLAS.set_num_threads(1)
Threads.nthreads() == 1 || error("use -t1")
const h = Main.Constants_PNJL.ħc_MeV_fm
function sample(f, id, extract)
    f() # compile before timing, no solution reuse
    trials = [@timed f() for _ in 1:3]
    m = sort(trials; by=t->t.time)[2]
    println(JSON3.write(merge((; id, seconds=m.time, bytes=m.bytes,
        compilation=m.compile_time, timings=[t.time for t in trials]), extract(m.value))))
    flush(stdout)
end
summary_eq(r) = (; converged=r.converged, residual=r.residual_norm,
    pressure=r.pressure, rho=r.rho_norm, entropy=r.entropy, energy=r.energy,
    masses=Tuple(r.masses), mu=Tuple(r.mu_vec), state=Tuple(r.x_state))
function run_panel()
    println(JSON3.write((; host=gethostname(), cpu=Sys.CPU_NAME, julia=string(VERSION),
        threads=Threads.nthreads(), blas=BLAS.get_num_threads())))
    model = Models.create_model(:PNJL)
    for xi in (0., -0.3, 0.4)
        kw = (; p_num=96, t_num=24, xi, iterations=300, residual_norm_max=1e-10)
        T, mu = 160/h, 90/h
        sample("FixedMu/$xi", summary_eq) do
            Models.solve(model, Models.FixedMu(), T, mu; kw...)
        end
        for mode in (Models.FixedRho(0.5), Models.FixedAsymmetricRho(0.5,1.,0.),
                     Models.FixedMuBConservedCharges(300/h), Models.FixedEntropy(1.5),
                     Models.FixedSigma(18.))
            sample("$(nameof(typeof(mode)))/$xi", summary_eq) do
                Models.solve(model, mode, T; kw...)
            end
        end
    end
    for T in (100., 200., 240.)
        sample("temperature/$T", summary_eq) do
            Models.solve(model, Models.FixedMu(), T/h, 30/h; p_num=96,t_num=24,residual_norm_max=1e-10)
        end
    end
    mktempdir() do dir
        summary_scan(r) = (; success=r.success, failure=r.failure)
        for continuation in (:single_pass,:palc)
            sample("Tmu/$continuation",summary_scan) do
                Models.run_tmu_scan(; T_values=[120.], mu_values=collect(0.:20.:380.),
                    xi_values=[0.], p_num=96,t_num=24, continuation, overwrite=true,
                    resume=false, output_path=joinpath(dir,"tmu.csv"))
            end
        end
        sample("Trho/auto",summary_scan) do
            Models.run_trho_scan(; T_values=[120.],rho_values=collect(range(0.1,3.5;length=20)),
                xi_values=[0.],constraint_mode=:fixed_rho,p_num=96,t_num=24,
                overwrite=true,resume=false,output_path=joinpath(dir,"trho.csv"))
        end
    end
end
run_panel()
