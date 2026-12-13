# Warm single-thread end-to-end measurements with identical solver and grid controls.
using JSON3, LinearAlgebra
include(joinpath(@__DIR__, "../../src/models/Models.jl"))
BLAS.set_num_threads(1)
Threads.nthreads() == 1 || error("use -t1")
function sample(f,id)
    f()
    trials = [@timed f() for _ in 1:3]
    m = sort(trials; by=t->t.time)[2]
    println(JSON3.write((; id, seconds=m.time, bytes=m.bytes, compilation=m.compile_time,
        timings=[t.time for t in trials], m.value...)))
    flush(stdout)
end
function phase_point(t,n,opts)
    d = Models.solve_gap_and_phase_shift_meson_density_point(t,0.;opts...,
        density_kwargs=(; q_nodes=n, qmax=12., omega_min=.05, omega_max=10.,
            omega_nodes=n, eta=1e-6)).phase_shift_meson_density
    return (; n_pi=d.n_pi, n_K=d.n_K, ratio=d.kpi_ratio)
end

# Accuracy only. Use the stored xi=0 K and pi thresholds as fixed sampling
# coordinates on both versions, without re-fitting a threshold to each grid.
function mott_panel(opts,dense,fine)
    thresholds = fine ? (206.65485494613648,) : (206.65485494613648,207.4031411933899)
    orders = fine ? (dense ? (1536,) : (768,1536,3072)) :
                    (dense ? (384,768) : (96,192,384))
    for T0 in thresholds, offset in (-0.01,0.01)
        T = T0 + offset
        for n in orders
            point = phase_point(T/Main.Constants_PNJL.ħc_MeV_fm,n,opts)
            println(JSON3.write((; id="phase/$T/$n", T0, offset, point...)))
            flush(stdout)
        end
    end
end
function run_panel()
    println(JSON3.write((; host=gethostname(), cpu=Sys.CPU_NAME, julia=string(VERSION),
        threads=Threads.nthreads(), blas=BLAS.get_num_threads())))
    dense = "--dense" in ARGS
    opts = (; mesons=(:pi,:K), p_num=96, t_num=24)
    "--mott" in ARGS && return mott_panel(opts,dense,"--fine" in ARGS)
    for T in (208.,220.)
        t = T/Main.Constants_PNJL.ħc_MeV_fm
        for xi in (dense ? () : (0.,-0.3,0.4))
            sample("mass/$T/$xi") do
                r = Models.solve_gap_and_meson_point(t,0.;xi,p_num=96,t_num=24)
                (; modes=[(; meson=k, mass=v.mass, gamma=v.gamma, converged=v.converged,
                    residual=v.residual) for (k,v) in pairs(r.meson_results)])
            end
        end
        for n in (dense ? (192,384,768) : (48,96))
            sample("phase/$T/$n") do
                phase_point(t,n,opts)
            end
        end
        for n in (dense ? (64,128,256) : (16,32))
            sample("qpole/$T/$n") do
                d = Models.solve_gap_and_strict_bw_meson_density_point(t,0.;opts...,
                    density_kwargs=(; stage=:stage2_qpole, q_nodes=n, qmax=12., omega_max=10.,
                        omega_nodes=dense ? 6n : 96, solver_iterations=20, pole_residual_norm_max=1e-6,
                        pole_require_converged=true)).strict_bw_meson_density
                details(x) = (; accepted=count(x.accepted_flags), total=length(x.accepted_flags),
                    max_residual=maximum(x.residual_norms[x.accepted_flags]; init=0.0), mode=x.mode)
                (; n_pi=d.n_pi, n_K=d.n_K, ratio=d.kpi_ratio,
                    pi_audit=details(d.pi_density), K_audit=details(d.k_density))
            end
        end
    end
end
run_panel()
