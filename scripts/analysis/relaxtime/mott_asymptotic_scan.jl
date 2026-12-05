# Near-crossing refinement of the finite-q bound pole.
#
# The first Mott scan sampled q on a 0.2 fm^-1 grid, so the closest rooted point
# sat 0.037-0.05 fm^-1 away from the bisected crossing and was excluded from the
# log-log fit.  This script re-solves the same two freeze-out backgrounds once
# (and saves them), then probes fixed distances *below* each bisected crossing so
# that delta_th can be sampled down to ~1e-3 fm^-1.
#
# Settings and the root certification path are identical to mott_line_scan.jl.
using CSV
using JSON3

const ROOT = "D:/Desktop/Julia_RelaxTime"
include(joinpath(ROOT, "scripts", "analysis", "relaxtime", "audit_causal_gbu_validation.jl"))
const V = CausalGBUValidation
const R = V.R
using Main.Models

const OUT = joinpath(ROOT, "data", "outputs", "results", "relaxtime", "analysis",
    "charged_rpa_phase_backend", "q0_reuse_dense_20261205_v1", "mott_line")
const ENERGIES = [19.6, 200.0]
const CHANNELS = (:pi_plus, :K_plus)
const OFFSETS = [0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001]

function probe(bg, channel, q, s)
    b = R.bubble_at(bg, channel, q, s)
    ga = R.gap_audit(b, s)
    roots = sort([r.omega_inv_fm for r in ga.roots])
    lim = try
        R.threshold_phase_limit(b.inverse, b.threshold; phase_tol=s.phase_tol)
    catch err
        (phase=NaN, passed=false)
    end
    n = length(roots)
    return (q=q, n_roots=n,
        omega_pole=n > 0 ? maximum(roots) : NaN,
        threshold=b.threshold, landau=b.landau,
        gap_width=b.threshold - b.landau,
        delta_th=n > 0 ? b.threshold - maximum(roots) : NaN,
        contour_count=ga.contour_count, gap_passed=ga.passed,
        root_nodes_stable=ga.root_nodes_stable,
        threshold_phase_over_pi=lim.phase / pi,
        levinson_residual=lim.phase / pi - n,
        status=ga.status)
end

function main()
    crossing = CSV.File(joinpath(OUT, "mott_crossing.csv"))
    model = Models.create_model(:PNJL)
    profile = Models.load_freezeout_profile(profile="default")
    points = Models.build_freezeout_scan_points(ENERGIES; profile=profile, traversal=:sqrts_descending)
    s = R.Settings(mesh=512, ne=128, nw=4800, nq=24, lower=1e-5, upper=56.0, thermal=24.0)

    rows = NamedTuple[]
    bgs = NamedTuple[]
    for pt in points
        r = V.background(model, pt.T_MeV, pt.muB_MeV, 48)
        bg = r.bg
        push!(bgs, merge((sqrt_s_NN_GeV=pt.sqrt_s_NN_GeV,), r.row))
        println("[asym] s=$(pt.sqrt_s_NN_GeV) residual=$(r.bg.residual)")
        flush(stdout)
        for channel in CHANNELS
            row = only([c for c in crossing
                        if c.sqrt_s_NN_GeV == pt.sqrt_s_NN_GeV && c.channel == String(channel)])
            qc = (row.q_cross_lo + row.q_cross_hi) / 2
            for off in OFFSETS
                q = qc - off
                p = probe(bg, channel, q, s)
                push!(rows, merge((sqrt_s_NN_GeV=pt.sqrt_s_NN_GeV, channel=String(channel),
                    q_cross=qc, offset=off), p))
                println("[asym] $(pt.sqrt_s_NN_GeV) $(channel) off=$(off) n=$(p.n_roots) " *
                        "dth=$(isnan(p.delta_th) ? NaN : round(p.delta_th, sigdigits=4)) " *
                        "phase=$(round(p.threshold_phase_over_pi, sigdigits=4))")
                flush(stdout)
            end
        end
    end
    CSV.write(joinpath(OUT, "asymptotic_scan.csv"), rows)
    CSV.write(joinpath(OUT, "backgrounds.csv"), bgs)
    println("[asym] done")
end

main()
