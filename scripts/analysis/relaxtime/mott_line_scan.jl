# Trace the finite-q bound-state pole against the normal-gap threshold.
#
# For each retained energy and channel this scans q across the last rooted Gauss
# node and the first rootless one, records the certified pole energy, the normal
# gap (max(0, omega_Landau), omega_th), the threshold distance
#
#     delta_th(q) = omega_th(q) - omega_pole(q),
#
# and the one-sided threshold phase (Levinson residual).  The crossing is then
# bisected so that the bracket is reported instead of a single grid node.
#
# No physics setting is changed: same Settings as the dense freezeout production
# mesh, same certification path (two frequency resolutions + contour count).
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
        threshold_limit_passed=lim.passed,
        status=ga.status)
end

function bisect_crossing(bg, channel, s, q_root, q_noroot; steps=10)
    lo, hi = q_root, q_noroot
    for _ in 1:steps
        mid = (lo + hi) / 2
        p = probe(bg, channel, mid, s)
        if p.n_roots > 0
            lo = mid
        else
            hi = mid
        end
    end
    return (lo, hi)
end

function main()
    ispath(OUT) && error("refusing to overwrite $(OUT)")
    mkpath(OUT)
    model = Models.create_model(:PNJL)
    profile = Models.load_freezeout_profile(profile="default")
    points = Models.build_freezeout_scan_points(ENERGIES; profile=profile, traversal=:sqrts_descending)
    s = R.Settings(mesh=512, ne=128, nw=4800, nq=24, lower=1e-5, upper=56.0, thermal=24.0)

    scan_rows = NamedTuple[]
    crossing_rows = NamedTuple[]
    for pt in points
        r = V.background(model, pt.T_MeV, pt.muB_MeV, 48)
        bg = r.bg
        println("[mott] s=$(pt.sqrt_s_NN_GeV) T=$(pt.T_MeV) muB=$(pt.muB_MeV) residual=$(r.bg.residual)")
        flush(stdout)
        for channel in CHANNELS
            qs = collect(2.6:0.2:4.6)
            probes = [probe(bg, channel, q, s) for q in qs]
            for p in probes
                push!(scan_rows, merge((sqrt_s_NN_GeV=pt.sqrt_s_NN_GeV, channel=String(channel)), p))
                println("[mott] $(pt.sqrt_s_NN_GeV) $(channel) q=$(round(p.q, digits=3)) n=$(p.n_roots) " *
                        "dth=$(round(p.delta_th, digits=4)) lev=$(round(p.levinson_residual, digits=4)) " *
                        "contour=$(p.contour_count) passed=$(p.gap_passed)")
                flush(stdout)
            end
            rooted = [p.q for p in probes if p.n_roots > 0]
            rootless = [p.q for p in probes if p.n_roots == 0]
            if isempty(rooted) || isempty(rootless)
                push!(crossing_rows, (sqrt_s_NN_GeV=pt.sqrt_s_NN_GeV, channel=String(channel),
                    q_last_root=isempty(rooted) ? NaN : maximum(rooted),
                    q_first_rootless=isempty(rootless) ? NaN : minimum(rootless),
                    q_cross_lo=NaN, q_cross_hi=NaN, bracket_width=NaN,
                    note="no crossing inside the scanned window"))
                continue
            end
            q_root = maximum(rooted)
            q_noroot = minimum(filter(q -> q > q_root, rootless))
            lo, hi = bisect_crossing(bg, channel, s, q_root, q_noroot)
            push!(crossing_rows, (sqrt_s_NN_GeV=pt.sqrt_s_NN_GeV, channel=String(channel),
                q_last_root=q_root, q_first_rootless=q_noroot,
                q_cross_lo=lo, q_cross_hi=hi, bracket_width=hi - lo, note="bisected"))
            println("[mott] crossing $(pt.sqrt_s_NN_GeV) $(channel): [$lo, $hi]")
            flush(stdout)
        end
    end

    CSV.write(joinpath(OUT, "pole_threshold_scan.csv"), scan_rows)
    CSV.write(joinpath(OUT, "mott_crossing.csv"), crossing_rows)
    JSON3.write(joinpath(OUT, "mott_summary.json"),
        (settings=s, energies=ENERGIES, channels=collect(String.(CHANNELS)),
         crossing=crossing_rows))
    println("[mott] done: $(OUT)")
end

main()
