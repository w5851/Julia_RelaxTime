"""Regenerate the twelve-point phase-guided transport baseline.

`tests/baselines/relaxtime/baseline_invariant_mass_transport_v1.csv` records
`candidate`/`qualified_candidate` from the pinned `invariant_mass_v1` profile
and `reference` from the tighter companion `invariant_mass_reference_v1`. Both
are driven through the same production entrypoint that the regression exercises.

The script never writes into `tests/baselines/`: the target must not exist yet,
so every run produces a reviewable candidate.
"""

using CSV
using JSON3
using SHA

const _ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const _BASELINE_DIR = joinpath(_ROOT, "tests", "baselines", "relaxtime")
const _SOURCE_CSV = let cur = joinpath(_BASELINE_DIR, "baseline_invariant_mass_transport_v1.csv")
    isfile(cur) ? cur : joinpath(_BASELINE_DIR, "baseline_thermal_weighted_transport_v4.csv")
end
const _REFERENCE_PROFILE = joinpath(_ROOT, "config", "models", "pnjl", "transport_sampling",
                                    "invariant_mass_reference_v1.toml")

Base.include(Main, joinpath(_ROOT, "scripts", "relaxtime", "run_phase_guided_transport_scan.jl"))

const OBSERVABLES = ("tau_u", "tau_d", "tau_s", "tau_ubar", "tau_dbar", "tau_sbar",
                     "eta_over_s", "zeta_over_s", "sigma_over_T")

function scan_point(; outdir, T_MeV, muB_MeV, xi, profile=nothing)
    mkpath(outdir)
    path = joinpath(outdir, "phase_guided_transport_scan.csv")
    if isfile(path)
        cached = collect(CSV.File(path; comment="#"))
        if !isempty(cached)
            println("    reusing $path"); flush(stdout)
            return only(cached)
        end
    end
    args = ["--outdir", outdir, "--mode", "fixed-T-sparse-muB", "--channel-diagnostics",
            "--T-list", string(T_MeV), "--muB-list", string(muB_MeV), "--xi-list", string(xi)]
    profile === nothing || append!(args, ["--sampling-profile", profile])
    opts = Main.PhaseGuidedCLI.parse_args(args)
    context = Main.ProvenanceMetadata.new_run_context("transport_baseline_refresh", args)
    Main.run_phase_guided_scan(opts, context; phase_reference=Main._load_runtime_phase_reference(opts))
    isfile(path) || error("scan produced no CSV at $path")
    scanned = collect(CSV.File(path; comment="#"))
    if isempty(scanned)
        error("scan skipped the point (empty CSV) at T=$T_MeV muB=$muB_MeV xi=$xi")
    end
    row = only(scanned)
    Bool(row.converged) || error("point did not converge: T=$T_MeV muB=$muB_MeV xi=$xi")
    return row
end

function main(args)
    length(args) == 1 || error("usage: export_phase_guided_twelve_point_baseline.jl <new-candidate.csv>")
    target = abspath(args[1])
    ispath(target) && error("refusing to overwrite existing target: $target")
    isfile(_SOURCE_CSV) || error("missing recorded baseline: $_SOURCE_CSV")
    isfile(_REFERENCE_PROFILE) || error("missing reference profile: $_REFERENCE_PROFILE")

    Threads.nthreads() == 1 || error("run the baseline export with JULIA_NUM_THREADS=1 " *
                                     "(current nthreads = $(Threads.nthreads()))")
    recorded = collect(CSV.File(_SOURCE_CSV))
    points = unique((p.point_id, Float64(p.T_MeV), Float64(p.muB_MeV), Float64(p.xi)) for p in recorded)
    sort!(points, by=p -> p[1])
    println("  points = ", length(points), "  observables = ", length(OBSERVABLES))
    flush(stdout)

    workroot = get(ENV, "TRANSPORT_BASELINE_WORKROOT", tempname())
    mkpath(workroot)
    println("  workroot = $workroot"); flush(stdout)
    rows = NamedTuple[]
    for (id, T, muB, xi) in points
        println("  computing $id (T=$T muB=$muB xi=$xi)"); flush(stdout)
        cand = scan_point(; outdir=joinpath(workroot, id, "candidate"), T_MeV=T, muB_MeV=muB, xi=xi,
                           profile="invariant_mass_v1")
        ref = scan_point(; outdir=joinpath(workroot, id, "reference"), T_MeV=T, muB_MeV=muB, xi=xi,
                          profile=_REFERENCE_PROFILE)
        for observable in OBSERVABLES
            candidate = Float64(getproperty(cand, Symbol(observable)))
            reference = Float64(getproperty(ref, Symbol(observable)))
            (isfinite(candidate) && candidate > 0) || error("non-finite candidate $observable at $id")
            (isfinite(reference) && reference > 0) || error("non-finite reference $observable at $id")
            relative = abs(candidate / reference - 1)
            relative <= 0.01 || println("    warning: $id $observable candidate/reference differ by ",
                                        round(100relative, digits=3), "%")
            push!(rows, (point_id=id, T_MeV=T, muB_MeV=muB, xi=xi, observable=observable,
                         candidate=candidate, reference=reference, qualified_candidate=candidate))
        end
    end

    sort!(rows, by=row -> (row.point_id, row.observable))
    CSV.write(target, rows; header=[:point_id, :T_MeV, :muB_MeV, :xi, :observable,
                                    :candidate, :reference, :qualified_candidate])
    println("wrote $(length(rows)) candidate rows to $target")
    println("candidate sha256 = ", bytes2hex(sha256(read(target))))
end

main(ARGS)
