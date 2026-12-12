# Energy-resolved dominant channel and species-weight decomposition.
include(joinpath(@__DIR__, "run_frozen_transport_scan.jl"))
include(joinpath(@__DIR__, "run_frozen_meson_spectra.jl"))

function _integrate_invariant_mass_bin(as, process, problem, tab, point, w_lo, w_hi)
    w_lo < w_hi || return 0.0
    ctx, cfg = problem.context, problem.sampling
    qp, tp = ctx.quark_params, ctx.thermo_params
    ts = merge(tp, (point_scattering=point, split_transfer=true))
    L = Main.Constants_PNJL.Λ_inv_fm
    breaks = Float64[w_lo, w_hi]
    for m in (qp.m.u, qp.m.d, qp.m.s), w in (2m, 2 * hypot(m, L))
        w_lo < w < w_hi && push!(breaks, w)
    end
    sort!(unique!(breaks))
    samples = Dict{Float64,Float64}()
    function integrand(w)
        ps, _, _ = as._pair_kinematics(tab.pair, w)
        s = w * w
        sig = get!(samples, s) do
            z = RT_FROZEN.TotalCrossSection.total_cross_section(
                process, s, qp, ts, ctx.K_coeffs; n_points=ctx.n_sigma_points
            )
            isfinite(z) && z >= 0 || throw(DomainError((s, z), "invalid cross section"))
            z
        end
        return sig * w * ps^2 * as._shape_at(tab, w)
    end
    low = as._cached_interval_grid(0.0, 1.0, 8)
    high = as._cached_interval_grid(0.0, 1.0, 16)
    function rule(lo, hi, quad)
        x, weights = quad
        acc = 0.0
        h = hi - lo
        for j in eachindex(x)
            w = lo + h * sinpi(x[j] / 2)^2
            acc += weights[j] * sinpi(x[j]) * integrand(w)
        end
        return acc * (π * h / 2)
    end
    function cell(lo, hi, depth)
        coarse = rule(lo, hi, low)
        fine = rule(lo, hi, high)
        return (; lo, hi, depth, value=fine, error=2 * abs(coarse - fine))
    end
    cells = [cell(lo, hi, 0) for (lo, hi) in zip(breaks, @view(breaks[2:end])) if hi - lo > 16 * eps(hi)]
    isempty(cells) && return 0.0
    rate = sum(c -> c.value, cells)
    err = sum(c -> c.error, cells)
    tol_rel = cfg.rtol / 2
    while err > cfg.atol + tol_rel * abs(rate)
        j = argmax([c.error for c in cells])
        worst = cells[j]
        lo, hi, depth = worst.lo, worst.hi, worst.depth
        depth < min(24, cfg.max_rounds) && length(cells) < cfg.max_nodes ||
            throw(ArgumentError("invariant mass bin failed to converge: $process $lo $hi"))
        mid = (lo + hi) / 2
        cells[j] = cell(lo, mid, depth + 1)
        push!(cells, cell(mid, hi, depth + 1))
        rate = sum(c -> c.value, cells)
        err = sum(c -> c.error, cells)
    end
    return rate
end

function mechanism_main(args)
    length(args) == 3 || error("INPUT OUTPUT PROFILE")
    input, outdir, profile_name = args
    runtime = SP_FROZEN.build_runtime(SP_FROZEN.load_profile(profile_name))
    rows = collect(CSV.File(input))
    mkpath(outdir)
    spectrum, areas, poles = NamedTuple[], NamedTuple[], NamedTuple[]
    as = RT_FROZEN.AverageScatteringRate
    hc = Main.Constants_PNJL.ħc_MeV_fm
    for (index, row) in enumerate(rows)
        id = frozen_row_id(row, index)
        qp, tp, n, _ = frozen_background(row)
        state = SP_FROZEN.fixed_point_state(runtime.profile, qp, tp)
        for meson in (:pi, :K)
            pole = spectral_pole(meson, state, nothing)
            threshold = RT_FROZEN.MottTransition.mott_threshold_mass(meson, qp)
            push!(poles, (point_id=id, T_MeV=row.T_MeV, xi=row.xi, meson=String(meson),
                mass_MeV=pole.mass * hc, width_MeV=pole.width * hc, threshold_MeV=threshold * hc,
                residual=pole.residual, status=pole.status))
        end
        point = RT_FROZEN.PolarizationCache.PointScatteringContext(interpolate_static=true)
        shapes = Dict{Tuple{Float64,Float64,Bool,Float64,Float64,Bool},as.PairShapeTable}()
        problem = as._prepare_rate_problem(:dubar_to_dubar, state.quark_params, state.thermo_params,
            state.K_coeffs; runtime.tau_kwargs...)
        cache = as._build_invariant_mass_cache(:dubar_to_dubar, problem; point_context=point, shapes=shapes)
        tab = first(values(shapes))
        threshold = 2 * qp.m.u
        w_min, w_max = sqrt.(problem.context.bounds)
        for excess in range(0.01, 500.0; length=401)
            s = (threshold + excess / hc)^2
            s < last(problem.context.bounds) || continue
            sigma = as.get_sigma(cache, s; direct=true)
            push!(spectrum, (point_id=id, T_MeV=row.T_MeV, xi=row.xi,
                excess_energy_MeV=excess, sqrt_s_MeV=sqrt(s) * hc, sigma_fm2=sigma))
        end
        bounds = (0.0, 25.0, 75.0, 150.0, Inf)
        contributions = zeros(4)
        for j in 1:4
            lo = max(w_min, threshold + bounds[j] / hc)
            hi = isinf(bounds[j + 1]) ? w_max : min(w_max, threshold + bounds[j + 1] / hc)
            contributions[j] = _integrate_invariant_mass_bin(as, :dubar_to_dubar, problem, tab, point, lo, hi)
        end
        isapprox(sum(contributions), cache.rate; rtol=5e-4) || error("energy partition mismatch")
        for j in 1:4
            push!(areas, (point_id=id, T_MeV=row.T_MeV, xi=row.xi,
                lower_excess_MeV=bounds[j], upper_excess_MeV=bounds[j + 1],
                rate_contribution=contributions[j], total_rate=cache.rate,
                inverse_ubar_contribution=n.u * contributions[j]))
        end
        frozen_atomic_csv(joinpath(outdir, "spectrum.csv"), spectrum)
        frozen_atomic_csv(joinpath(outdir, "thermal_areas.csv"), areas)
        frozen_atomic_csv(joinpath(outdir, "poles.csv"), poles)
        println("MECHANISM_DONE ", id, " ", cache.rate)
        flush(stdout)
    end
    write(joinpath(outdir, "manifest.json"), JSON3.write((input_sha256=bytes2hex(sha256(read(input))),
        profile=SP_FROZEN.effective_config(runtime.profile), rows=length(rows),
        energy_partition_MeV=(0, 25, 75, 150), source_sha=get(ENV, "PNJL_SOURCE_TREE_SHA256", "unrecorded"))))
end

if abspath(PROGRAM_FILE) == @__FILE__
    mechanism_main(ARGS)
end
