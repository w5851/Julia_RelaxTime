function _production_temperature_grid(T_start::Float64, T_end::Float64, dT::Float64)
    dT > 0 || error("dT must be positive")
    T_end >= T_start || error("T_end must be >= T_start")
    temps = collect(T_start:dT:T_end)
    if isempty(temps) || temps[end] < T_end
        push!(temps, T_end)
    end
    return unique(Float64.(temps))
end

"""Return the request-scoped Maxwell solver tolerance for production.

`area_tol_good` is always active.  Rho and temperature area gates enter only
when their corresponding geometry certificate is enabled.  Keeping the
derived value in one helper prevents the internal bisection and outer gate
from silently drifting apart while preserving the public solver default.
"""
function _production_maxwell_solver_tol(cfg::ProductionPipelineConfig)
    active = Float64[cfg.area_tol_good]
    cfg.rho_geometry_convergence && push!(active, cfg.rho_maxwell_area_tol)
    cfg.adaptive_temperature && push!(active, cfg.temperature_maxwell_area_tol)
    return _derive_maxwell_solver_tol(active)
end

function _production_maxwell_options(cfg::ProductionPipelineConfig)
    # Production uses the endpoint-feasibility validated dense candidate
    # scan; the public default remains the historical 64-point scan.
    return (; tol_area=_production_maxwell_solver_tol(cfg),
        candidate_steps=MAX_CANDIDATE_STEPS,
        candidate_policy=cfg.rho_hybrid_verification.candidate_policy)
end

function _production_maxwell_or_empty(cres, cfg::ProductionPipelineConfig)
    maxwell = get(cres, :maxwell, MaxwellResult())
    !cres.sres.has_s_shape && return MaxwellResult(
        true, nothing, nothing, nothing, 0.0, 0, Dict{Symbol, Any}(:reason => "no_s_shape"),
    )
    _maxwell_result_satisfies_tol(maxwell, _production_maxwell_solver_tol(cfg)) && return maxwell
    # Preserve the public-core failure diagnostics (candidate/crossing counts,
    # endpoint dependence and strict bisection reason) while withholding any
    # non-converged scalar geometry from production consumers.
    return MaxwellResult(false, nothing, nothing, nothing, maxwell.area_residual,
        maxwell.iterations, copy(maxwell.details))
end

function _production_eval_filename(T::Float64, level::Int, pass::Int)
    t_token = replace(@sprintf("%.6f", T), "." => "p", "-" => "m")
    return "prod_eval_T$(t_token)_L$(level)_P$(pass).csv"
end

function _append_scan_csv!(aggregate_csv::String, source_csv::String)
    isfile(source_csv) || return
    lines = readlines(source_csv)
    isempty(lines) && return
    if !isfile(aggregate_csv)
        mkpath(dirname(aggregate_csv))
        open(aggregate_csv, "w") do io
            for line in lines
                println(io, line)
            end
        end
        return
    end
    open(aggregate_csv, "a") do io
        for line in lines[2:end]
            println(io, line)
        end
    end
end

function _run_single_temperature_production_scan(
        aggregate_csv::String,
        eval_dir::String,
        T_mid::Float64,
        rho_eval::Vector{Float64},
        xi::Float64,
        reverse_rho::Bool,
        seed_policy::Symbol,
        solver_backend::Symbol,
        model_kind::Symbol,
        p_num::Int,
        t_num::Int,
        thermo_quadrature_kwargs::NamedTuple,
        iterations::Int,
        level::Int,
        pass::Int,
        work_telemetry::Union{Nothing, SolverWorkTelemetry}=nothing;
        continuation::Symbol=:auto)
    out_csv = joinpath(eval_dir, _production_eval_filename(T_mid, level, pass))
    stats = run_trho_scan(;
        T_values=[Float64(T_mid)],
        rho_values=rho_eval,
        xi_values=[Float64(xi)],
        output_path=out_csv,
        overwrite=true,
        resume=false,
        reverse_rho=reverse_rho,
        seed_policy=seed_policy,
        continuation=continuation,
        solver_backend=solver_backend,
        model_kind=model_kind,
        p_num=p_num,
        t_num=t_num,
        thermo_quadrature_kwargs...,
        iterations=iterations,
        work_telemetry=work_telemetry,
    )
    local_curves = load_curves_from_trho_csv(out_csv; xi=Float64(xi), min_points=3)
    if isempty(local_curves)
        return (curve=nothing, stats=stats, out_csv=out_csv)
    end
    local_key = first(sort(collect(keys(local_curves))))
    return (curve=local_curves[local_key], stats=stats, out_csv=out_csv)
end

function _rho_support_fine_grid(base_rho_grid::Vector{Float64}, fine_step::Float64)
    first_rho = first(base_rho_grid)
    last_rho = last(base_rho_grid)
    fine_step > 0 || throw(ArgumentError("rho_support_fine_step must be positive"))
    span = last_rho - first_rho
    count = span / fine_step
    isapprox(count, round(count); atol=1e-9, rtol=0.0) || throw(ArgumentError(
        "rho_support_fine_step must divide the rho span exactly",
    ))
    return Float64.(collect(range(first_rho, last_rho; length=Int(round(count)) + 1)))
end

function _validate_rho_support_grid(base_rho_grid::Vector{Float64}, fine_step::Float64)
    length(base_rho_grid) >= 2 || throw(ArgumentError("rho_support_cascade requires at least two rho points"))
    all(diff(base_rho_grid) .> 0) || throw(ArgumentError(
        "rho_support_cascade requires a strictly increasing coarse rho_grid",
    ))
    coarse_step = first(diff(base_rho_grid))
    all(isapprox(step, coarse_step; atol=1e-9, rtol=0.0) for step in diff(base_rho_grid)) ||
        throw(ArgumentError("rho_support_cascade requires a uniformly spaced coarse rho_grid"))
    fine_step < coarse_step || throw(ArgumentError(
        "rho_support_fine_step must be strictly smaller than the coarse rho step",
    ))
    ratio = coarse_step / fine_step
    isapprox(ratio, round(ratio); atol=1e-9, rtol=0.0) || throw(ArgumentError(
        "rho_support_fine_step must divide every coarse rho interval exactly",
    ))
    _rho_support_fine_grid(base_rho_grid, fine_step)
    return nothing
end

function _production_session_rows(session, T::Float64, xi::Float64)
    rows = NamedTuple[]
    for rho in TrhoScan.rho_session_slice_rhos(session, T, xi)
        row = get(session.cache, (T, xi, rho), nothing)
        row === nothing || push!(rows, row)
    end
    sort!(rows; by=row -> row.rho)
    return rows
end

function _existing_session_keys(path::String)
    keys = Set{Tuple{Float64, Float64, Float64}}()
    isfile(path) || return keys
    for (line_number, line) in enumerate(readlines(path))
        line_number == 1 && continue
        fields = split(line, ','; limit=4)
        length(fields) >= 3 || continue
        T, rho, xi = (tryparse(Float64, fields[i]) for i in 1:3)
        any(isnothing, (T, rho, xi)) && continue
        push!(keys, (T, xi, rho))
    end
    return keys
end

function _production_session_curve(session, T::Float64, xi::Float64)
    rows = _production_session_rows(session, T, xi)
    isempty(rows) && return nothing, rows
    all(row -> row.converged && row.finite, rows) || return nothing, rows
    return ([row.muq_MeV for row in rows], [row.rho for row in rows]), rows
end

function _write_session_row!(io, written::Set{Tuple{Float64, Float64, Float64}}, row,
        T::Float64, xi::Float64, p_num::Int, t_num::Int, thermo_quadrature_kwargs::NamedTuple)
    key = (T, xi, row.rho)
    key in written && return false
    TrhoScan._write_row(io, T, row.rho, xi, row.result, row.message;
        p_num=p_num, t_num=t_num, thermo_quadrature_kwargs...)
    push!(written, key)
    return true
end

function _production_session_scan!(session, io, written, T::Float64, xi::Float64,
        rho_values::Vector{Float64}, reverse_rho::Bool, p_num::Int, t_num::Int,
        thermo_quadrature_kwargs::NamedTuple)
    order = reverse_rho ? reverse(rho_values) : rho_values
    TrhoScan.prepare_rho_path!(session, T, xi, order)
    for rho in order
        row = TrhoScan.rho_point!(session, T, xi, rho)
        _write_session_row!(io, written, row, T, xi, p_num, t_num, thermo_quadrature_kwargs)
    end
    return _production_session_curve(session, T, xi)
end

function _production_session_scan_hybrid!(session, io, written, T::Float64, xi::Float64,
        rho_values::Vector{Float64}, selected_points::Set{Float64}, reverse_rho::Bool,
        p_num::Int, t_num::Int, thermo_quadrature_kwargs::NamedTuple)
    order = reverse_rho ? reverse(rho_values) : rho_values
    TrhoScan.prepare_rho_path!(session, T, xi, order)
    for rho in order
        row = TrhoScan.rho_point!(session, T, xi, rho; targeted=rho in selected_points)
        _write_session_row!(io, written, row, T, xi, p_num, t_num, thermo_quadrature_kwargs)
    end
    return _production_session_curve(session, T, xi)
end
