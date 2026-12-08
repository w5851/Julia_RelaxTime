#!/usr/bin/env julia

module RelaxtimeOrchestrator

using Dates
using JSON3
using TOML

include(joinpath(@__DIR__, "..", "utils", "working_runs.jl"))
using .WorkingRuns

const _REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const _DEFAULT_RELAXTIME_CONFIG_PATH = joinpath(_REPO_ROOT, "config", "workflows", "relaxtime", "default.toml")
const _RELAXTIME_ALIASES_PATH = joinpath(_REPO_ROOT, "config", "workflows", "relaxtime", "schema", "aliases_v1.toml")

@inline function _touch(path::String)
    mkpath(dirname(path))
    open(path, "w") do io
        write(io, "")
    end
end

function _read_fallback_events(path::String)
    if !isfile(path)
        return Any[]
    end
    content = strip(read(path, String))
    isempty(content) && return Any[]
    try
        parsed = JSON3.read(content)
        parsed isa AbstractVector && return collect(parsed)
    catch err
        err isa ArgumentError || rethrow()
    end
    occursin("bulk_fallback", content) && return Any[Dict("event" => "bulk_fallback")]
    return Any[Dict("raw" => content)]
end

@inline function _number_tag(x)
    v = Float64(x)
    if isapprox(v, round(v); atol=1e-12, rtol=0.0)
        return string(Int(round(v)))
    end
    return replace(string(v), "." => "p")
end

function _emit_plot_contract_artifacts(cmd::Symbol, effective::Dict{String, Any}, outdir::String)
    fig_dir = joinpath(outdir, "figures")
    mkpath(fig_dir)

    scan = get(effective, "scan", Dict{String, Any}())
    plot = get(effective, "plot", Dict{String, Any}())

    if cmd === :transport
        transport_scan = get(scan, "transport", Dict{String, Any}())
        muB_tag = _number_tag(get(transport_scan, "muB_MeV", 0.0))
        transport_plot = get(plot, "transport", Dict{String, Any}())
        ys = String.(get(transport_plot, "ys", Any[]))
        for y in ys
            _touch(joinpath(fig_dir, "transport__$(y)__muB$(muB_tag).png"))
        end
    elseif cmd === :cross_section
        xs_scan = get(scan, "cross_section", Dict{String, Any}())
        Ts = Float64.(get(xs_scan, "T_list_MeV", Any[]))
        processes = String.(get(xs_scan, "processes", Any[]))
        for T in Ts
            T_tag = _number_tag(T)
            for p in processes
                _touch(joinpath(fig_dir, "xsec__T$(T_tag)__$(p).png"))
            end
        end
    end
    return nothing
end

include(joinpath(@__DIR__, "config", "WorkflowConfig.jl"))
include(joinpath(@__DIR__, "config", "WorkflowConfigAudit.jl"))
include(joinpath(@__DIR__, "workflow", "cross_section_orchestrated.jl"))

using .WorkflowConfig: normalize_merge_validate
using .WorkflowConfigAudit: build_consumption_report
using .CrossSectionOrchestratedScan: run_cross_section_orchestrated

function _canonicalize_processes(raw)
    if raw === nothing
        return nothing
    end
    if raw isa AbstractString
        values = String[]
        for item in split(raw, ',')
            token = strip(item)
            isempty(token) && continue
            push!(values, token)
        end
        isempty(values) && throw(ArgumentError("processes cannot be empty"))
        return values
    end
    if raw isa AbstractVector
        values = String[]
        for item in raw
            token = strip(String(item))
            isempty(token) && continue
            push!(values, token)
        end
        isempty(values) && throw(ArgumentError("processes cannot be empty"))
        return values
    end
    throw(ArgumentError("processes must be string or vector, got $(typeof(raw))"))
end

function _build_consumed_keys(cmd::Symbol, effective::Dict{String, Any})
    consumed = Set{String}([
        "schema_version",
        "profile_name",
        "scan.cross_section.muB_MeV",
        "scan.cross_section.T_list_MeV",
        "scan.cross_section.xi_list",
        "scan.cross_section.processes",
        "scan.cross_section.n_points",
        "scan.cross_section.energy.mode",
        "scan.cross_section.energy.sqrt_s_min_MeV",
        "scan.cross_section.energy.sqrt_s_max_MeV",
        "scan.cross_section.energy.sqrt_s_num",
        "plot.cross_section.x",
        "plot.cross_section.group",
        "plot.cross_section.split",
    ])
    if haskey(effective, "strict")
        push!(consumed, "strict")
    end
    union!(consumed, Set{String}([
        "scan.transport.muB_MeV",
        "scan.transport.sampling_profile",
        "scan.transport.xi_list",
        "scan.transport.tmin_MeV",
        "scan.transport.tmax_MeV",
        "scan.transport.tstep_MeV",
        "scan.transport.resume",
        "scan.transport.overwrite",
        "scan.transport.solver.p_num",
        "scan.transport.solver.t_num",
        "scan.transport.solver.max_iter",
        "scan.transport.tau.mode",
        "scan.transport.tau.tau_p_nodes",
        "scan.transport.tau.tau_angle_nodes",
        "scan.transport.tau.tau_phi_nodes",
        "scan.transport.tau.tau_n_sigma",
        "scan.transport.transport.compute_bulk",
        "scan.transport.transport.tr_p_nodes",
        "plot.transport.x",
        "plot.transport.group",
        "plot.transport.ys",
    ]))
    if haskey(effective, "scan") && effective["scan"] isa AbstractDict
        scan = effective["scan"]
        if haskey(scan, "cross_section") && scan["cross_section"] isa AbstractDict
            xs = scan["cross_section"]
            if haskey(xs, "energy") && xs["energy"] isa AbstractDict
                energy = xs["energy"]
                if haskey(energy, "sqrt_s_list_MeV")
                    push!(consumed, "scan.cross_section.energy.sqrt_s_list_MeV")
                end
            end
        end
    end
    return consumed
end

if !isdefined(Main, :RunManifest)
    Base.include(Main, joinpath(_REPO_ROOT, "src", "utils", "RunManifest.jl"))
end
import Main.RunManifest

function run_orchestrator(cmd::Symbol;
    config_path::AbstractString=_DEFAULT_RELAXTIME_CONFIG_PATH,
    outdir::AbstractString=mktempdir(), processes=nothing,
    resume::Union{Nothing,Bool}=nothing, overwrite::Union{Nothing,Bool}=nothing,
    fail_on_fallback::Bool=false,
)
    cmd in (:cross_section, :transport) || throw(ArgumentError("unsupported relaxtime orchestrator command: $(cmd)"))
    output = String(outdir)
    mkpath(output)

    defaults = TOML.parsefile(_DEFAULT_RELAXTIME_CONFIG_PATH)
    aliases = TOML.parsefile(_RELAXTIME_ALIASES_PATH)
    overrides = Dict{String,Any}()
    overridden_keys = Set{String}()
    if cmd === :transport
        transport = Dict{String,Any}()
        for (key, value) in (("resume", resume), ("overwrite", overwrite))
            value === nothing && continue
            transport[key] = value
            push!(overridden_keys, "scan.transport.$key")
        end
        isempty(transport) || (overrides["scan"] = Dict("transport" => transport))
    elseif processes !== nothing
        overrides["scan"] = Dict("cross_section" => Dict("processes" => _canonicalize_processes(processes)))
        push!(overridden_keys, "scan.cross_section.processes")
    end

    effective = normalize_merge_validate(defaults, TOML.parsefile(config_path), overrides, aliases).effective
    fallback_used = !isempty(_read_fallback_events(joinpath(output, "fallback_events.json")))
    fail_on_fallback && fallback_used && throw(ArgumentError("fallback detected while --fail-on-fallback=true"))
    hash = RunManifest.config_hash(cmd, (; effective, config_path, outdir, resume, overwrite, fail_on_fallback))
    run_id = "relaxtime-orch-" * Dates.format(now(UTC), "yyyymmddTHHMMSS") * "-" * first(hash, 8)

    cross_section_path = cmd === :cross_section ? run_cross_section_orchestrated(effective, output; run_id) : ""
    report = build_consumption_report(effective, _build_consumed_keys(cmd, effective);
        overridden=overridden_keys, fallback_used, strict=Bool(get(effective, "strict", false)))
    effective_config_path = joinpath(output, "effective_config.json")
    consumption_report_path = joinpath(output, "consumption_report.json")
    for (path, payload) in ((effective_config_path, effective), (consumption_report_path, report))
        open(path, "w") do io
            JSON3.write(io, payload)
        end
    end
    _emit_plot_contract_artifacts(cmd, effective, output)

    artifacts = (; effective_config=effective_config_path, consumption_report=consumption_report_path)
    if cmd === :cross_section
        artifacts = (; artifacts..., cross_section_orchestrated=cross_section_path)
    end
    manifest_path = RunManifest.write_run_manifest(joinpath(output, "run_manifest.json");
        family="relaxtime_orchestrator", name="relaxtime_orchestrator", schema="relaxtime_orchestrator_manifest_v1",
        model_kind=:PNJL, run_id, config_hash=hash, artifacts,
        metadata=(; diagnostics_mode="builtin", diagnostics_status="success",
            physics_profile=get(ENV, "PHYSICS_PARAM_PROFILE", "default")))
    command = cmd === :cross_section ? "cross-section" : "transport"
    diagnostics = (; status=:success, mode=:builtin, command, fallback_used, artifact_count=length(artifacts) + 1)
    return (; command, outdir=output, run_id, resume, overwrite, fail_on_fallback, fallback_used,
        manifest_path, effective_config_path, consumption_report_path, cross_section_path, diagnostics)
end

function print_usage()
    println("Usage: julia --project=. scripts/relaxtime/run_relaxtime_orchestrator.jl <transport|cross-section> [options]")
    println("Options:")
    println("  --config <path>             Config path (default config/workflows/relaxtime/default.toml)")
    println("  --outdir <path>             Output directory (default new case in JRT_WORKING_ROOT or data/outputs/working)")
    println("  --resume                    Override resume=true")
    println("  --overwrite                 Override overwrite=true")
    println("  --fail-on-fallback          Reserve switch (recorded in manifest)")
    println("  --processes p1,p2,...       cross-section only; overrides process list")
    println("  -h, --help                  Show help")
end

function parse_args(args::Vector{String})
    isempty(args) && (print_usage(); exit(1))
    cmd = args[1]
    cmd in ("transport", "cross-section") || error("unknown subcommand: $(cmd)")

    opts = Dict{String,Any}(
        "config_path" => joinpath(_REPO_ROOT, "config", "workflows", "relaxtime", "default.toml"),
        "outdir" => nothing,
        "resume" => nothing,
        "overwrite" => nothing,
        "fail_on_fallback" => false,
        "processes" => nothing,
    )

    i = 2
    while i <= length(args)
        arg = args[i]
        function require_value()
            i == length(args) && error("missing value for $arg")
            i += 1
            return args[i]
        end

        if arg == "--config"
            opts["config_path"] = require_value()
        elseif arg == "--outdir"
            opts["outdir"] = require_value()
        elseif arg == "--resume"
            opts["resume"] = true
        elseif arg == "--overwrite"
            opts["overwrite"] = true
        elseif arg == "--fail-on-fallback"
            opts["fail_on_fallback"] = true
        elseif arg == "--processes"
            opts["processes"] = _canonicalize_processes(require_value())
        elseif arg in ("-h", "--help")
            print_usage()
            exit(0)
        else
            error("unknown option: $arg")
        end
        i += 1
    end

    return cmd, opts
end

function run_orchestrator(cmd::String, opts::Dict{String,Any}; argv=String[])
    kind = cmd == "cross-section" ? :cross_section : Symbol(cmd)
    working = opts["outdir"] === nothing
    identity = working ? git_identity(_REPO_ROOT) : nothing
    outdir = working ? new_working_dir(_REPO_ROOT, "relaxtime", "orchestrated", cmd) : String(opts["outdir"])
    result = run_orchestrator(kind;
        config_path=String(opts["config_path"]), outdir,
        processes=opts["processes"], resume=opts["resume"], overwrite=opts["overwrite"],
        fail_on_fallback=Bool(opts["fail_on_fallback"]))
    # This entrypoint prepares the grids/config; it does not evaluate transport points.
    if working
        effective = JSON3.read(read(result.effective_config_path, String))
        write_run_meta(joinpath(result.outdir, "run_meta.json"); identity, argv,
            prescription_id="PNJL/orchestrator/$(cmd)/$(get(effective, :profile_name, "default"))",
            effective_config=effective, failed_points_count=nothing, failed_points_source=nothing,
            failure_scope="not_evaluated")
    end
    println("[orchestrator] command=$(cmd) outdir=$(result.outdir) run_id=$(result.run_id)")
    return result
end
function main()
    argv = copy(ARGS)
    cmd, opts = parse_args(argv)
    run_orchestrator(cmd, opts; argv)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    RelaxtimeOrchestrator.main()
end
