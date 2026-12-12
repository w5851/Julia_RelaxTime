#!/usr/bin/env julia

const PROJECT_ROOT = normpath(joinpath(@__DIR__, "..", ".."))

if !isdefined(Main, :ScanOptions)
    include(joinpath(PROJECT_ROOT, "scripts", "relaxtime", "run_gap_transport_scan.jl"))
end

include(joinpath(PROJECT_ROOT, "scripts", "relaxtime", "phase_guided_transport_scan_cli.jl"))
include(joinpath(PROJECT_ROOT, "scripts", "relaxtime", "phase_guided_transport_scan_plan.jl"))
include(joinpath(PROJECT_ROOT, "scripts", "relaxtime", "phase_guided_transport_scan_assets.jl"))

using JSON3

const PhaseGuidedCLI = PhaseGuidedTransportScanCLI
const PhaseGuidedPlan = PhaseGuidedTransportScanPlan
const PhaseGuidedAssets = PhaseGuidedTransportScanAssets

function _default_output_paths(opts::PhaseGuidedCLI.PhaseGuidedScanOptions)
    result_csv = joinpath(opts.outdir, "phase_guided_transport_scan.csv")
    plan_csv = joinpath(opts.outdir, "sampling_plan.csv")
    readme = joinpath(opts.outdir, "README.md")
    effective_config = joinpath(opts.outdir, "effective_config.json")
    failed_points = joinpath(opts.outdir, "failed_points.csv")
    channel_diagnostics = joinpath(opts.outdir, "channel_diagnostics.csv")
    return (; result_csv, plan_csv, readme, effective_config, failed_points, channel_diagnostics)
end

function _default_figure_dir(opts::PhaseGuidedCLI.PhaseGuidedScanOptions)
    mode_dir = opts.mode == :mode_a_fixed_muB_phase_scaled ? "mode_a_fixed_muB_phase_scaled" : "mode_b_fixed_T_sparse_muB"
    return joinpath(PROJECT_ROOT, "data", "outputs", "figures", "relaxtime", "transport", "phase_guided", mode_dir, opts.case_name)
end

function _build_runtime_scan_opts(result_csv::String, opts::PhaseGuidedCLI.PhaseGuidedScanOptions)
    base_args = String[
        "--output", result_csv,
        "--provenance-dir", opts.outdir,
        "--failed-points-output", joinpath(opts.outdir, "failed_points.csv"),
        "--propagator-xi-policy", String(opts.propagator_xi_policy),
        "--sigma-cache-policy", String(opts.sigma_cache_policy),
        "--p-num", string(opts.p_num),
        "--t-num", string(opts.t_num),
    ]
    opts.sampling_profile !== nothing && append!(base_args,["--sampling-profile",opts.sampling_profile])
    append!(base_args,["--channel-workers",string(opts.channel_workers)])
    opts.tau_p_nodes !== nothing && append!(base_args, ["--tau-p-nodes", string(opts.tau_p_nodes)])
    opts.tau_angle_nodes !== nothing && append!(base_args, ["--tau-angle-nodes", string(opts.tau_angle_nodes)])
    opts.tau_phi_nodes !== nothing && append!(base_args, ["--tau-phi-nodes", string(opts.tau_phi_nodes)])
    opts.tau_n_sigma_points !== nothing && append!(base_args, ["--tau-n-sigma", string(opts.tau_n_sigma_points)])
    opts.channel_diagnostics && append!(base_args, ["--channel-diagnostics-output", joinpath(opts.outdir, "channel_diagnostics.csv")])
    !opts.compute_bulk && push!(base_args, "--no-compute-bulk")
    opts.overwrite && push!(base_args, "--overwrite")
    opts.resume || push!(base_args, "--no-resume")
    return Main.parse_args(base_args)
end

function _point_meta(point)
    return (
        mode=point.mode,
        phase_reference_kind=point.phase_reference_kind,
        scan_group=point.scan_group,
        group_label=point.group_label,
        plot_panel=point.plot_panel,
        plot_panel_label=point.plot_panel_label,
        plot_series=point.plot_series,
        plot_series_label=point.plot_series_label,
        T_phase_base_MeV=point.T_phase_base_MeV,
        alpha_T=point.alpha_T,
        phase_anchor_method=point.phase_anchor_method,
        coexistence_side=point.coexistence_side,
        coexistence_certified=point.coexistence_certified,
        coexistence_delta_xi=point.coexistence_delta_xi,
    )
end

function run_phase_guided_scan(opts::PhaseGuidedCLI.PhaseGuidedScanOptions, ctx;
    phase_reference=nothing,
    phase_reference_mode::Symbol=:runtime,
    figure_dir::AbstractString=_default_figure_dir(opts),
)
    paths = _default_output_paths(opts)
    mkpath(opts.outdir)

    scan_opts = _build_runtime_scan_opts(paths.result_csv, opts)
    Main.TransportSamplingScanConfig.prepare_sampling_output!(scan_opts)

    if opts.overwrite
        for path in (paths.result_csv, paths.plan_csv, paths.readme, paths.effective_config, paths.failed_points, paths.channel_diagnostics)
            isfile(path) && rm(path)
        end
    end

    plan = PhaseGuidedPlan.build_plan(
        opts;
        phase_reference=phase_reference,
        phase_reference_mode=phase_reference_mode,
    )
    PhaseGuidedAssets.write_plan_csv(paths.plan_csv, plan)
    PhaseGuidedAssets.write_readme(paths.readme, opts, plan; result_csv_name=basename(paths.result_csv), figure_dir=replace(figure_dir, '\\' => '/'), phase_reference=phase_reference)
    PhaseGuidedAssets.write_effective_config(paths.effective_config, PhaseGuidedAssets.build_effective_config(opts, paths.result_csv, paths.plan_csv; figure_dir=replace(figure_dir, '\\' => '/'), phase_reference=phase_reference))

    if opts.dry_run
        Main.ProvenanceMetadata.write_run_sidecars(
            opts.outdir;
            ctx=ctx,
            effective_config=PhaseGuidedAssets.build_effective_config(opts, paths.result_csv, paths.plan_csv; figure_dir=replace(figure_dir, '\\' => '/'), phase_reference=phase_reference),
            artifacts=[paths.plan_csv, paths.readme, paths.effective_config],
            summary=Dict{String,Any}("points_total" => plan.total, "dry_run" => true),
        )
        println("Phase-guided transport plan prepared (dry-run). Output: $(opts.outdir)")
        return plan
    end

    runtime = Main.build_scan_runtime(scan_opts)
    existing = scan_opts.resume && isfile(paths.result_csv) && !scan_opts.overwrite ?
        Main.read_existing_keys(paths.result_csv) :
        Set{Tuple{Float64,Float64,Float64}}()

    if scan_opts.overwrite && isfile(paths.result_csv)
        rm(paths.result_csv)
    end

    io = open(paths.result_csv, "a")
    failed_io = open(paths.failed_points, "a")
    channel_io = opts.channel_diagnostics ? open(paths.channel_diagnostics, "a") : nothing
    # Bind the result before the try/finally block; the provenance summary is
    # written after streams are closed and must remain a function-local value.
    stats = nothing
    try
        if filesize(paths.result_csv) == 0
            Main.ScanCSV.write_metadata(io, Dict(
                "schema" => "scan_csv_v1",
                "title" => "phase_guided_transport_scan",
                "script" => "scripts/relaxtime/run_phase_guided_transport_scan.jl",
                "git_commit" => Main.current_git_commit(),
            ))
            Main.write_header_if_needed(io)
        end
        if filesize(paths.failed_points) == 0
            Main.write_failed_points_header_if_needed(failed_io)
        end
        if channel_io !== nothing && filesize(paths.channel_diagnostics) == 0
            Main.ScanCSV.write_metadata(channel_io, Dict(
                "schema" => "scan_csv_v1",
                "title" => "phase_guided_transport_scan_channel_diagnostics",
                "script" => "scripts/relaxtime/run_phase_guided_transport_scan.jl",
                "git_commit" => Main.current_git_commit(),
                "source_csv" => paths.result_csv,
                "propagator_xi_policy" => string(opts.propagator_xi_policy),
                "sigma_cache_policy" => string(opts.sigma_cache_policy),
            ))
            Main.write_channel_diagnostics_header_if_needed(channel_io)
        end

        stats = PhaseGuidedPlan.execute_plan!(
            (point, previous_solution, previous_phase) ->
                Main.execute_gap_transport_scan_point!(
                    io,
                    channel_io,
                    failed_io,
                    point.T_MeV,
                    point.muB_MeV,
                    point.xi,
                    scan_opts,
                    ctx,
                    runtime;
                    previous_solution=previous_solution,
                    previous_phase=previous_phase,
                    phase_reference=phase_reference,
                    phase_reference_mode=phase_reference_mode,
                    point_meta=_point_meta(point),
                ),
            opts,
            plan,
            existing,
        )

    finally
        close(io)
        close(failed_io)
        channel_io !== nothing && close(channel_io)
    end

    # Hashes must be taken only after all producer streams have been flushed and
    # closed.  In particular, a header-only failed_points.csv is a valid zero-row
    # artifact and must not be hashed as an empty file.
    artifacts = [paths.result_csv, paths.plan_csv, paths.readme, paths.effective_config, paths.failed_points]
    opts.channel_diagnostics && push!(artifacts,paths.channel_diagnostics)
    for path in (Main.TransportSamplingScanConfig.sampling_diagnostics_path(scan_opts),
        Main.TransportSamplingScanConfig.sampling_contract_path(scan_opts))
        isfile(path) && push!(artifacts,path)
    end
    Main.ProvenanceMetadata.write_run_sidecars(
        opts.outdir;
        ctx=ctx,
        effective_config=PhaseGuidedAssets.build_effective_config(opts, paths.result_csv, paths.plan_csv; figure_dir=replace(figure_dir, '\\' => '/'), phase_reference=phase_reference),
        artifacts=artifacts,
        summary=Dict{String,Any}(
            "points_total" => stats.total,
            "success_count" => stats.success,
            "error_count" => stats.error,
            "skipped_count" => stats.skipped,
        ),
    )

    println("Phase-guided transport scan finished. Output: $(paths.result_csv)")
    return plan
end

function main(argv=copy(ARGS))
    opts, working = PhaseGuidedCLI.parse_args(argv; report_working=true)
    identity = working ? PhaseGuidedCLI.WorkingRuns.git_identity(PROJECT_ROOT) : nothing
    ctx = Main.ProvenanceMetadata.new_run_context("scripts/relaxtime/run_phase_guided_transport_scan.jl", argv)
    phase_reference = Main._load_runtime_phase_reference(opts)
    plan = run_phase_guided_scan(opts, ctx;
        phase_reference=phase_reference,
        phase_reference_mode=opts.phase_reference_mode,
        figure_dir=working ? joinpath(opts.outdir, "figures") : _default_figure_dir(opts),
    )
    if working
        paths = _default_output_paths(opts)
        cfg = JSON3.read(read(paths.effective_config, String))["options"]
        summary = JSON3.read(read(joinpath(opts.outdir, "run_manifest.json"), String))["summary"]
        PhaseGuidedCLI.WorkingRuns.write_run_meta(joinpath(opts.outdir, "run_meta.json"); identity, argv,
            prescription_id="PNJL/$(opts.mode)/$(cfg.sampling_profile.id)/$(opts.propagator_xi_policy)",
            effective_config=cfg, failed_points_count=get(summary, :error_count, nothing),
            failed_points_source=opts.dry_run ? nothing : paths.failed_points,
            failure_scope=opts.dry_run ? "not_evaluated" : "current_scan")
    end
    return plan
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
