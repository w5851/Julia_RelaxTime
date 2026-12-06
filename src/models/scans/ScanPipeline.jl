"""Run a built-in scan and record its inputs and output files."""
function run_scan_pipeline(kind::Symbol; kwargs...)
    scan = if kind === :tmu
        TmuScan.run_tmu_scan
    elseif kind === :trho
        TrhoScan.run_trho_scan
    elseif kind === :magnetic
        MagneticScan.run_magnetic_scan
    else
        throw(ArgumentError("unsupported scan kind: $(kind)"))
    end
    stats = scan(; kwargs...)
    output_dir = dirname(stats.output)
    artifacts = Dict("scan_output" => stats.output)
    hasproperty(stats, :selected_output) && (artifacts["scan_selected_output"] = stats.selected_output)
    hasproperty(stats, :candidates_output) && (artifacts["scan_candidates_output"] = stats.candidates_output)

    model_kind = Symbol(get(kwargs, :model_kind, kind === :magnetic ? :PNJLMagnetic : :PNJL))
    manifest_path = RunManifest.write_run_manifest(joinpath(output_dir, "run_manifest.json");
        family="scan", name="scan_pipeline", schema="scan_manifest_v1",
        model_kind, run_id=basename(normpath(output_dir)), config_hash=RunManifest.config_hash(kind, kwargs),
        artifacts, metadata=(;
            physics_profile=get(ENV, "PHYSICS_PARAM_PROFILE", "default"),
            diagnostics_mode="builtin", diagnostics_status="success",
            scan_output_path=replace(get(artifacts, "scan_selected_output", stats.output), '\\' => '/'),
            scan_candidates_output_path=replace(get(artifacts, "scan_candidates_output", ""), '\\' => '/'),
        ))
    diagnostics = (; status=:success, mode=:builtin, kind, stats.total, stats.success, stats.failure, stats.skipped)
    return (; stats..., manifest_path, diagnostics)
end