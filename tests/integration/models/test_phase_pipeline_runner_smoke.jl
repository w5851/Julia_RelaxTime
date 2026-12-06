using Test
using JSON3
using SHA: sha256

_models_entry = joinpath(@__DIR__, "..", "..", "..", "src", "models", "Models.jl")
if !isdefined(Main, :Models)
    include(_models_entry)
end
using .Models

@testset "Phase pipeline artifacts and manifest" begin
    tmp = mktempdir()

    result = Models.run_phase_pipeline(
        :PNJL;
        mode=:research,
        T_grid=[150.0],
        rho_grid=[0.1, 0.2, 0.3],
        xi=0.0,
        output_dir=tmp,
        profile=:smoke,
        solver_backend=:models,
        p_num=12,
        t_num=4,
        iterations=80,
        promote_reference=false,
    )

    @test haskey(result.artifact_paths, "phase_summary")
    @test haskey(result.artifact_paths, "phase_report")
    @test haskey(result.diagnostics, "scan_total")

    manifest_path = joinpath(tmp, "run_manifest.json")
    @test isfile(manifest_path)

    manifest = JSON3.read(read(manifest_path, String))
    @test manifest.pipeline.manifest_schema_version == "phase_manifest_v1"
    @test manifest.pipeline.run_id == result.run_id
    @test manifest.pipeline.config_hash == result.config_snapshot["config_hash"]
    @test normpath(String(manifest.artifact_paths.phase_summary)) == normpath(result.artifact_paths["phase_summary"])
    checksums = sort!([String(key) * "=" * open(io -> bytes2hex(sha256(io)), path) for (key, path) in result.artifact_paths])
    @test manifest.pipeline.artifact_hash == bytes2hex(sha256(join(checksums, "|")))
    @test haskey(manifest, :pipeline)
    @test String(manifest.pipeline.run_id) == basename(normpath(tmp))
    @test !isempty(String(manifest.pipeline.git_commit))
    @test !isempty(String(manifest.pipeline.config_hash))
    @test haskey(manifest.pipeline, :artifact_hash)
    @test !isempty(String(manifest.pipeline.artifact_hash))
end
