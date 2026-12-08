using Test
using JSON3

const PROJECT_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const CLI_SCRIPT = joinpath(PROJECT_ROOT, "scripts", "models", "run_unified_scan.jl")

@testset "Wave-E unified scan CLI smoke" begin
    @test isfile(CLI_SCRIPT)

    tmpdir = mktempdir()

    working = joinpath(tmpdir, "working")
    tmu_cmd = `$(Base.julia_cmd()) --project=$(PROJECT_ROOT) $(CLI_SCRIPT) scan tmu --model_kind=PNJL --T_values=150 --mu_values=0 --xi_values=0 --use_phase_aware=false --solver_backend=models --p_num=12 --t_num=4 --iterations=40`
    run(addenv(tmu_cmd, "JRT_WORKING_ROOT" => working))
    case_dir = only(readdir(joinpath(working, "scans", "tmu"); join=true))
    tmu_output = joinpath(case_dir, "scan.csv")
    @test isfile(tmu_output)
    @test length(readlines(tmu_output)) >= 2
    meta = JSON3.read(read(joinpath(case_dir, "run_meta.json"), String))
    @test meta.prescription_id == "PNJL/tmu/fixed_mu"
    @test meta.effective_config.solver_backend == "models"
    @test meta.effective_config.solver_options.iterations == 40
    @test meta.failed_points_count == 0 && normpath(meta.failed_points_source) == tmu_output

    trho_output = joinpath(tmpdir, "wavee_trho.csv")
    trho_cmd = `$(Base.julia_cmd()) --project=$(PROJECT_ROOT) $(CLI_SCRIPT) scan trho --model_kind=PNJL --T_values=150 --rho_values=0.2 --xi_values=0 --output_path=$(trho_output) --overwrite=true --resume=false --reverse_rho=false --seed_policy=hybrid_continuity --constraint_mode=fixed_rho --solver_backend=models --p_num=12 --t_num=4 --iterations=40`
    run(trho_cmd)
    @test isfile(trho_output)
    @test length(readlines(trho_output)) >= 2

    phase_output_dir = joinpath(tmpdir, "wavee_phase")
    phase_cmd = `$(Base.julia_cmd()) --project=$(PROJECT_ROOT) $(CLI_SCRIPT) workflow phase --model_kind=PNJL --mode=research --T_min=150 --T_max=150 --T_step=10 --rho_min=0.1 --rho_max=0.3 --rho_step=0.1 --profile=smoke --solver_backend=models --iterations=10 --output_dir=$(phase_output_dir)`
    run(phase_cmd)

    @test isfile(joinpath(phase_output_dir, "phase_summary.json"))
    @test isfile(joinpath(phase_output_dir, "run_manifest.json"))

    bad_tmu_cmd = `$(Base.julia_cmd()) --project=$(PROJECT_ROOT) $(CLI_SCRIPT) scan tmu --model_kind=pnjl_aniso --T_values=150 --mu_values=0 --xi_values=0.1 --output_path=$(joinpath(tmpdir, "bad_aniso.csv")) --overwrite=true --resume=false --use_phase_aware=false --solver_backend=models --p_num=8 --t_num=4 --iterations=20`
    output_tmu = IOBuffer()
    proc_tmu = run(pipeline(ignorestatus(bad_tmu_cmd), stderr=output_tmu, stdout=output_tmu))
    @test !success(proc_tmu)
    msg = lowercase(String(take!(output_tmu)))
    @test occursin("pnjl_aniso", msg)

    bad_trho_cmd = `$(Base.julia_cmd()) --project=$(PROJECT_ROOT) $(CLI_SCRIPT) scan trho --model_kind=pnjl_aniso --T_values=150 --rho_values=0.2 --xi_values=0.1 --output_path=$(joinpath(tmpdir, "bad_aniso_trho.csv")) --overwrite=true --resume=false --reverse_rho=false --seed_policy=hybrid_continuity --constraint_mode=fixed_rho --solver_backend=models --p_num=8 --t_num=4 --iterations=20`
    output_trho = IOBuffer()
    proc_trho = run(pipeline(ignorestatus(bad_trho_cmd), stderr=output_trho, stdout=output_trho))
    @test !success(proc_trho)
    msg_trho = lowercase(String(take!(output_trho)))
    @test occursin("pnjl_aniso", msg_trho)
end
