# Unit test entrypoint
#
# Design goals:
# - Default: fast, deterministic, CI-friendly ("smoke" profile).
# - Tests protect behavior; source files do not require a 1:1 test mirror.
# - Integration/smoke/workflow tests live under tests/integration/.
# - Internal baselines live under tests/regression/; external references under tests/validation/.
#
# Run:
#   julia --project=. --eval 'include("tests/unit/runtests.jl")'
#
# Optional ENV knobs:
#   UNIT_INCLUDE_PERF=1   # also include files whose name contains "performance"
#   UNIT_INCLUDE_WIP=1    # include entries in DEFAULT_SKIP (for migration/debug only)
#   UNIT_PROFILE=smoke|core|full
#     - smoke (default): ultra-fast core subset for edit-run loop
#     - core: previous broader smoke gate used by CI / pre-merge
#     - full: all test_*.jl across all unit subdirectories

using Test

const UNIT_DIR = @__DIR__
const PROJECT_ROOT = normpath(joinpath(UNIT_DIR, "..", ".."))
include(joinpath(PROJECT_ROOT, "scripts", "dev", "optional_environment_paths.jl"))
stack_tool_environment!("test")

function _maybe_precompile_warmup()
    enabled = get(ENV, "TEST_PRECOMPILE_WARMUP", "0") in ("1", "true", "TRUE", "yes", "YES")
    enabled || return
    try
        if !isdefined(Main, :Models)
            Base.include(Main, joinpath(PROJECT_ROOT, "src", "models", "Models.jl"))
        end
        profile = Symbol(lowercase(get(ENV, "TEST_PRECOMPILE_PROFILE", "test")))
        Models.run_precompile_profile(profile)
    catch err
        @warn "Unit precompile warmup failed; continuing without warmup" exception=(err, catch_backtrace())
    end
end

function _warn_local_non_smoke(profile::String)
    is_ci = get(ENV, "CI", "") in ("1", "true", "TRUE", "yes", "YES")
    is_ci && return
    profile == "smoke" && return
    @warn "Local unit test run uses non-smoke profile; prefer smoke for edit-run loop" profile=profile recommended="UNIT_PROFILE=smoke"
end

# Blacklist for tests temporarily excluded.
const DEFAULT_SKIP = Set([])

# Ultra-fast subset for local edit-run loop (<~1 min target on warm cache).
const SMOKE_FILES = [
    joinpath(UNIT_DIR, "numerics", "test_gausslegendre.jl"),
    joinpath(UNIT_DIR, "types", "test_parameter_types.jl"),
    joinpath(UNIT_DIR, "config", "test_config_loader.jl"),
    joinpath(UNIT_DIR, "models", "test_scan_config.jl"),
    joinpath(UNIT_DIR, "models", "test_magnetic_scan.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_particle_symbols.jl"),
]

# Broader gate retained for CI / pre-merge confidence.
# Only references files that exist under tests/unit/.
const CORE_SMOKE_FILES = [
    # [Core Numerics] 基础数值模块
    joinpath(UNIT_DIR, "numerics", "test_gausslegendre.jl"),
    joinpath(UNIT_DIR, "numerics", "test_cauchypv.jl"),
    joinpath(UNIT_DIR, "numerics", "test_phase_space_sampling.jl"),

    # [Types & Config] 基础类型与配置
    joinpath(UNIT_DIR, "types", "test_parameter_types.jl"),
    joinpath(UNIT_DIR, "types", "test_parameter_adapters.jl"),
    joinpath(UNIT_DIR, "config", "test_config_loader.jl"),
    joinpath(UNIT_DIR, "config", "test_config_inheritance.jl"),
    joinpath(UNIT_DIR, "config", "test_formula_route_closure.jl"),
    # Documentation/task policy fixtures run in their dedicated CI workflows.

    # [NJL Core] NJL 模型核心
    joinpath(UNIT_DIR, "njl", "test_njl_core.jl"),
    joinpath(UNIT_DIR, "njl", "test_njl2_core.jl"),

    # [Models] 模型子系统（工厂/配置/工具）
    joinpath(UNIT_DIR, "models", "test_njl_model_factory.jl"),
    joinpath(UNIT_DIR, "models", "test_gas_liquid_rmf_core.jl"),
    joinpath(UNIT_DIR, "models", "test_scan_config.jl"),
    joinpath(UNIT_DIR, "models", "test_adaptive_rho_refinement.jl"),
    joinpath(UNIT_DIR, "models", "test_scan_result_finalize.jl"),
    joinpath(UNIT_DIR, "models", "test_solver_diagnostic_contract.jl"),
    joinpath(UNIT_DIR, "models", "test_rho_support_refinement.jl"),
    joinpath(UNIT_DIR, "models", "test_phase_grid_convergence.jl"),
    joinpath(UNIT_DIR, "models", "test_workflow_param_adapters.jl"),
    joinpath(UNIT_DIR, "models", "test_fixedmu_explicit_seed_pool.jl"),
    joinpath(UNIT_DIR, "models", "test_transport_sampling_profiles.jl"),
    joinpath(UNIT_DIR, "models", "test_model_api_homomorphism.jl"),
    joinpath(UNIT_DIR, "models", "test_meson_density_workflow.jl"),
    joinpath(UNIT_DIR, "models", "test_solver_work_telemetry.jl"),
    joinpath(UNIT_DIR, "models", "test_fixedasymrho_candidate_search.jl"),
    joinpath(UNIT_DIR, "models", "test_path_continuation.jl"),
    joinpath(UNIT_DIR, "models", "test_palc_production_contract.jl"),
    joinpath(UNIT_DIR, "models", "test_cep_narrow_pilot_contract.jl"),
    joinpath(UNIT_DIR, "models", "test_cep_narrow_pilot_v2_contract.jl"),
    joinpath(UNIT_DIR, "models", "test_pnjl_cep_hybrid_extrema_guard_feasibility.jl"),
    joinpath(UNIT_DIR, "models", "test_pnjl_c2_cep_limited_feasibility.jl"),

    # [PNJL Solver] 求解器核心
    joinpath(UNIT_DIR, "pnjl", "test_solver_conditions.jl"),
    joinpath(UNIT_DIR, "pnjl", "test_solver_seed_strategies.jl"),
    joinpath(UNIT_DIR, "pnjl", "test_solver_constraint_modes.jl"),
    joinpath(UNIT_DIR, "pnjl", "test_pnjl_core.jl"),
    joinpath(UNIT_DIR, "pnjl", "test_pnjl_model.jl"),
    joinpath(UNIT_DIR, "pnjl", "test_core_integrals.jl"),
    joinpath(UNIT_DIR, "pnjl", "test_magnetic_integrals.jl"),
    joinpath(UNIT_DIR, "pnjl", "test_low_temperature_responses.jl"),
    joinpath(UNIT_DIR, "pnjl", "test_zero_temperature_gap.jl"),
    joinpath(UNIT_DIR, "pnjl", "test_build_dense_phase_reference.jl"),
    joinpath(UNIT_DIR, "pnjl", "test_dense_reference_xi_refinement_plan.jl"),

    # [RelaxTime Core] 输运核心模块
    joinpath(UNIT_DIR, "relaxtime", "test_oneloopintegrals.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_polarization_cache.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_transport_replay_identity.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_transport_validation_selection.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_transport_runner_timing.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_spectral_bubble.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_pereira_reference.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_pnjl_stability.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_thermal_admissibility.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_direction_b.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_source_functional.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_charged_gbu_q0_endpoint_audit.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_observable_closure.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_endpoint_closure.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_continuation_gate.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_source_continuation.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_infinite_thermal.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_infinite_profile.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_infinite_yield.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_infinite_acceptance.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_infinite_qgate.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_infinite_limits.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_infinite_readiness.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_charged_gbu_production_contract.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_charged_gbu_contour_benchmark_contract.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_charged_gbu_contour_scan_contract.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_charged_gbu_q0_reference.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_charged_gbu_q0_window_audit.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_research_contract.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_effective_couplings.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_meson_interaction_kernel.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_charged_rpa_kernel.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_charged_rpa_provider.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_meson_rpa.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_meson_rpa_adapter.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_meson_density.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_bu_phase_gates.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_phase_normalization.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_charged_phase_backend.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_charged_phase_negative_density_plot_contract.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_freezeout_comparison_contract.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_dense_freezeout.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_dense_execution.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_regulator_checks.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_causal_gbu_full_closure.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_freezeout_trho_overlay.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_meson_mass.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_mott_transition.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_particle_symbols.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_afieldbuilder.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_ward_direction_prescriptions.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_average_scattering_rate.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_thermal_angular_reduction.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_thermal_weighted_sampling.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_thermal_weighted_cache.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_mott_diagnostic_entrypoints.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_generate_xi_smoothness_params.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_phase_guided_transport_scan_plan.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_run_gap_transport_scan_solver_entry.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_xi_smoothness_sampling_lib.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_xi_smoothness_metrics.jl"),
    joinpath(UNIT_DIR, "relaxtime", "test_xi_smoothness_review_merge.jl"),

    # [Simulation] 模拟子系统
    joinpath(UNIT_DIR, "simulation", "test_frame_transformations.jl"),
    joinpath(UNIT_DIR, "simulation", "test_momentum_mapping.jl"),
    joinpath(UNIT_DIR, "simulation", "test_fullserver_compute_handlers.jl"),
    joinpath(UNIT_DIR, "simulation", "test_fullserver_pnjl_handlers.jl"),
    joinpath(UNIT_DIR, "simulation", "test_fullserver_http_utils.jl"),
    joinpath(UNIT_DIR, "simulation", "test_fullserver_transport_handlers.jl"),
    joinpath(UNIT_DIR, "simulation", "test_fullserver_script_task_jobs.jl"),
    joinpath(UNIT_DIR, "simulation", "test_pnjl_scan_job_execution.jl"),
]

function _selected_unit_files()
    raw = strip(get(ENV, "UNIT_FILES", ""))
    isempty(raw) && return nothing

    parts = split(replace(raw, ',' => ';'), ';'; keepempty=false)
    files = String[]
    for p in parts
        f = strip(p)
        isempty(f) && continue
        path = isabspath(f) ? f : joinpath(UNIT_DIR, f)
        isfile(path) || error("UNIT_FILES entry does not exist: $(path)")
        push!(files, path)
    end
    isempty(files) && return nothing
    return files
end

function _should_include_unit_file(path::String)
    file = lowercase(basename(path))

    endswith(file, ".jl") || return false
    startswith(file, "test_") || return false

    include_all = get(ENV, "UNIT_INCLUDE_ALL", "0") in ("1", "true", "TRUE", "yes", "YES")
    include_wip = get(ENV, "UNIT_INCLUDE_WIP", "0") in ("1", "true", "TRUE", "yes", "YES")

    if !include_all
        if (file in DEFAULT_SKIP) && !include_wip
            return false
        end
    end

    # Exclude performance-style tests by default.
    include_perf = get(ENV, "UNIT_INCLUDE_PERF", "0") in ("1", "true", "TRUE", "yes", "YES")
    if occursin("performance", file) && !include_perf
        return false
    end

    return true
end

function _include_dir(dir::String)
    files = sort(readdir(dir; join=true))
    verbose_include = get(ENV, "UNIT_VERBOSE_INCLUDE", "0") in ("1", "true", "TRUE", "yes", "YES")
    for f in files
        isfile(f) || continue
        _should_include_unit_file(f) || continue
        rel = relpath(f, UNIT_DIR)
        if verbose_include
            println("[unit-full] including: " * rel)
        end
        try
            include(f)
        catch err
            println(stderr, "[unit-full] include failed: " * rel)
            println(stderr, "[unit-full] reproduce: UNIT_PROFILE=full UNIT_FILES='" * replace(rel, '\\' => '/') * "' julia --project=. tests/unit/runtests.jl")
            rethrow(err)
        end
    end
    for entry in files
        isdir(entry) || continue
        @testset "$(basename(entry))" begin
            _include_dir(entry)
        end
    end
end

@testset "Unit" begin
    _maybe_precompile_warmup()

    selected = _selected_unit_files()

    if selected !== nothing
        @testset "Selected" begin
            for f in selected
                include(f)
            end
        end
        return
    end

    profile = lowercase(get(ENV, "UNIT_PROFILE", "smoke"))
    _warn_local_non_smoke(profile)

    if profile == "smoke"
        @testset "Smoke" begin
            for f in SMOKE_FILES
                include(f)
            end
        end
    elseif profile == "core"
        @testset "Core" begin
            for f in CORE_SMOKE_FILES
                include(f)
            end
        end
    elseif profile == "full"
        @testset "Types" begin
            _include_dir(joinpath(UNIT_DIR, "types"))
        end

        @testset "Constants" begin
            _include_dir(joinpath(UNIT_DIR, "constants"))
        end

        @testset "Config" begin
            _include_dir(joinpath(UNIT_DIR, "config"))
        end

        @testset "Numerics" begin
            _include_dir(joinpath(UNIT_DIR, "numerics"))
        end

        @testset "NJL" begin
            _include_dir(joinpath(UNIT_DIR, "njl"))
        end

        @testset "Models" begin
            _include_dir(joinpath(UNIT_DIR, "models"))
        end

        @testset "PNJL" begin
            _include_dir(joinpath(UNIT_DIR, "pnjl"))
        end

        @testset "RelaxTime" begin
            _include_dir(joinpath(UNIT_DIR, "relaxtime"))
        end

        @testset "Simulation" begin
            _include_dir(joinpath(UNIT_DIR, "simulation"))
        end
    else
        error("Unknown UNIT_PROFILE=$(profile). Use UNIT_PROFILE=smoke, UNIT_PROFILE=core, or UNIT_PROFILE=full")
    end
end
