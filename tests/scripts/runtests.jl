# Research diagnostics, script contracts and repository tooling.
# Run all Julia script tests, or select SCRIPT_PROFILE=pr|core / SCRIPT_FILES.
using Test

const SCRIPT_DIR = @__DIR__
const PROJECT_ROOT = normpath(joinpath(SCRIPT_DIR, "..", ".."))
include(joinpath(PROJECT_ROOT, "scripts", "dev", "optional_environment_paths.jl"))
stack_tool_environment!("test")

const PR_SCRIPT_FILES = [
    joinpath(SCRIPT_DIR, "config", "test_formula_route_closure.jl"),
    joinpath(SCRIPT_DIR, "models", "test_palc_production_contract.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_transport_validation_selection.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_phase_guided_transport_scan_plan.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_run_gap_transport_scan_solver_entry.jl"),
]

const CORE_SCRIPT_FILES = [
    PR_SCRIPT_FILES...,
    joinpath(SCRIPT_DIR, "models", "test_cep_narrow_pilot_contract.jl"),
    joinpath(SCRIPT_DIR, "models", "test_cep_narrow_pilot_v2_contract.jl"),
    joinpath(SCRIPT_DIR, "models", "test_pnjl_cep_hybrid_extrema_guard_feasibility.jl"),
    joinpath(SCRIPT_DIR, "models", "test_pnjl_c2_cep_limited_feasibility.jl"),
    joinpath(SCRIPT_DIR, "pnjl", "test_build_dense_phase_reference.jl"),
    joinpath(SCRIPT_DIR, "pnjl", "test_dense_reference_xi_refinement_plan.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_transport_runner_timing.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_pereira_reference.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_pnjl_stability.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_thermal_admissibility.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_direction_b.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_source_functional.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_charged_gbu_q0_endpoint_audit.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_source_continuation.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_infinite_readiness.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_charged_gbu_contour_benchmark_contract.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_charged_gbu_contour_scan_contract.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_charged_gbu_q0_reference.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_charged_gbu_q0_window_audit.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_research_contract.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_charged_phase_negative_density_plot_contract.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_freezeout_comparison_contract.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_dense_freezeout.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_dense_execution.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_causal_gbu_full_closure.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_freezeout_trho_overlay.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_thermal_angular_reduction.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_thermal_weighted_sampling.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_mott_diagnostic_entrypoints.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_generate_xi_smoothness_params.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_xi_smoothness_sampling_lib.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_xi_smoothness_metrics.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_xi_smoothness_review_merge.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_average_scattering_rate_oracle.jl"),
    joinpath(SCRIPT_DIR, "relaxtime", "test_thermal_weighted_cache_oracle.jl"),
]

function script_test_files()
    raw = strip(get(ENV, "SCRIPT_FILES", ""))
    if !isempty(raw)
        return [isabspath(path) ? path : joinpath(SCRIPT_DIR, path)
                for path in strip.(split(replace(raw, ',' => ';'), ';'; keepempty=false))]
    end
    profile = get(ENV, "SCRIPT_PROFILE", "full")
    profile == "pr" && return PR_SCRIPT_FILES
    profile == "core" && return CORE_SCRIPT_FILES
    profile == "full" || error("SCRIPT_PROFILE must be pr, core or full")
    # Match the historic unit traversal order, with research scripts in their
    # own Julia process. Performance probes remain opt-in.
    files = String[]
    for group in ("config", "models", "pnjl", "relaxtime", "simulation")
        dir = joinpath(SCRIPT_DIR, group)
        isdir(dir) || continue
        for (root, dirs, names) in walkdir(dir)
            sort!(dirs)
            for name in sort(names)
                startswith(name, "test_") && endswith(name, ".jl") || continue
                occursin("performance", name) && get(ENV, "SCRIPT_INCLUDE_PERF", "0") != "1" && continue
                push!(files, joinpath(root, name))
            end
        end
    end
    return files
end

@testset "Script and research tests" begin
    for file in script_test_files()
        isfile(file) || error("Script test does not exist: $file")
        println("[scripts] including: ", relpath(file, SCRIPT_DIR))
        include(file)
    end
end
