# Phase Pipeline

`Models.run_phase_pipeline` is the supported phase entrypoint. It calls the phase implementation directly; there is no generic stage catalog or pipeline runner in this path.

## Execution Routes

The default mode is `:production`. The phase entrypoint maps its temperature grid to `T_start`, `T_end`, and `dT`, then calls `run_production_phase_pipeline`. Production execution performs the configured density and temperature refinement, phase classification, CEP analysis, artifact export, and optional reference promotion.

Use `mode=:research` for a direct calculation on the supplied `T_grid` and `rho_grid`. This route runs the selected `TrhoScan` points, analyzes the resulting curves, and returns the same `PhasePipelineResult` shape.

`run_production_phase_pipeline` is also available as a direct API when its production temperature range should be explicit.

## Minimal Example

```julia
result = Models.run_phase_pipeline(
    :PNJL;
    mode=:research,
    T_grid=[150.0, 160.0],
    rho_grid=collect(0.1:0.1:0.4),
    output_dir="data/outputs/results/phase/example",
    p_num=12,
    t_num=4,
    iterations=80,
)
```

Temperatures are in MeV. Solver parameters, refinement controls, and promotion options are forwarded to the phase implementation and validated there.

## Results and Artifacts

The returned `PhasePipelineResult` contains the model kind, run ID, CEP result, first-order boundary, spinodal, crossover line, diagnostics, effective configuration, artifact paths, and promotion status.

`run_phase_pipeline` writes `run_manifest.json` with the configuration hash and artifact paths after the result is built. The report and summary are written by `build_phase_artifacts`. Reference promotion occurs only when `promote_reference=true` and the configured promotion gate passes.

## CLI

`scripts/pnjl/calculate_phase_structure.jl` maps command-line configuration to `Models.run_phase_pipeline`. The unified CLI exposes the same route as `workflow phase` through `scripts/models/run_unified_scan.jl`. Research CLI runs without an explicit destination default to a new case in the [working area](../../../guides/sop/common_scientific_run.md#10-输出目录与产物合同).

## Implementation

- `src/models/phase/PhasePipeline.jl` owns the direct research route and the public wrapper.
- `src/models/phase/ProductionPhasePipeline.jl` owns production scanning, refinement, and acceptance checks.
- `src/models/phase/PhaseArtifacts.jl` writes the human-readable report and machine-readable summary.
