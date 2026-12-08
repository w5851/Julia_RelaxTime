# Models 入口工作流总览

本文档是 `Models` 统一工作流主题的首选入口，优先面向“想通过 `Models` 快速完成一个业务工作流调用”的使用者。

## 何时使用本主题

当你希望通过 `Models` 聚合入口完成以下任一任务时，应从这里开始：

- 先求平衡态，再计算输运系数
- 基于已有平衡态结果，直接计算输运系数
- 先求平衡态，再计算介子质量、宽度与 Mott 阈值
- 基于已有平衡态结果，直接计算介子质量、宽度与 Mott 阈值
- 先求平衡态，再计算介子 pressure / EOS 组合量
- 求解 PNJL 的 BQS 平衡背景，计算带电介子部分产额和两个 K/π 比值

## 首选公开入口

公开导出统一声明在 [src/models/exports_public.jl](../../../../src/models/exports_public.jl)。

优先使用的 API：

- `Models.solve_gap_and_transport`
- `Models.solve_transport_from_equilibrium`
- `Models.solve_gap_and_meson_point`
- `Models.solve_meson_point_from_equilibrium`
- `Models.solve_gap_and_meson_thermo_point`
- `Models.solve_charged_meson_density_point`
- `Models.run_charged_gbu_freezeout_scan`
- `Models.run_scan_pipeline`

完整稳定导出索引见 [generated/Exports.md](generated/Exports.md)。领域 workflow 子模块属于实现细节，调用方使用上面的 `Models` API。

## 常用计算路径

### 1. 平衡态 + 输运一体化

`Models.solve_gap_and_transport` 适合“给定 `(T_fm, mu_fm, xi)`，直接得到平衡态与 `(eta, zeta, sigma)`”的场景。

更详细的输入合同与性能提示见 [docs/api/relaxtime/workflow/TransportWorkflow.md](../../relaxtime/workflow/TransportWorkflow.md)。

### 2. 基于已知平衡态直接算输运

`Models.solve_transport_from_equilibrium` 适合你已经有 `equilibrium` 或已经整理好 `quark_params` 与 `thermo_params`，不想重复求解 gap 的场景。

### 3. 平衡态 + 介子质量/Mott 阈值一体化

`Models.solve_gap_and_meson_point` 适合“给定一个点，直接求出多个介子通道的质量、宽度、阈值与 gap”的场景。

更详细的通道与返回结构见 [docs/api/pnjl/MesonMassWorkflow.md](../../pnjl/MesonMassWorkflow.md)。

### 4. 基于已知平衡态直接算介子点

`Models.solve_meson_point_from_equilibrium` 适合你已经有 `Models.solve(...)` 的
`SolverResult`，并且不希望再次运行 gap solver 的场景。当前 combined meson-density
`--path trho_asymmetric` 就使用该 adapter 把 `FixedAsymmetricRho` 接到同一套
meson mass / density 后处理。

### 5. 平衡态 + 介子热力学一体化

`Models.solve_gap_and_meson_thermo_point` 适合“给定一个点，直接得到 mesonic contribution 与最小 EOS 组合量”的场景。

若你需要 phase-shift / generalized BU reference 口径，使用：

- `Models.solve_gap_and_meson_thermo_point(...; formulation=:phase_shift)`

更详细的字段合同见 [MesonThermoWorkflow.md](MesonThermoWorkflow.md)。

### 6. PNJL BQS 背景上的带电介子密度

`Models.solve_charged_meson_density_point(T_MeV, muB_MeV)` 计算四通道 GBU 部分数密度。
`Models.run_charged_gbu_freezeout_scan` 沿指定冻结线扫描，并写出通道产额和比值。
[带电 RPA、BU 与 GBU](../../relaxtime/meson_density/ChargedGBUResearchWorkflow.md)

## Scan pipeline

`Models.run_scan_pipeline(kind; kwargs...)` 运行内置扫描并写出 run manifest。`kind` 支持 `:tmu`、`:trho` 与 `:magnetic`，返回值包含扫描统计、扫描层已解析的 `effective_config`、manifest 路径和诊断状态。需要更细的扫描配置时，直接使用 `Models.run_tmu_scan`、`Models.run_trho_scan` 或 `Models.run_magnetic_scan`。

Phase 计算通过 `Models.run_phase_pipeline` 或 `Models.run_production_phase_pipeline` 进入；执行细节见 [PhasePipeline.md](PhasePipeline.md)。RelaxTime 编排由 `scripts/relaxtime/run_relaxtime_orchestrator.jl` 直接完成。

## 最短示例

### `solve_gap_and_transport`

```julia
include("src/models/Models.jl")
tau = (u=1.0, d=1.0, s=1.0, ubar=1.0, dbar=1.0, sbar=1.0)
res = Models.solve_gap_and_transport(
    0.15,
    0.0;
    xi=0.0,
    compute_tau=false,
    compute_bulk=false,
    tau,
)
```

### `solve_gap_and_meson_point`

```julia
res = Models.solve_gap_and_meson_point(
    0.15,
    0.0;
    xi=0.0,
    mesons=(:pi, :K, :eta, :eta_prime),
)
```

`Models` 对外稳定符号见导出索引。实现模块和参数适配器不属于该 API，调用方不应依赖其内部路径。
