# Agent 架构总览

供所有 agent（Codex、Claude Code、DeepSeek、Copilot）共用的模块与子系统结构说明。规则在 [AGENTS.md](../../AGENTS.md)，可执行命令在 [命令目录](../dev/agent_command_reference.md)，测试分层在 [testing_governance](../dev/testing_governance.md)。本页只回答「代码在哪里、按什么顺序串起来」。

## Include-driven 模块系统

没有 `src/PackageName.jl` 入口。模块直接在 `Main` 下 `include`，并自带重复加载守卫：

```julia
if !isdefined(Main, :ModuleName)
    include("src/path/to/module.jl")
end
```

`using` / `import` 放在模块顶部，编码与导入风格规则见 [AGENTS.md](../../AGENTS.md)。

## 模型体系（`src/models/`）

用户可见操作统一走 `src/models/entrypoints.jl`（`Models` 模块）；`src/pnjl/PNJL.jl` 是历史兼容背景，不作为入口。

类型层级（已按源码核对）：

```
AbstractQCDModel
├── AbstractNJLModel
│   ├── NJLModel
│   └── NJL2Model
├── AbstractPNJLModel
│   ├── PNJLModel
│   ├── PNJLMagneticModel
│   └── RPNJLModel
├── RotationModel
└── GasLiquidModel
```

各模型的类型文件提供 `model_capabilities` 和计算方法。统一入口通过这些方法分派，并在不支持请求时抛出 `UnsupportedCapabilityError`。

## 求解器（`src/models/solver/`）

- 约束模式：`FixedMu`、`FixedRho`、`FixedEntropy`、`FixedSigma`、`FixedAsymmetricRho`。
- 调用链：`solve()` / `solve_constraint()` → `build_problem_spec()`（`ProblemSpec`）→ `ProblemSpec.forward_solve()` → `ConstraintSolver`（NLsolve 后端）或 `GapSolver`。
- `CandidateGovernance` 对多个 seed 策略的结果做评估并选出物理分支。
- 微分引擎（`src/models/solver/diff/`）：默认 `TaylorDiff`（`:auto` → `:taylordiff`）；gap 方程梯度用 `ForwardDiff`。`derivative_backend=:forwarddiff` 的 ImplicitFunction fallback **已下线**；底层 `solve_pnjl_with_flavor_mu_derivatives` 当前仅支持 `order=1`，更高阶张量留给 susceptibility 层（见 `src/models/solver/compat/ImplicitGapLegacy.jl`）。
- 结构不变量：非 fixedmu 模式使用 flattened joint-solve 语义；改动边界由 [AGENTS.md](../../AGENTS.md) 规定。

## 相图流水线（`src/models/phase/`）

- 主流程：`PhasePipeline.jl` / `ProductionPhasePipeline.jl` 串联各阶段。
- 生产扫描与汇总分布在 [production_phase](../../src/models/phase/production_phase/) 下。`TemperatureScans.jl` 执行单温度扫描，`TemperatureSweep.jl` 编排温度网格，`ProductionArtifacts.jl` 汇总产物。
- 阶段实现：`CEPDetector.jl`（含 spinodal 相关判定）、`CrossoverLine.jl`、`AdaptiveRhoRefinement.jl`、`RhoSupportRefinement.jl`、`PhaseGridConvergence.jl`。
- 产物：`PhaseArtifacts.jl` 写出 `phase_report.md` 与 `phase_summary.json`，读写细节在 `PhaseIO.jl`。

## RelaxTime / 输运（`src/relaxtime/`）

按依赖顺序：

`OneLoopIntegrals` → `PolarizationAniso`（含 `PolarizationCache`）→ `AFieldBuilder` → `EffectiveCouplings` → `MesonPropagator` → `TotalPropagator` → `MesonMass` → `MottTransition` → `DifferentialCrossSection` → `ScatteringAmplitude` → `AverageScatteringRate` → `RelaxationTime` → `TransportCoefficients`（η、ζ、σ）。

- [输运系数实现](../../src/relaxtime/transport_coefficients/) 将末端积分、黏滞与电导公式、守恒荷扩散分为三个文件。
- [介子密度实现](../../src/relaxtime/meson_density/) 按稳定极点、有限宽度、相移和 Beth–Uhlenbeck 积分组织。
- [ChargedGBU](../../src/relaxtime/ChargedGBU.jl) 加载带电双线极化、retarded 相移、解析隙计数与连续谱积分。由 [ChargedGBUWorkflow](../../src/models/workflow_apps/ChargedGBUWorkflow.jl) 连接 PNJL BQS 背景、单点产额和冻结线扫描。

## Workflow 入口

- Transport、meson mass/density/thermo 的组合计算由 `src/models/workflow_apps/` 实现，通过 `Models` 的稳定函数调用。
- [介子质量工作流](../../src/models/workflow_apps/MesonMassWorkflow.jl) 编排平衡背景和介子通道。混合分支跟踪、求根补救及选根规则位于 [meson_mass](../../src/models/workflow_apps/meson_mass/)。
- `src/models/scans/` 实现 T-mu、T-rho、magnetic 等扫描；`Models.run_scan_pipeline` 为扫描结果写 manifest。
- 相图的 research 与 production 路径由 `src/models/phase/PhasePipeline.jl` 和 `ProductionPhasePipeline.jl` 直接编排。
- `scripts/relaxtime/run_relaxtime_orchestrator.jl` 直接编排 RelaxTime 计算；`src/` 不再回调该脚本。

通用 `workflow_engine/`、stage catalogs 与 `run_workflow_pipeline` 已退役。公开计算入口和实现模块的边界见 [Models workflow API](../api/models/workflows/Overview.md)。

## 配置系统（`config/`）

TOML 加继承：模型参数 `config/models/<model>/default.toml`（可用 `unittest.toml` 覆盖）、共享物理常数 `config/physics/default.toml`、工作流档案 `config/workflows/`；由 `src/config/ConfigLoader.jl` 加载。
