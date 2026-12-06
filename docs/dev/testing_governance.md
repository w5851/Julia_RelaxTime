# 测试组织与入口规范（Julia_RelaxTime）

更新时间：2026-11-13

本文件用于统一项目内测试的放置规则、命名规则与入口策略，目标是：
- 默认测试入口"稳定、确定、快速"（CI/本地都不折腾）。
- 五层分类清晰：Unit / Integration / Regression / Validation / Benchmark。
- 非测试制品（分析脚本、性能探针）与测试严格分离。

当前 CI Julia 固定版本：`1.12.5`。调整该版本时，必须同步更新 workflow 与 `Manifest.toml`，避免出现跨版本解析导致的安装或预编译漂移。

大量产物文件同批进入 PR 时，GitHub 的 `paths` 过滤只查看差异的前 300 个文件，可能遗漏后面的源码变更。
合并前按完整 Git 差异核对实际触发的工作流；对缺席但适用的 unit、integration、regression/validation、
dependency、models-entry、legacy-switch 和活动文档检查，在 PR 最终分支上使用 `workflow_dispatch` 补跑，
核对每次运行的 `headSha`，并在 PR 保存结果链接。未触发的检查不能视为通过；已有检查必须正常通过。

`nightly-full-suite` 将 Julia unit、regression、validation 和四组 integration 分为七个独立 job，
保留原 full profile、magnetic nightly 范围和 integration 文件选择。`fail-fast=false` 使其他分片
在一个分片失败后继续给出结果；失败不使用 `continue-on-error` 改写，最终门禁要求所有分片成功。
分片间不共享 Julia 进程状态，各 integration 分片内部仍按原顺序在同一进程运行。
独立的 `Python artifact contracts` job 使用 Poppler 验证原始曲线归档与相图 PNG/PDF 交付，
其结果也进入 nightly 最终门禁。全量 `tests/unit/python` 可本地运行。

---

## 目录分层

| 层级 | 目录 | 用途 | CI 层 |
|------|------|------|-------|
| Unit | `tests/unit/` | 确定性、快速、无外部依赖的单元测试 | smoke / full |
| Numerics | `tests/unit/numerics/` | 核心数值算法测试（Gauss-Legendre、Cauchy PV 等） | smoke |
| Integration | `tests/integration/` | 跨模块端到端正确性 | smoke / nightly |
| Regression | `tests/regression/` | 内部 baseline 数值回归，对比仓库内 CSV 基线 | smoke / full |
| Validation | `tests/validation/` | 外部参考值验证（Fortran / Mathematica / 文献） | nightly / milestone |
| Benchmark | `benchmark/` | 性能比较与隔离的可选 oracle 环境 | PNJL 每周/相关变更/手动；其他按需 |
| 分析脚本 | `scripts/analysis/` | 一次性分析/诊断/扫描脚本（非测试入口） | — |
| 性能脚本 | `scripts/perf/` | Profile/timing 探针脚本（非测试入口） | — |
| 交互脚本 | `scripts/` | 调试/可视化/开发辅助脚本 | — |

### 已废弃目录

- ~~`tests/analysis/`~~ → 已迁移至 `scripts/analysis/`（2026-03-04）
- ~~`tests/perf/`~~ → benchmark 文件迁至 `benchmark/`，profile 脚本迁至 `scripts/perf/`（2026-03-04）
- ~~`tests/unit/integration/`~~ → 已重命名为 `tests/unit/numerics/`（2026-03-04）

## 五层分类标准

### Unit（单元测试）
选择原则：
1. **确定性**：固定随机种子；结果不依赖运行时机/线程调度/浮点噪声放大。
2. **快速**：smoke 以热缓存下约 1 min 为目标；初始化和机器差异单独记录，不把单文件 1–2 s 当准入门槛。
3. **无外部依赖**：不依赖网络、不依赖大数据文件、不依赖用户本地环境（除 `--project=.` 之外）。
4. **不混杂**：不把脚本、性能探针、交互诊断代码放进 `tests/unit`。

### Integration（集成测试）
- 跨模块端到端正确性验证：gap → densities → transport 链路。
- 可以较慢（单文件 < 30s），但仍须确定性。

### Regression（回归测试）
- 使用仓库内固定 baseline CSV，验证代码变更不会引入静默数值漂移。
- 入口统一为 `tests/regression/runtests.jl`。
- smoke 运行小规模固定点；full 运行更大覆盖面或 nightly 基线。
- 导出脚本保留在 `scripts/dev/`，但门禁逻辑必须落到 `@testset`。
- 默认 solver 策略、AD 路径或数值内核变化时，先对旧基线运行受影响回归并解释差异；只有预期数值承诺改变时才通过对应 export 脚本更新基线。算法升级或内部重构本身不要求重生 baseline。

### Validation（验证测试）
- Fortran / Mathematica 参考值对照。
- `VALIDATION_PROFILE=full` 递归执行 `pnjl/`、`relaxtime/` 和 `models/` 下的现有验证测试。
- 使用固定参考数据文件，容差在 `isapprox` 层显式标注。
- 若某个 digitized literature target 经多份 legacy 实现交叉验证后被判定为 disputed，则保留原始数据文件不改写，在 acceptance target 中禁用该点，并以单独记录 provenance 的 legacy consensus target 替补。
- 允许更宽松的运行时间。

### Benchmark（性能基准）
- 使用 `BenchmarkTools.jl`。
- 可选比较 oracle 与额外 benchmark 依赖放入独立 `benchmark/Project.toml`；环境叠加方式见命令参考。
- 入口：`benchmark/` 下的独立脚本，批量趋势比较见 [benchmark trend guide](../guides/benchmark_trends.md)。
- PNJL 单点/扫描 benchmark 从 `benchmark/Project.toml` 加载 BenchmarkTools；定时观测、环境记录、比较口径和历史 artifact 入口见 [benchmark 趋势观测](../guides/benchmark_trends.md)。相对波动仅作预警，不代替数值回归。

## 子系统分目录

按子系统管理 unit 测试：
- `tests/unit/pnjl/`：PNJL 求解器、热力学、积分缓存等
- `tests/unit/relaxtime/`：RelaxTime/散射率/截面等
- `tests/unit/numerics/`：核心数值算法（Gauss-Legendre、Cauchy PV、动量映射）
- `tests/unit/models/`：模型工厂、适配器、后端桥接
- `tests/unit/config/`：配置加载与校验

根目录 `tests/unit/*.jl` 只保留：
- `tests/unit/runtests.jl`（入口）
- 少量无法归属子系统的通用测试

## 单测命名

- 测试文件统一：`test_*.jl`
- Benchmark 文件：`bench_*.jl`（`benchmark/` 下）或 `benchmark_*.jl`
- 非测试脚本严禁命名为 `test_*.jl`

## 单测入口策略

入口文件：`tests/unit/runtests.jl`

运行档：
- `UNIT_PROFILE=smoke`（默认）：精选、稳定、确定性的测试集合，长期保持绿色。
- `UNIT_PROFILE=core`：CI 与合并前的较广行为覆盖；与 smoke 的职责不同。
- `UNIT_PROFILE=full`：递归运行各单元测试目录及其嵌套子目录中的 `test_*.jl`，由 nightly 检查；失败需定位并修复。每层先运行本层文件，再按目录名顺序进入子目录，仍遵守下述 performance/WIP 选择规则。

环境变量（以入口实现为准）：
- `UNIT_PROFILE=smoke|core|full`
- `UNIT_INCLUDE_PERF=1`：full 下允许 include performance 相关测试（默认关闭）。
- `UNIT_INCLUDE_WIP=1`：允许 include `DEFAULT_SKIP` 中的迁移测试。
- `UNIT_FILES=path1,path2,...`：仅运行指定单元测试文件。

## 回归测试入口策略

入口文件：`tests/regression/runtests.jl`

环境变量（以入口实现为准）：
- `REGRESSION_PROFILE=smoke|core|full`
- `REGRESSION_FILES=path1,path2,...`：仅运行指定回归文件
- `REGRESSION_MAGNETIC_SCOPE=smoke|nightly`：切换 PNJL magnetic baseline 口径

## PNJL 求解器相关约定

- 随机采样测试必须**确定性**（固定 RNG seed），默认样本数保守。
- 参数空间扫描放 `scripts/pnjl/`，不放 unit。

## 后端对比测试约定

> 注：`solver_backend` 参数已弃用（P3.5, 2026-03-04），现统一走 models 路径。

- 基线使用固定点集（固定 `T/μ/xi`、固定积分节点与配置），统一存放于 `tests/baselines/<domain>/`。
- 容差在测试断言层（`isapprox(...; rtol=..., atol=...)`），不通过被测函数 keyword 注入。
- Transport smoke 口径：
  - 固定点：`(T,μ)=(0.75,0.00),(0.90,0.00),(1.05,0.00),(0.90,0.15)`
  - 比较量：`η/σ/ζ`
  - 容差：`rtol=8e-2`, `atol=1e-6`
- 容差调整在对应基线说明或 issue/PR 记录误差来源与对比证据。

## Regression 与 Validation 的边界

- `tests/regression/`：当前代码 vs 仓库内部 baseline。
- `tests/validation/`：当前代码 vs 外部参考实现或文献数据。
- 不再将内部 baseline 回归继续堆入 `tests/validation/`。

## smoke → full 迁移触发条件

当测试不再满足 smoke 的"高价值、低成本、稳定"原则时应迁出：

- 移入 `full`：
  - 单文件运行时长稳定超过 ~10s；
  - 依赖较重初始化或更大输入规模。
- 移入 `benchmark/`：
  - 主要目标是性能/缩放趋势比较，非功能正确性。
- 触发后动作：
  - 在 `runtests.jl` 分组注释中说明迁移原因；
  - 在对应 issue/PR 说明覆盖变化；
  - 只有迁出后留下重要行为覆盖缺口时才补替代 smoke，不按迁出文件数量新增测试。

## 测试价值与触发范围

- 测试应捕获实际行为错误：公式/极限、单位、分支、稳定接口、失败语义或数值漂移。
- 退役脚本同时移除专用测试；仍在使用的解析器、恢复器或数据适配器保留行为覆盖。历史 YAML 的文字、文件数量及已执行的清理动作由 Git 记录，不作为持续回归目标。
- 不按源码文件 1:1 配置测试；不固定当前任务、分支、SHA 或内部调用措辞。
- 架构禁用规则使用静态检查；源码中出现函数名或字符串不构成该行为已执行的证明。
- 文档或任务治理的 fixture 测试由对应 CI 维护，不重复纳入 unit core；full 仍可覆盖这些测试。
- 每次生成新数据/图件只验证该次输入与产物；公共框架测试随公共代码变化触发。
- 纯文档修改检查受影响链接和契约即可；不要求 numerical regression。数值语义变化按受影响的 unit/integration/regression/validation 层验证。

### 慢 CLI smoke 的替代策略

- 会冷启动 Julia 子进程、加载 `Models`、并执行数值扫描的 CLI 测试，不应作为默认 smoke 路径运行。
- 默认 smoke 应优先覆盖轻量 contract：参数解析、输出字段、配置入口、路径治理和错误拒绝语义。
- 完整 CLI smoke 可保留为显式 opt-in 或 full/nightly 任务，并必须在测试文件中标明触发环境变量。
- `run_combined_meson_density_scan.jl` 的默认 integration 覆盖使用 `scripts/relaxtime/combined_meson_density_scan_contract.jl`，完整 CLI 验证通过 `RUN_COMBINED_MESON_DENSITY_CLI_SMOKE=1` 显式启用。

## Benchmark 基础设施

```
benchmark/
├── Project.toml       # 独立依赖（BenchmarkTools、可选 QuadGK oracle）
├── README.md          # 说明与运行方法
├── relaxtime/         # 输运相关 benchmark
│   ├── bench_*.jl
│   └── benchmark_*.jl
└── pnjl/              # PNJL 相关 benchmark
    └── *.jl
```

运行方式：
```sh
julia --project=. benchmark/pnjl/bench_number_densities.jl
```

各基准使用独立 Julia 进程；需要可选 oracle 时按 [benchmark/README.md](../../benchmark/README.md) 叠加环境。

## Models 入口契约检查（新增）

- 脚本：`scripts/dev/check_models_entry_contract.jl`
- 目的：检查 `src/models/entrypoints.jl` 与 `src/models/Models.jl` 的公开入口一致性，避免新增能力绕开统一入口。
- 当前策略：
  - 硬失败：核心公开入口缺失；
  - 软告警：历史兼容差异与“直接 include 内部 workflow 文件路径”调用点（用于迁移期观察，不立即阻断）。

建议在本地提交前与 CI 维护流程中执行：

```powershell
julia --project=. scripts/dev/check_models_entry_contract.jl
```
