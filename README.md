# Julia RelaxTime

Julia PNJL/NJL 计算平台：相图与扫描、Mott 相变/介子质量、各向异性输运/弛豫时间与守恒荷扩散系数、介子热力学、`Models` 统一入口与可复现工作流。

## 论文公式与复现

在仓库根目录用 Julia 1.12.5 初始化环境 `julia --project=. -e 'using Pkg; Pkg.instantiate()'`。下表使用输运稿的 LaTeX 公式标签，每条命令计算一个示例点。

| 论文公式 | 核心源码 | 复现命令 |
| --- | --- | --- |
| PNJL 组分质量与能隙方程 `eq:constituent-masses`、`eq:gap-equations` | [质量关系](src/models/pnjl_physics/PNJLCore.jl)、[能隙残差](src/models/solver/runtime/GapSolver.jl) | `julia --project=. scripts/models/run_unified_scan.jl scan tmu --model_kind=PNJL --T_values=150 --mu_values=0 --xi_values=0.0 --output_path=data/outputs/results/paper_gap_smoke.csv --overwrite=true` |
| 极化与 RPA 介子传播子 `eq:meson-polarization`、`eq:meson-propagator` | [极化](src/relaxtime/PolarizationAniso.jl)、[传播子](src/relaxtime/MesonPropagator.jl)、[介子极点](src/relaxtime/MesonMass.jl) | `julia --project=. scripts/relaxtime/run_gap_meson_mass_scan.jl --tmin 150 --tmax 150 --mubmin 0 --mubmax 0 --output data/outputs/results/paper_meson_smoke.csv --overwrite` |
| 截面积分边界、热平均散射率与弛豫时间 `eq:mandelstam-limits`、`eq:averaged-rate`、`eq:relative-velocity`、`eq:relaxation-time`，以及剪切、导电与体黏系数 `eq:shear`、`eq:conductivity`、`eq:bulk` | [截面](src/relaxtime/TotalCrossSection.jl)、[热平均与相对速度](src/relaxtime/AverageScatteringRate.jl)、[弛豫时间](src/relaxtime/RelaxationTime.jl)、[输运系数](src/relaxtime/transport_coefficients/ViscosityAndConductivity.jl) | `julia --project=. scripts/relaxtime/run_frozen_transport_scan.jl --input data/inputs/relaxtime/transport/frozen_v15_20261121/mode_a_grid.csv --outdir data/outputs/results/paper_transport_smoke --sampling-profile ward_moller_sphere_v1 --point-list a0001` |

论文整批结果的计算版本、冻结输入、终端重放与绘图命令见 [Ward/Møller 数值清单](data/outputs/results/relaxtime/transport/ward_moller/ward_moller_sphere_20261121_v1/numerical_manifest.json)。

[![Latest Release](https://img.shields.io/github/v/release/w5851/Julia_RelaxTime?label=release)](https://github.com/w5851/Julia_RelaxTime/releases/latest)

查看其他计算路线、公式信源和验证范围，可查阅[已实现计算能力与方法追踪清单](docs/reference/implemented_capabilities.md)。

[中文](#中文) | [面向-llm--agent](#面向-llm--agent)

---

<a name="中文"></a>

## 中文

Latest Release: [releases/latest](https://github.com/w5851/Julia_RelaxTime/releases/latest)

## 1) 三步 Quickstart（脚本链路优先）

下面是新用户默认路径：先跑通相图最小产线，再按文档扩展。

> 预期时长：完成环境准备后，主命令通常在 5-10 分钟内得到最小产物（视机器配置而定）。

<details open>
<summary><b>面向人类用户</b></summary>

### Step 1. 环境准备

```powershell
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
```

### Step 2. 运行最小可复现实验

Windows / PowerShell：

```powershell
powershell -ExecutionPolicy Bypass -File scripts/dev/run_with_sysimage.ps1 scripts/pnjl/calculate_phase_structure.jl --preset=smoke --output_dir=data/outputs/results/phase_smoke
```

Linux / macOS：

```bash
sh scripts/dev/run_with_sysimage.sh scripts/pnjl/calculate_phase_structure.jl --preset=smoke --output_dir=data/outputs/results/phase_smoke
```

### Step 3. 校验产物

```powershell
julia --project=. -e 'println(isfile("data/outputs/results/phase_smoke/phase_summary.json") && isfile("data/outputs/results/phase_smoke/phase_report.md"))'
```

输出为 `true` 表示最小链路成功。

可选次级入口（非主链路）：

```powershell
julia --project=. scripts/server/server_full.jl
```

Quickstart 运行后若不希望保留示例产物，可清理：

```powershell
Remove-Item -Recurse -Force "data/outputs/results/phase_smoke"
```

</details>

<a id="面向-llm--agent"></a>

<details>
<summary><b>面向 LLM / Agent</b></summary>

协作规则以 [AGENTS.md](AGENTS.md) 与 [.github/copilot-instructions.md](.github/copilot-instructions.md) 为准。
按变化影响选择已有验证，命令见 [Agent command reference](docs/dev/agent_command_reference.md)；稳定入口和数值语义变化时同步相应文档与回归证据。

</details>

## 2) 稳定脚本入口矩阵（白名单）

稳定用户入口以 `docs/guides/scripts/README.md` 为准；README 仅列核心白名单。

### 这个项目能做哪些物理计算（以及用哪个脚本）

下面按“核心稳定入口 + 专题能力入口”给出可执行能力矩阵。

#### A. 核心稳定入口（默认优先）

| 计算能力 | 典型用途 | 推荐脚本入口 | 最小用法（示例） |
|---|---|---|---|
| PNJL 相结构 / 相图产线 | 生成 boundary/spinodal/crossover/CEP 与报告 | `scripts/pnjl/calculate_phase_structure.jl` | `powershell -ExecutionPolicy Bypass -File scripts/dev/run_with_sysimage.ps1 scripts/pnjl/calculate_phase_structure.jl --preset=smoke --output_dir=data/outputs/results/phase_smoke` |
| PNJL T-μ / T-ρ 扫描 | `Models` 主链统一网格扫描、单点/批量求解 | `scripts/models/run_unified_scan.jl` | `powershell -ExecutionPolicy Bypass -File scripts/dev/run_with_sysimage.ps1 scripts/models/run_unified_scan.jl scan tmu --model_kind=PNJL --T_values=150 --mu_values=0,100 --xi_values=0.0 --output_path=data/outputs/results/tmu_smoke.csv --overwrite=true` |
| 守恒荷易感性与累积量 | `chi_BQS` / cumulant / `Ssigma` / `kappa_sigma2` | `scripts/pnjl/run_conserved_charge_susceptibilities.jl` | `powershell -ExecutionPolicy Bypass -File scripts/dev/run_with_sysimage.ps1 scripts/pnjl/run_conserved_charge_susceptibilities.jl --help` |
| 各向异性 PNJL 输运系数扫描 | 平衡求解 + 弛豫时间 + RTA 输运系数批量计算 | `scripts/relaxtime/run_gap_transport_scan.jl` | `powershell -ExecutionPolicy Bypass -File scripts/dev/run_with_sysimage.ps1 scripts/relaxtime/run_gap_transport_scan.jl --help` |
| RelaxTime 工作流编排 | 统一触发 `transport` / `cross-section` 产线 | `scripts/relaxtime/run_relaxtime_orchestrator.jl` | `powershell -ExecutionPolicy Bypass -File scripts/dev/run_with_sysimage.ps1 scripts/relaxtime/run_relaxtime_orchestrator.jl transport --help` |
| 模型服务/API 调用 | 通过 HTTP 服务调用模型求解能力 | `scripts/server/server_full.jl` | `powershell -ExecutionPolicy Bypass -File scripts/dev/run_with_sysimage.ps1 scripts/server/server_full.jl` |

#### B. 专题能力入口（研究/后处理常用）

| 计算能力 | 典型用途 | 脚本入口 | 最小用法（示例） |
|---|---|---|---|
| Mott 相变扫描 | 介子质量与 Mott 阈值随 `T/xi` 变化扫描 | `scripts/relaxtime/run_mott_phase_scan.jl` | `julia --project=. scripts/relaxtime/run_mott_phase_scan.jl --help` |
| Phase-guided transport 邻域扫描 | 围绕相变线 / 固定温度稀疏窗口生成 canonical transport case | `scripts/relaxtime/run_phase_guided_transport_scan.jl` | `julia --project=. scripts/relaxtime/run_phase_guided_transport_scan.jl --mode fixed-T-sparse-muB --xi-list -0.5,-0.2,0.0,0.2 --muB-list 0,450,900 --T-list 120,160,200 --dry-run` |
| Gap + 介子质量联合扫描 | 生成 Mott 相关基础数据（mass/width/threshold） | `scripts/relaxtime/run_gap_meson_mass_scan.jl` | `julia --project=. scripts/relaxtime/run_gap_meson_mass_scan.jl --help` |
| Mott 派生 CSV / 可视化模式 | 从主扫描结果生成派生字段与绘图输入 | `scripts/relaxtime/run_mott_phase_derived_csv.jl` / `scripts/relaxtime/run_mott_phase_plot_modes.jl` | `julia --project=. scripts/relaxtime/run_mott_phase_derived_csv.jl --help` |
| 各向异性相图模板实验 | 按 `xi` 批量跑扫描 + 相结构 + 可选绘图 | `scripts/pnjl/run_aniso_phase_template.jl` | `julia --project=. scripts/pnjl/run_aniso_phase_template.jl --profile=smoke --xi-values=0.0,0.2` |
| 磁场 PNJL equilibrium 生产扫描 | 完整五维 FixedMu 的 `(T,mu,eB)` 扫描，并保留 selected/candidates 分支 CSV | `scripts/models/run_unified_scan.jl scan magnetic` | `julia --project=. scripts/models/run_unified_scan.jl scan magnetic --model_kind=PNJLMagnetic --solver_mode=fixed_mu --T_values=150 --mu_values=0 --eB_values=20000 --xi_values=0 --output_path=data/outputs/results/pnjl/scan/magnetic/selected.csv` |
| 磁场固定态内核诊断 | 固定 `x_state` 的 Omega、密度、`n_max` 或稳定性诊断，不是 equilibrium 扫描 | `scripts/pnjl/run_magnetic_point.jl` / `run_magnetic_eb_scan.jl` / `run_magnetic_stability_scan.jl` | `julia --project=. scripts/pnjl/run_magnetic_eb_scan.jl` |
| 手动工作流产物编排 | 人工控制 `cross_section/temperature_scan_muB0_xi0/fixed_temperature_xi_scan_muB0` 产物生成（兼容旧别名 `plan_a/plan_b`） | `scripts/relaxtime/run_manual_relaxation_scan_workflow.jl` | `julia --project=. scripts/relaxtime/run_manual_relaxation_scan_workflow.jl --help` |

说明：
- 稳定白名单以 `docs/guides/scripts/README.md` 为准。
- `run_*.jl` 全量能力目录见 `docs/guides/scripts/run_script_catalog.md`。
- 若在 Windows / PowerShell 环境运行稳定 CLI，默认优先使用 `scripts/dev/run_with_sysimage.ps1`。
- 若在 Linux / macOS 环境运行稳定 CLI，默认优先使用 `scripts/dev/run_with_sysimage.sh`。
- 两个 wrapper 都会在本机 sysimage 可用且与当前 `HEAD` 匹配时自动接管冷启动优化；默认若 sysimage 缺失、元数据缺失或 commit 漂移，则自动重建本地 sysimage。
- fresh clone / 新机器如需获取匹配的预构建 sysimage，可先运行 `scripts/dev/bootstrap_sysimage.ps1` 或 `scripts/dev/bootstrap_sysimage.sh`。
- wrapper mismatch policy 为 `fallback | strict | rebuild`，默认 `rebuild`。

### 从稳定入口到深层文档

- 相图主产线：`scripts/pnjl/calculate_phase_structure.jl`
  - 执行与复现 SOP：`docs/guides/sop/workflows/pnjl_phase_structure.md`
  - 用户说明：`docs/guides/scripts/README.md`
  - API 入口：`docs/api/models/phase/README.md`
- T-μ / T-ρ 扫描：`scripts/models/run_unified_scan.jl`
  - 用户说明：`docs/guides/scripts/README.md`
  - API 入口：`docs/api/models/scans/README.md`
- 磁场 `(T,mu,eB)` equilibrium 扫描：`scripts/models/run_unified_scan.jl scan magnetic`
  - API 细账：`docs/api/models/scans/MagneticScan.md`
  - 公式审核表：`docs/reference/formula/models/pnjl_magnetic/PNJL_magnetic_core.md`
- `Models` 工作流与统一编排
  - API 入口：`docs/api/models/workflows/README.md`
- 守恒荷 susceptibility / cumulant
  - API 入口：`docs/api/models/derived/susceptibility/README.md`
  - 当前导数后端口径：单方向 `B/Q/S` 默认走 TaylorDiff fast path，mixed BQS 走内部 multivariate Taylor jet；旧 `:forwarddiff` susceptibility fallback 已下线。
- 各向异性输运 / Relaxtime 工作流
  - 执行与复现 SOP：`docs/guides/sop/workflows/relaxtime_transport.md`
  - 用户说明：`docs/guides/scripts/README.md`
  - API 入口：`docs/api/relaxtime/transport/README.md`
  - 当前默认算法：`thermal_weighted_v1`，采用完整 A^xi 与 cm 相对速度；背景、热平均、末端积分和采样误差统一配置。
  - 历史 CM 处方先得到 1819 点，后以 η 加密网格扩展为 1867 点；两批结果及其晋升记录均可追溯。覆盖范围见[历史输运生产计划](docs/analysis/relaxtime/threshold_cache_upgrade_20261021_analysis/production_plan_20261023.md)。
  - 当前输运稿审阅数据：采用 Ward/Møller 结果（[ward_moller_sphere_20261121_v1](data/outputs/results/relaxtime/transport/ward_moller/ward_moller_sphere_20261121_v1/README.md)，1867 个背景点 / 31739 条通道率）及对应的论文矢量交付包。当前稿件图件、数值层和晋升状态以 [publication_clean_current.json](docs/analysis/relaxtime/phase_guided_transport/publication_clean_current.json) 为唯一选择入口；`publication_clean_v15` 是已退役的历史图层，不是当前正式图层。通用输运运行默认配置 `thermal_weighted_v1` 与论文 Ward/Møller 结果管线属于不同层次，不能据此混同其相对速度约定。现行口径见[输运专题](docs/analysis/relaxtime/phase_guided_transport/README.md)。
  - 历史图层：原 v15（`publication_clean_v15_pdf`，76 张 PDF，基于 1867 点 η 加密网格）作为历史接受记录保留，不再作为当前审阅数据源；其图件与 manifest 已从当前树退役，可从 Git 历史恢复。v14 是已验收的前驱，其重复图件及 v14/raw 渲染依赖均已退役；相关晋升与资格材料仅作为历史证据保留。
  - 工程源码、测试、逐文件清单和恢复方式见[工程交付](data/outputs/results/relaxtime/transport/threshold_cache_upgrade_20261021/engineering_delivery_20261104_v1/README.md)；旧prod_v1/prod_v2及旧图层只保留历史证据和恢复用途。
- 介子热力学 / 介子数密度
  - 介子热力学 SOP：`docs/guides/sop/workflows/meson_thermodynamics.md`
  - 介子数密度 SOP：`docs/guides/sop/workflows/meson_density.md`
  - API 入口：`docs/api/models/workflows/MesonThermoWorkflow.md`、`docs/api/models/workflows/MesonDensityWorkflow.md`
- Web/API 服务入口：`scripts/server/server_full.jl`
  - 当前状态：`docs/guides/STATUS.md`

## 3) 能力边界与非目标

- 稳定入口采用白名单治理；未进入白名单的脚本默认不作为用户入口。
- `scripts/dev/`、`scripts/analysis/`、`scripts/debug/`、`scripts/perf/` 主要用于开发/分析/排障/性能探针。
- 历史路径与旧调用方式仅作兼容参考，不建议作为新流程基线。
- 前端页面当前定位为框架与联调载体，不作为本仓库“主计算能力入口”。

## 4) 推荐验证命令

### 产物级验证（面向运行者）

```powershell
julia --project=. -e 'println(isfile("data/outputs/results/phase_smoke/phase_summary.json") && isfile("data/outputs/results/phase_smoke/phase_report.md"))'
```

### 维护者检查（面向协作/提交流程）

```powershell
julia --project=. scripts/dev/check_docs_consistency.jl
julia --project=. scripts/dev/check_sop_governance.jl
julia --project=. scripts/dev/check_script_entrypoints.jl
julia --project=. -e 'ENV["UNIT_PROFILE"]="smoke"; include("tests/unit/runtests.jl")'
```

## 5) 文档导航（按目标）

### 用户/运行

- [指南总入口](docs/guides/README.md)
- [QUICKSTART](docs/guides/QUICKSTART.md)、[USER_GUIDE](docs/guides/USER_GUIDE.md)、[STATUS](docs/guides/STATUS.md)
- [稳定脚本白名单](docs/guides/scripts/README.md)
- [生产/绘图 SOP](docs/guides/sop/README.md)
- [PNJL benchmark 趋势与历史结果](docs/guides/benchmark_trends.md)

### 开发/治理

- [工程治理总入口](docs/dev/README.md)（`active/`、`backlog/`、`archived/`）
- [架构决策记录（ADR）](docs/decisions/README.md)
- [发布治理（v0.1.1）](docs/guides/RELEASE_GOVERNANCE_v0.1.1.md)

### 科研分析与证据

- [科研分析与证据索引](docs/analysis/README.md)
- [科研证据留存规范](docs/analysis/governance/research_evidence.md)

### API/实现细节

- [API 总入口](docs/api/README.md)
- [架构索引](docs/architecture/README.md)
- [参考资料总入口](docs/reference/README.md)
- [已实现计算能力与方法追踪清单](docs/reference/implemented_capabilities.md)

## 6) 仓库结构（极简图）

```text
src/            Julia 核心实现（models/relaxtime/simulation/utils）
scripts/        可执行脚本入口（models/pnjl/relaxtime/server 为稳定入口）
tests/          unit/integration/regression/validation 分层测试
docs/           api/architecture/decisions/guides/reference/analysis/dev 文档体系
config/         模型与物理配置（TOML）
data/outputs/   默认运行产物目录
web/            前端框架与静态资源
```

架构与原理请看 `docs/architecture/` 与 `docs/reference/`；README 只保留可执行索引。

## 7) 贡献与治理入口

- 贡献指南：`.github/CONTRIBUTING.md`
- 行为准则：`.github/CODE_OF_CONDUCT.md`
- 安全策略：`.github/SECURITY.md`
- 文档治理：`scripts/dev/check_docs_consistency.jl`、`scripts/dev/check_sop_governance.jl` 与 `scripts/dev/check_script_entrypoints.jl`

协作原则：README 保持“入口与边界”，深内容以 `docs/` 为准。
