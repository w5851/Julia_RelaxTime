# 正式 K⁺/π⁺ 数密度生产链溯源审计

- 审计日期：2026-12-07
- 性质：**只读审计**。未修改生产配置、未重建分支、未运行完整 freezeout scan。
- 对象：`data/outputs/results/relaxtime/meson_density/charged_gbu_infinite/freezeout_20260907_v2/`

## 0. 结论

1. 正式 K⁺/π⁺ 数据来自 charged GBU 的**有限 q 壳层积分**路线（每个 q 重算极化，频率积分从 ω=0 起），
   不是 `density_route` 扫描器，也不是 `run_charged_gbu_freezeout_comparison.jl`（后者硬编码
   `q0_lambda_reference` 且 `production_authorized=false`）。
2. 在 Julia 1.12.5 + 当前 `src/relaxtime/charged_gbu/` 内核下，**10 能量 × {K⁺, π⁺} 共 20 个通道点逐位复现**：
   `density`、`bound`、`landau`、`pair`、`q_relative`、`final_order` 的相对差全部为 `0.0`。
3. 低频（ω→0）行为测得 **δ ∝ ω¹**（拟合指数 1.0000），满足 `p > 2/3` 的有限性判据；
   生产 96 点 Gauss 与 4001 点对数替换积分一致到 ≤1e-6，不存在低频欠分辨。
4. 该结果**不具备正文图件资格**（`figure_mode=audit`、`publication_scope=supplement_or_internal_review`），
   2026-12-07 决定仅作内部展示用图。

## 1. 数据身份

| 项 | 值 |
|---|---|
| run 目录 | `freezeout_20260907_v2/` |
| `git_head` | `fa34a3975d858ca5c517f3490476178720f0d23e`（**当前 clone 不可达**） |
| `config_identity` | `81e960241d82fff3bedbce193e33894b043425c0e738668c33604b2ff84cab28` |
| `status` | `complete_research_curve_accepted` |
| `production_default` | `false` |
| `point_count` | 10 |
| `accepted_ratio_pairs` | 10 |
| `thermal_target` | `infinity` |
| `kernel_dependency` | `single_source_reviewed_analysis_modules_opt_in_adapter` |
| `q_tail_global_analytic_proof` | `false` |
| `source_hashes` | 419 条（`src` 226 / `config` 67 / `scripts` 126），逐文件复算**全部一致** |

`ratios.csv` 的 sha256 `f3855cbf…d416f` 与图侧 `plot_manifest.json` 的 `inputs[0].sha256` 逐字节一致；
`n_K⁺`、`n_π⁺`、比值三者同源于同一次计算（例如 7.7 GeV：1.176651e-3 / 2.164020e-3 = 0.543734）。

## 2. 生产调用链

```
scripts/relaxtime/run_charged_gbu_freezeout_scan.jl
  └─ Models.run_charged_gbu_freezeout_scan              (src/models/workflow_apps/ChargedGBUWorkflow.jl:222)
       └─ [历史] ChargedGBUResearchWorkflow             (当前 src 中已删除；仅存于 source_snapshot/)
            └─ scripts/analysis/relaxtime/causal_gbu_infinite_qgate.jl
                 └─ …_acceptance.jl → …_yield.jl:60     shell(p; nodes, upper, eta)
                      └─ cut_integral(p, 0., lower, T)  Landau 窗 [0, lower]
                      └─ Σ_q 1/(e^{root/T}−1)           gap 内极点（bound）
                      └─ cut_integral(p, threshold, upper, T) − n/(e^{threshold/T}−1)
```

今天的同一位置：`…_yield.jl:19` 已退化为一行委托 → `src/relaxtime/charged_gbu/PhaseYield.jl:97`，
与历史实现逐行同构（仅多 `formulation` 开关，默认 `:gbu`）。

关键结构（全部为代码事实）：

- `lower = max(0, landau − shift)`，`threshold = threshold_raw − shift`（`PhaseYield.jl:102`）
- `gap_roots` 在 `(−U, −d)` 与 `(d, U)` 内搜极点，`d = landau`、`U = threshold`（`:57-61`）
- `cut_phase` 用 `−angle(1 − 4·coupling·Π)`，`η=0`（`:64-68`、`RetardedProfile.jl:151`）

## 3. 三条密度路线（不是两条）

`density_route` 只存在于诊断扫描器（`run_charged_gbu_contour_scan.jl:31`），生产入口没有这个开关。

| 维度 | 生产（本数据） | 扫描器 `direct_finite_q` | 扫描器/对比 `q0_lambda_reference` |
|---|---|---|---|
| 每 q 重算极化 | 是 | 是 | 否（q=0 相位提升，`λ₀=√(λ²−q²)`） |
| 频率下限 | **0**（`PhaseYield.jl:121`） | 0 | `1e-5`（`charged_gbu_q0_reference.jl:117`） |
| 授权 | run/manifest `production_default`（本 run 为 `false`） | 无 | `production_authorized=false` |

各向同性辅助函数里的 `ω_min = 0.05`（`MesonDensity.jl:52`）**不属于** charged 线任何一处。

## 4. 分量分解（V1，全部 40 个能量×通道点）

| 项 | 范围 |
|---|---|
| `landau` / 密度 | **0.0000% – 0.0078%** |
| `bound` / 密度 | 102.4% – 150.1% |
| `pair` / 密度 | −2.4% – −50.1% |
| bound/pair 抵消因子 | 1.02（3 GeV）→ **1.50（200 GeV）** |
| q 尾占比 | 1e-16 – 1e-33 |

7.7 GeV：K⁺ `134.10% / 0.0000% / −34.10%`；π⁺ `123.18% / 0.0003% / −23.18%`。
π⁺≡π⁻、K⁺≡K⁻ 的分解结构逐点相同。

`landau` 并非被静默关闭：窗口下界 `lower = max(0, hypot(q,|m_i−m_j|) − (μ_i−μ_j))`
在 K⁺ 于 q→0 时仍有 0.4985 fm⁻¹、π⁺ 为 `q+0.0469`，窗口非空；量小是因为相移在窗口内小。

### 抵消的误差预算

最终密度是 `bound − pair` 的差，抵消因子从 1.02（3 GeV）升到 **1.50（200 GeV）**，
即任何分量相对误差传到密度时最多放大 1.5 倍。V2 复算记录的 `local_gate` 实测值：

| 指标 | 实测 | 容差 |
|---|---|---|
| `raw_error` | 2.5–2.9e-7 | 1e-6 |
| `radial_error` | ~1e-15 | 1e-6 |
| `eta_relative` | 3e-6 – 1.2e-5 | 1e-2 |
| `inner_relative` | 1e-9 – 1.4e-7 | 5e-3 |

即使乘 1.5 倍抵消放大，仍留 3–4 个数量级余量。
**限制**：以上是 `local_gate` 在 q=1.4 fm⁻¹ 单点上的实测值，**不能**推广成全 q 的误差上界（见 R6）。

## 5. 逐点复现（V2）

环境：Julia 1.12.5；`Manifest.toml` 的 `julia_version = "1.12.5"`；`Project.toml` compat `julia = "1.10"`。

方法：绕开 gap solve，直接用 `energy_*/background.json` 的冻结背景 + 本 run 的 config 调
`ChargedGBUWorkflow.channel_density`。

结果：**20/20 accepted，10 个能量 × {K⁺, π⁺} 的全部量逐位相同**（见 `tables/validation.json`），
`final_order` 全部 16/16。即历史 analysis 模块与当前 `src` 内核在数值上完全等价。

代价实测：总 CPU 22 003 s；4 线程墙钟约 100 min（有效并行 2.82 core）；
单通道 654 s（19.6 GeV K⁺）– 2249 s（27.0 GeV K⁺）。

V2 过程中发现并修复了 `numerics.q_tail_edges_inv_fm` 的元素类型缺陷
（JSON 回读得到 `Int64`，`gauleg` 只接受 `Float64`），修复见 commit `cffd8c8d`。

## 6. 低频渐近（V3）

取真实 q 节点，在窗口 `[0, lower]` 内测 δ(ω)：

| 案例 | T (fm⁻¹) | shift | 窗口下界 | δ/ω | 拟合 p | landau/该行密度 | 生产 vs 参考 |
|---|---:|---:|---:|---:|---:|---:|---|
| 3.0 K⁺ q=0.0207 | 0.4052 | 0.7491 | 0.1734 | 4.2136e-6 | 1.0000 | 1.44e-18 | 1.000 |
| 7.7 K⁺ q=0.0205 | 0.7075 | 0.4313 | 0.4988 | 4.5603e-4 | 1.0000 | 2.17e-10 | 1.000 |
| 200.0 K⁺ q=0.0199 | 0.8409 | 0.0315 | 0.9206 | 1.1724e-21 | 1.0000（噪声） | 4.25e-7 | 1.000 |
| 7.7 π⁺ q=0.0190 | 0.7075 | −0.0468 | 0.0659 | 恒 0 | — | 2.72e-12 | 1.000 |

- δ/ω 在四个数量级上稳定到 4–5 位有效数字 ⇒ 被积函数 `∝ ω¹`，判据 `p > 2/3` 满足。
- 生产 96 点 Gauss 与 4001 点对数替换积分（`ω = e^u`，`du` 吸收 `1/ω²`）比值 1.000 ⇒ 无欠分辨。
- 200 GeV 的 `p=1.0000` 落在浮点噪声上（δ ~1e-29），该点**不能**作为"测到线性"的证据。

逐项记录（拟合区间、25 点采样、拟合斜率与对数残差 RMS、两种积分的具体数值与相对差、
信号有效性判据）见 [`tables/low_frequency.json`](tables/low_frequency.json)。要点：

| 案例 | 拟合区间 (fm⁻¹) | 斜率 | RMS(log) | 生产 vs 参考 | 信号有效 |
|---|---|---:|---:|---:|---|
| 3.0 K⁺ | 1e-8 – 7.5e-6 | 1.0000 | 6.4e-9 | 9.8e-16 | 是 |
| 7.7 K⁺ | 1e-8 – 3.9e-5 | 1.0000 | 9.6e-9 | 8.7e-7 | 是 |
| 200.0 K⁺ | 1e-8 – 7.2e-5 | 1.0000 | 5.9e-10 | 2.2e-7 | **否**（δ 低于 ~50 eps） |
| 7.7 π⁺ | — | — | — | 3.1e-8 | **否**（窗口内 δ ≡ 0） |

**适用范围**：本结论是"代表性非零相移案例的数值验证"，只覆盖 3.0 与 7.7 GeV 的 K⁺ 各一个 q 节点，
**不**构成对所有能量、通道与 q 区域的独立验证。

## 7. 生产 gate 清单

`ChargedGBUWorkflow.channel_density`（`:137-176`）实际执行：

| # | Gate | 位置 | 容差 |
|---|---|---|---|
| G1 | 背景平衡残差 | `:81` | `background_residual = 1e-7` |
| G2 | 核绝对误差（3 个复 z 点） | `:110,118` | `kernel_absolute_inv_fm2 = 1e-6` |
| G3 | 径向极化一致性 | `:111` | 同上 |
| G4 | 围道审计（nodes=32 / 64, radius=30, indent=3e-6） | `:112` | 两者均须通过 |
| G5 | η→0 单调收敛（η∈{1e-3,3e-4,1e-4}×lower∈{1e-3,3e-3}） | `:113-116` | `eta_relative = 1e-2` |
| G6 | 内层分辨率 `|shell(192)−shell(96)|` | `:117` | `inner_relative = 5e-3` |
| G7 | Mott 分割收敛 | `:140` | 失败抛错 |
| G8 | 每 q 拓扑（bulk 带） | `:150` | 失败抛错 |
| G9 | q 带收敛 | `:124-135` | `q_relative = 5e-3` |
| G10 | 分量收敛 | `:127` | `component_relative = 1e-2` |
| G11 | 尾部占比 | `:128` | `tail_fraction = 1e-6` |
| G12 | ω 尾部占比 | `:130` | `tail_fraction = 1e-6` |
| G13 | 尾部单调递减 | `:129` | 布尔 |
| G14 | 比值可接受（有限、非负、分母>0） | `:178-182` | — |

已知覆盖边界：

- G2–G6 的 `scope` 自陈为 `q1.4_representative_per_channel`，只在 q=1.4 fm⁻¹ 一个代表点上做。
- `q_tail_global_analytic_proof = false`：q 尾只有数值带收敛，无解析上界；历史上唯一相关的
  解析界工具 `phase_band_bound` 已在重构中删除。
- `gate_scope="finite_shell_output_only;full_production_gates_omitted"` **仅**由诊断扫描器
  `run_charged_gbu_contour_scan.jl:190` 写入，与本生产链无关。

## 8. 风险状态

| 编号 | 风险 | 状态 | 依据 |
|---|---|---|---|
| R1 | 历史 commit 不可达 + 环境未归档（`source_snapshot/` 无 `Project.toml`/`Manifest.toml`，run.json 无 Julia 版本） | **文档缺口**（数值不再有风险） | 20 点逐位复现 |
| R2/R7 | 图件 audit/supplement 级 | **关闭**：2026-12-07 定为内部展示用图 | 图侧 manifest |
| R3 | kernel 重构（analysis → `src`） | **关闭** | 20 点逐位复现 + 静态 diff |
| R4 | 低频 `p>2/3` 无 gate | **已验证（代表性案例）** | V3 测得 p=1.0000，仅 3.0/7.7 GeV 的 K⁺ 有有效信号 |
| R5 | q 尾无解析界 | 数值关闭，方法学保留 | tail_fraction ≤1e-16 |
| R6 | `local_gate` 仅代表点 | 未处理 | 代码事实 |
| R8 | `build_spectral_bubble` / 默认 freezeout profile 未比对 | 部分关闭（2/4 通道经复现间接验证） | V2 |

## 9. 复现方法

```julia
include("src/models/Models.jl")
using .Models, JSON3
const W = Models.ChargedGBUWorkflow
cfg = <本 run 的 config；若从 run.json 读入，须把 q_tail_edges_inv_fm 归一为 Float64>
bg  = W.restore_background(JSON3.read(read(joinpath(dir, "background.json"), String)))
res = W.channel_density(bg, :K_plus, cfg, s -> nothing)   # :K_plus / :pi_plus
```

全套 20 点约 6 CPU 小时；建议 4 线程并行（实测约 100 分钟）。

## 10. 未验证边界

- 未验证 `K_minus` / `pi_minus` 的逐点复现（正式观测量是 K⁺/π⁺，故未纳入）。
- V3 只覆盖 3.0 / 7.7 / 200 GeV 的 K⁺ 和 7.7 GeV 的 π⁺ 各一个 q 节点；其中仅 3.0/7.7 GeV K⁺ 的相移信号有效。
- `build_spectral_bubble`（`CausalSpectralBubble.jl`）未与快照逐行比对。
- `freezeout_profile="default"` 的解析位置未追到具体代码行。
- 历史 Julia 版本未记录；本审计使用 1.12.5。
- 200 GeV 的 δ/ω 低于谱表示分辨率，p 的测量在该点无效。
- 恢复的复算只走 `channel_density`（冻结背景），不重解背景、不重跑完整 freezeout scan。


