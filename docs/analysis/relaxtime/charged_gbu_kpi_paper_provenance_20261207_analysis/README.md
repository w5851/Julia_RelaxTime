# 论文 K⁺/π⁺ 冻结线数据的溯源审计（Phase 1）

- 审计日期：2026-12-07
- 性质：**只读**。未修改论文、未修改计算仓生产配置、未运行任何 scan。
- 范围：论文 `My_Paper/pnjl_meson_mott_xi`（分支 `main`，tip `bf550f5`）与计算仓 `D:\Desktop\Julia_RelaxTime`（`main`，tip `297ac78d`）。
- 目标：建立"论文图表 → 原始数据 → 生产入口 → 计算路线 → 与本仓审计数据关系"的对应关系。

## 0. 结论

1. **论文的曲线与数值全部可追溯。** 7.7 GeV 的 0.4154 / 0.3899、两条路径的采样峰 0.4198 @ 9.5 GeV 与 0.3955 @ 9.25 GeV，都能从
   `freezeout_defaults_20261017_fine/freezeout_ratios.csv` 逐点复算，无一处对不上。
2. **论文用的是 q=0 参考映射路线，不是本仓已审计的有限 q 路线。** 两条路线在 7.7 GeV 使用**完全相同的 PNJL 背景**
   （`T_MeV = 139.61211954370506`、`muB_MeV = 421.6498501015441`），比值却分别是 **0.4154** 与 **0.5437**，相差 31%。
   因此本仓 V1–V3 的结论**不能**直接搬进论文。
3. **表 1（bound vs GBU）可追溯**，但不是一条独立的 run，而是从冻结 shell 归档重建的分项求和：
   `freezeout_defaults_20261017_raw.zip`（sha256 `9955ac30…`）+ `rebuild_density_components.py`，
   重建与冻结版逐字节一致，最大密度差 `2.78e-17`。
4. **论文图 1 的登记状态与使用状态曾不一致**：计算侧的图 manifest 原写
   `figure_mode="audit"`、`manuscript_eligible=false`、`current_publication_layer=false`，
   而论文把它当作正文图使用。**2026-12-08 已由作者授权晋升**，两个布尔置为 `true`
   （见 §4 第 1 条），`figure_mode` 仍为 `audit`。
5. 产出这些数据的 run 自身声明 `production_authorized=false`、`diagnostic_only=true`，
   `gate_scope="q0 reference geometry and shell finiteness; full finite-q production gates not applicable"`。

## 1. 论文对象 → 原始数据 → 生产入口

| 论文对象 | 原始数据 | 生产入口 | 计算路线 | 与本仓审计数据一致？ |
|---|---|---|---|---|
| 图 1 两条原始冻结曲线（`freezeout_defaults_20261108.pdf`） | `data/outputs/results/relaxtime/meson_density/freezeout_defaults_20261017_fine/freezeout_ratios.csv`（sha256 `d309b78c…`，100 行） | `scripts/analysis/relaxtime/run_charged_gbu_freezeout_comparison.jl`（`ROUTE="q0_lambda_reference"` 硬编码，`:22`），commit `698feaf8` | **q=0 相位参考映射**（`λ=ω+μ₁−μ₂`，`λ₀=√(λ²−q²)`） | **否**：路线不同，7.7 GeV 0.4154 vs 0.5437 |
| 表 1 bound / GBU 峰值 | `freezeout_review_20261022/freezeout_defaults_20261017_raw.zip`（sha256 `9955ac30…`，100 个状态） | 论文仓 `My_Paper/review_revision_2026-11-17/rebuild_density_components.py`（由 `draw_peak.py` 调用） | 同一 q0 路线的 shell 分项求和，去掉连续谱项 | 否（同上），但**表内自洽** |
| 7.7 GeV 比值 0.4154 / 0.3899 | 同上 CSV 的 `sqrt_s_NN_GeV=7.7` 两行 | 同上 | q0 参考 | 否 |
| 峰值 0.4198 @ 9.5 / 0.3955 @ 9.25 | 同上 CSV 的逐点最大值 | 同上 | q0 参考 | 否 |
| 两族包络图（`freezeout_polynomial_/andronic_envelope_20261108.pdf`） | 各自的 `parameter_exploration` / `q0_reference_diagnostic` run | 同一矢量交付包 | §见 manifest | 否（参数探索，不是正式比值） |
| 本仓已审计正式结果（`charged_gbu_infinite/freezeout_20260907_v2`） | `ratios.csv`（sha256 `f3855cbf…`） | `Models.run_charged_gbu_freezeout_scan` | **有限 q**（每 q 重算极化） | 是（20/20 逐位复现），但与论文不同路线 |

图件对应关系已由论文仓自己的 `My_Paper/figures_provenance.tsv` 记录，本轮独立复核：
`freezeout_defaults_20261108.pdf` 的 sha256 = `e40d3c30…`，与计算仓
`data/outputs/figures/relaxtime/meson_density/freezeout_experiment_20261108_vector/kplus_piplus_freezeout_defaults.pdf`
**逐字节相同**。

## 2. 两条路线在同一个物理点上的差别

7.7 GeV（Cleymans 路径）上，两个 run 的 PNJL 背景完全相同：

| 量 | 论文路线（q0 参考） | 审计路线（有限 q） |
|---|---|---|
| `T` | 139.61211954370506 MeV | 139.61211954370506 MeV |
| `muB` | 421.6498501015441 MeV | 421.6498501015441 MeV |
| 每 q 是否重算极化 | **否**（用 q=0 响应做 λ 提升） | **是** |
| 频率积分下限 | `1e-5 fm⁻¹`（`finite_window`） | **0** |
| `K⁺/π⁺` | **0.41539335661986543** | **0.5437338** |
| 差值 | — | **+30.9%** |

**这 31% 完全来自密度路线的定义差别**（坐标提升 vs 每 q 重算），不是背景、参数或实验数据不同。
另有分辨率差别（论文 `mesh=256, q_nodes=32, omega_nodes=128`；审计 `mesh=512, q_nodes=[8,16,32]` 带收敛判据），
论文自己记录的 standard/refined 变化只有 0.0141% / 0.0158%（`density_method.tex:99-100`），
所以分辨率不是这 31% 的来源。

## 3. 论文声明的边界与数据事实的核对

| 论文声明 | 数据/代码事实 | 判定 |
|---|---|---|
| "This is a timelike extrapolation, not a direct finite-q retarded-loop calculation."（`density_method.tex:68`） | 代码 `coordinate_contract` 明写 λ 提升；`phase=0` for `λ<q` | **一致**，表述准确 |
| "The phase ... is zero outside that region by this prescription."（`:66`） | 同上 | **一致**；未声称物理 spacelike 划分 |
| "The Bose weight uses the external ω without an additional subtraction of μ_M."（`:52`） | `bose_frequency: "external omega"` | **一致** |
| "Some extrapolated shells have a nonzero static imaginary response; these are recorded"（`:72`） | 端点告警点：Cleymans **33/50**、Andronic **28/50**；`warning_policy` 保留诊断、失败点置 NaN | **一致**，数量可查 |
| "48 and 50 energy points per path"（`:98`） | standard run 各 **48** 点（已核对 `_standard` 的 CSV），refined run 各 **50** 点（Cleymans 50 有效，Andronic 49 有效 + 1 失败） | **已修正**：PR #2 改为 "standard scans contain 48 energy points per path, while the refined scans contain 50" |
| "The ratio is therefore undefined at that point"（`:102`） | `status=gate_failed` 1 行，与 `only_missing` 记录一致 | **一致** |
| 表 1 峰值不变、降幅 1.06% / 1.01% | `evidence_check.json`：−1.0582% / −1.0075% | **一致** |

## 4. 需要决策的三件事

1. **图 1 的登记状态：已处理（2026-12-08）。** 原状态 `figure_mode=audit` + `manuscript_eligible=false`
   与论文按正文图使用相互矛盾。作者在 2026-12-08 审阅后明确授权该图进入正文，据此按仓库既有先例
   （commit `ab298c0d`，只翻转两个布尔）把 `shared.manuscript_eligible` 与
   `shared.current_publication_layer` 置为 `true`；`figure_mode` 仍为 `audit`，
   `validate_plot_artifact.py` 仍返回 OK。晋升不改变数值、样式或 `production_authorized=false` 的事实。
2. **路线选择**。保留 q0 参考路线（论文现状）还是切到有限 q（本仓已审计）。切换不是换一张表：
   需要重跑 50 点 × 2 条路径 + 分项分解 + 收敛判据 + 重画图，并且 0.4154→0.5437 这样的量级变化会改写
   "绝对值被高估" 的表述方向（0.54 相对实验 0.22 高估更多）。
3. **`λ<q` 的措辞**。当前文本已限定为"该处方下为零"，未僭称物理运动学划分，符合 GPT 的 Phase 3 要求；
   若后续加强表述，应保持"参考映射的定义域"这一措辞。

## 5. 未覆盖

- 未审计论文第三章（介子分压）与输运章节。
- 未核对 `freezeout_polynomial_/andronic_envelope` 两图的参数探索细节（只确认其 source run 与状态）。
- 未验证论文引用的实验数据表（`data/inputs/meson_freezeout_experiment_20261107/experimental_ratios.csv`，
  sha256 `d8866a6a…`）与文献的一致性——该表另有 `README.md` 记录来源。
- 未重跑任何计算。

## 6. 复核命令

```powershell
cd D:\Desktop\Julia_RelaxTime
$d="data\outputs\results\relaxtime\meson_density\freezeout_defaults_20261017_fine"
(Get-Content "$d\run.json" -Raw|ConvertFrom-Json).density_route          # q0_lambda_reference
Import-Csv "$d\freezeout_ratios.csv" | Where-Object { [double]$_.sqrt_s_NN_GeV -eq 7.7 } |
  Select-Object profile_name,T_MeV,muB_MeV,Kplus_over_pi_plus                # 0.4154 / 0.3899
Get-FileHash "data\outputs\figures\relaxtime\meson_density\freezeout_experiment_20261108_vector\kplus_piplus_freezeout_defaults.pdf" -Algorithm SHA256
Get-FileHash "data\outputs\results\relaxtime\meson_density\freezeout_review_20261022\freezeout_defaults_20261017_raw.zip" -Algorithm SHA256
```
