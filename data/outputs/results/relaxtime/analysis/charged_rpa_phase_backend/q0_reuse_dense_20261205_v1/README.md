# q0 复用优化分支：dense freezeout 十能点复算交付

本目录由 `optimize/dense-freezeout-q0-reference-reuse`（原提交 `2b9729d`，已并入 `main`：
`fc2a4f55` / `f57a1dea` / `70d41402`）在本地 Julia 1.12.5 上重跑
`scripts/analysis/relaxtime/audit_causal_gbu_dense_freezeout.jl` 得到的诊断结果。
它**不是** production 基线：`production_authorized` 全列为 `false`，与既有 v3 目录的治理口径一致。

- 背景：`FixedMuBConservedCharges`，quark-only BQS，`rhoQ/rhoB=0.4`，`rhoS=0`
- 设置：`mesh=512, ne=128, nw=4800, nq=24, lower=1e-5, upper=56.0, thermal=24.0`
- 路线：`direct_finite_q`（原样，未改）与 `q0_lambda_reference`（改为调用 `E.reference_density`）
- 能点：3.0, 5.0, 7.7, 11.5, 19.6, 27.0, 39.0, 62.4, 130.0, 200.0 GeV
- 结果：40 组密度评估全部 `passed=true`，`failures.csv` 为空

## 1. 数值等价性（优化是否改变了物理）

三条独立证据，全部支持“只改执行路径、不改数值”：

1. 既有单元测试 `tests/unit/relaxtime/test_causal_gbu_dense_execution.jl`：13/13 `isequal` 通过，
   覆盖 4 个通道 × 3 个 q 点的逐壳层比较，以及完整密度比较；本地耗时 14.9 s。
2. production mesh 定点诊断（`pi_plus`，q = 0, 0.7, 3.0, 10.0）：适配器的 `threshold`、`landau`
   与 `bubble_at` 存储值逐位相同，`bound`/`unitary`/`landau`/`shell_inv_fm2` 相对差为 `0.0`。
3. production mesh 完整密度（`pi_plus`、`K_plus`）：`E.reference_density` 与
   `R.density(...; reference=true)` 的 `isequal` 为 `true`，`reference_reldiff = 0.0`。

因此 `q0_lambda_reference` 的加速不引入任何数值漂移；慢路径仍保留为测试 oracle。

## 2. 与旧 v3 目录的差异（为什么不能做位级比较）

对照 `../fig4_like_freezeout_ratio_dense_20260905_v3`：

| 路线 | 相对差范围 |
| --- | --- |
| `direct_finite_q` | 8e-16 … 3e-11 |
| `q0_lambda_reference` | 9e-12 … 1.1e-9 |

差异来源已定位为**背景求解路径**，不是复用适配器：同一 19.6 GeV 点上，本次与 v3 的背景解
在 `mu_s` 上相对差 2.9e-10、`Phi` 上 1.6e-11（`K12`/`K45` 仅 3.5e-14/7.2e-14）。
reference 路线通过阈值相位极限与 q=0 束缚态占据数放大这些差异，故表现出 1e-10 量级；
direct 路线由体相位积分主导，只反映 1e-14 量级的浮点噪声。

结论：v3 与本目录只应做物理量级比较（差异 ≪ 1e-9），不可做逐位断言。

## 3. 十能点结果

见 `ratio_comparison.csv`（每能点一行，含四个比值与四条 gate 标志）与 `densities.csv`
（每能点 4 通道 × 2 路线）。摘录：

| √s (GeV) | direct K⁺/π⁺ | ref K⁺/π⁺ | direct K⁻/π⁻ | ref K⁻/π⁻ |
| --- | --- | --- | --- | --- |
| 3.0 | 0.5058844752453058 | 0.2731273843749839 | 0.011258175481767007 | 0.006033893570145692 |
| 7.7 | 0.5438791518986152 | 0.4154218153592438 | 0.14099818009898427 | 0.10565558092097734 |
| 19.6 | 0.4737228827760394 | 0.3874937468182664 | 0.23285381707523686 | 0.18758197950123284 |
| 200.0 | 0.36088312169641396 | 0.29892586726151066 | 0.33154026853725244 | 0.27403136474064005 |

## 4. 耗时证据

`route_cost_split.json`：隔离环境、production mesh、合成背景下的单次评估耗时。

| 通道 | direct_finite_q | 慢速 q0 reference | 快速 q0 reference | 加速比 |
| --- | --- | --- | --- | --- |
| pi_plus | 472.11 s（含首次编译） | 145.05 s | 25.43 s | 5.7× |
| K_plus | 193.79 s | 183.46 s | 35.27 s | 5.2× |

整轮扫描（10 能点）的墙钟：7.7 GeV 单进程独占 1208 s；其余 9 能点按 3 路并行分批，
每批 3 个能点耗时 27.9 / 31.1 / 30.7 min（并行争用下的墙钟，非单点耗时）。

`timings.csv` 是并行批次里逐次评估的耗时，**含 3 路争用**，只能用于同批次内路线间的相对比较；
其中 7.7 GeV 来自单进程单独运行，没有逐次记录，`pi_plus` 的 direct 行因缺少上一行时间戳而为空。

## 5. 判断与建议

- `q0_lambda_reference` 只占总时长约 10–15%；把它再快 5 倍，整轮最多省 8–12%。
- `direct_finite_q` 占 85–90%，是唯一的提速杠杆；但它属于积分内核，改它需要新的等价性论证。
- 建议：保留 q0 复用（已证明逐位等价）；在没有 profiling 证据前不要动 direct 有限-q 路径。

## 6. 复现

```powershell
git switch main   # 该优化已并入 main
julia --project=. tests/unit/relaxtime/test_causal_gbu_dense_execution.jl
$env:GBU_DENSE_ENERGIES="7.7"
$env:GBU_DENSE_OUTPUT="data/outputs/results/relaxtime/analysis/charged_rpa_phase_backend/<new_dir>"
julia --project=. scripts/analysis/relaxtime/audit_causal_gbu_dense_freezeout.jl
```

## 7. 文件

| 文件 | 内容 |
| --- | --- |
| `ratio_comparison.csv` | 10 能点 × 4 比值 + 4 条 gate 标志 |
| `densities.csv` | 10 能点 × 4 通道 × 2 路线的密度与 gate 状态 |
| `failures.csv` | 失败记录（本次为空，仅表头） |
| `timings.csv` | 并行批次内逐次评估耗时（含争用） |
| `route_cost_split.json` | 隔离环境下的路线成本与等价性检查 |
| `manifest.json` | 机器可读元数据 |
| `shells/<energy>_<route>.csv` | 每能点每路线的逐壳层 gate 审计行（20 个文件） |
| `decomposition/` | 有限-q 与 q=0 参考路线的偏差归因（见下节；5 个表、摘要 JSON 和 [5 张配图](../../../../../figures/relaxtime/analysis/charged_rpa_phase_backend/q0_reuse_dense_20261205_v1/decomposition/)） |
| `mott_line/` | 有限-q 束缚态极点逼近阈值的核验（见第 9 节；扫描表、拟合和 [2 张配图](../../../../../figures/relaxtime/analysis/charged_rpa_phase_backend/q0_reuse_dense_20261205_v1/mott_line/)） |


## 8. 偏差归因：有限-q vs q=0 参考路线

见 `decomposition/README.md`。基于 20 个 shell 文件做的恒等式级分解（密度重建误差 6.5e-13）：

- **谱函数分量**：Δρ 的 97.6–99.96% 来自 `bound` 项；`unitary` 占 0.045–2.4%；`landau` ≤7e-6。
- **动量**：相对亏损随 q 单调加深（q≈3 处接近 −100%），但 q² 测度把权重放在 1–4 fm⁻¹（低能偏 1–2，高能展宽到 2–8）。
- **机制**：参考路线把 q=0 极点按 `hypot` 推到全部 24 个 q 节点；有限-q bubble 自己解极点，极点上升更快，且**在最后一个有根节点之上不再有正常能隙内的根**（π 3.2355 fm⁻¹，11/24；K 3.7438 fm⁻¹，12/24——这是离散节点夹逼上界，不是 q_Mott）。
- **能量**：低能（3–5 GeV）由低温指数放大 Δω/T（q≈3.2 处 ≈4）主导，密度亏损 97%；高能平台 ≈21% 同时包含高-q 根的消失与剩余根的色散差异（“无根节点”占参考密度 π 20.2%、K 24.2%，是重要诊断量但不能单独解释平台）。
- **通道**：四通道模式一致；π 始终比 K 压得更狠（3 GeV：97.1% vs 94.5%），故 K/π 系统性升高；密度掉 9.6–34 倍而比值只变 20–85%，抵消很强。


## 9. Mott 线核验：极点是否真的并入连续谱

见 `mott_line/README.md`。用生产网格细扫 q 并二分交叉点（整轮 639.6 s）：

| 通道 | q_cross (200 GeV) | q_cross (19.6 GeV) |
| --- | --- | --- |
| π⁺ | 3.43730–3.43750 | 3.50059–3.50078 |
| K⁺ | 3.74473–3.74492 | 3.79141–3.79160 |

- Δ_th(q) = ω_th − ω_pole 单调趋零：交叉前最后一个有根节点处仅 2e-4（π, 200 GeV）…3.1e-3（K, 19.6 GeV）。
- 根消失时正常能隙仍在张开（宽度 1.46–1.52 fm⁻¹），不是能隙关闭。
- 交叉处阈值相位/π 由 1.0000 降到 ~1e-7，即降 π，与束缚态并入连续谱的 Levinson 计数一致；两侧 gap 审计均 `passed=true`。
- 经验拟合要按窗口读：0.05–1 fm⁻¹ 区间 Δ_th ≈ C·(q_cross − q)^2（有效指数 2.06–2.08，log-RMS ≤0.03）；
  但 < 0.02 fm⁻¹ 区间曲线摊平（1e-3 处仍有 ~3e-6，比二次外推大 25 倍，有效指数 0.76–0.88），
  所以 **p≈2 不是已经确立的临界标度律**，摊平成因（求根分辨极限 vs 有限小间距消失）未判定。
- K/π 阈值几何：同一背景下 ω_th(K)−ω_th(π) = 0.43–0.76 fm⁻¹，而 ω_pole(K)−ω_pole(π) = 0.42–0.71 fm⁻¹，
  几乎完全抵消，残差仅 0.010–0.049 fm⁻¹（分解恒等式残差 1.8e-15）——q_cross 的通道差异来自这个残余间距，
  不是阈值几何本身。
- 离散 24 点网格曾遮蔽的能点依赖现已量化：π 3.437→3.501、K 3.745→3.792 fm⁻¹。
- 仍为条件性：只扫 2 个能点 × 2 通道；幂次为有限区间拟合；未检查极点留数/谱权重的连续演化。
