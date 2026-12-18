# 图 3：正电荷比值的网格峰与两项对数变化率（v2）

2026-12-14，作者确认在 (b) 右上合并两项图例，斜率分母直接写 $\Delta\ln\sqrt{s_{NN}}$。下排纵轴写 $R_+/R_+(7.7\,\mathrm{GeV})$。与 [v1](../q0_charge_peak_20261214_v1_analysis/FIGURE.md) 相比，仅符号与图例位置变化，坐标、线型、颜色、标记和原始表均未改。沿用 `q0_lambda_reference` 诊断处方，未重算模型。

[矢量 PDF](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v2/fig.pdf) · [600 dpi PNG](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v2/fig.png) · [plot_meta.json](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v2/plot_meta.json) · [生成器](../../../../scripts/analysis/relaxtime/plot_q0_charge_peak_v2.py) · [专项测试](../../../../tests/scripts/python/test_q0_charge_peak_v2_plot.py)

## 物理量与取点

[同处方的双电荷比值](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/freezeout_ratios.csv)和[运行记录](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/run.json)与[热背景](../q0_thermal_background_20261214_v1_analysis/FIGURE.md)及[配对图](../q0_charge_pair_20261214_v2_analysis/FIGURE.md)一致。v2 复用 [v1 生成器](../../../../scripts/analysis/relaxtime/plot_q0_charge_peak.py)的输入检查、逐点提取和区间差分。取 6.27–12.32 GeV，Cleymans（左列）和 Andronic（右列）各 17 个连续、双电荷均有效的点。已知的 17.27 GeV 缺口不在该窗口内。

令 $R_\pm=K^\pm/\pi^\pm$，$G=\sqrt{R_+R_-}$，$F=\sqrt{R_+/R_-}$，则 $R_+=GF$。上排实线是 $a=\Delta\ln G/\Delta\ln\sqrt{s_{NN}}$，虚线是 $b=-\Delta\ln F/\Delta\ln\sqrt{s_{NN}}$。图例在 (b) 内，对 (a,b) 同时适用。分母表示相邻两点碰撞能量之比的自然对数，不是对带单位的单点量直接取对数。每条曲线取 16 个区间平均值，横坐标为各段两端能量的几何平均。折线只引导视线，不是连续导数、插值或拟合。

$a-b$ 为正时该段 $R_+$ 上升，为负时下降。下排两条路径分别用自己在 7.7 GeV 的比值归一化，水平点线为 1。竖虚线与峰标对齐于原始网格最大值，不是上排两条折线的交点估计。该分解是代数恒等关系，不代表因果机制已获独立验证。

| 冻结线 | 7.7 GeV 参考比值 | 网格峰位置 (GeV) | 归一化峰高 | 峰前 $a-b$ | 峰后 $a-b$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cleymans | 0.41539336 | 9.50 | 1.01058801 | +0.00406875 | −0.00779051 |
| Andronic | 0.38988076 | 9.25 | 1.01437636 | +0.01117364 | −0.00864621 |

保留原 [34 个顶点](../q0_charge_peak_20261214_v1_analysis/vertices.csv)及 [32 个区间](../q0_charge_peak_20261214_v1_analysis/intervals.csv)作为审计依据，不重复复制；旧列名 `E_GeV` 表示 $\sqrt{s_{NN}}$ 的 GeV 数值。生成器从原始配对表重新推导审计行，逐字节核对两表 SHA-256 后才可导出。

## 英文图注建议

Logarithmic slopes and sampled maxima of $R_+$ along the Cleymans (left) and Andronic (right) freeze-out paths. Panels (a,b) compare the growth of $G=\sqrt{R_+R_-}$ (solid) with the decrease of $F=\sqrt{R_+/R_-}$ (dashed). The shared key in (b) defines the slopes over adjacent energy intervals. Lines connect values at geometric midpoints only to guide the eye. Since $R_+=GF$, its interval log slope is the solid-line value minus the dashed-line value. Panels (c,d) show $R_+$ normalized separately to its value at 7.7 GeV on each path. Vertical dashed lines mark sampled maxima, not fitted crossings.

## 复建与验收

计算仓根目录运行。复建须具备完整的冻结输入及逐点记录，审图字节复现环境为 Python 3.13.2、Matplotlib 3.10.1、Times New Roman 与 Poppler。`--check-review` 在内存中校验审图 PNG 和不写时间戳的 PDF；正式导出按项目 SOP 从数据直接生成，不放大预览。复建输出需指定尚不存在的目录。

```powershell
python -B scripts/analysis/relaxtime/plot_q0_charge_peak_v2.py --check-review
python -B -m pytest -q -p no:cacheprovider tests/scripts/python/test_q0_charge_peak_v2_plot.py tests/scripts/python/test_q0_charge_peak_plot.py tests/scripts/python/test_q0_thermal_background_plot.py tests/scripts/python/test_q0_charge_pair_plot.py tests/scripts/python/test_q0_charge_pair_v2_plot.py
python -B scripts/plotting/validate_plot_artifact.py data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v2/plot_meta.json
python -B scripts/analysis/relaxtime/plot_q0_charge_peak_v2.py --out data/outputs/working/q0_charge_peak_v2_new_proof
```

- `figure_id=q0_charge_peak_balance`，六项直接输入的路径及 SHA-256 与 v1 完全一致。正式图件输出前后 HEAD 为 `371adc980a9e1b9ff889cd43f303f86eeed7a5bd`，`code_dirty=true`。正式 PDF 受仓库忽略规则影响，打包时须带实体文件。
- 22 项测试通过、无跳过，其中 v2 专项 4 项。14 个数据、参考线及标记对象逐一与 v1 比对。图件验证返回 `OK (artifact contract)`。PNG 4050 × 3300，PDF 单页，3 种字体均嵌入，无 Type 3 字体或栅格对象。正式 PDF 和审图 PDF 仅创建日期及其引起的 `startxref` 偏移不同；Poppler 按 600 dpi 渲染，两者全部 RGB 像素一致。
- `size_override_reason`：两列需容纳上下对齐的变化率和比值以及明确分母的分式图例。双栏 6.75 × 5.50 in；最小字形 2.252 mm，最细线 0.75 pt，最小峰标 2.046 mm，最低对比度 3.545:1。无标签裁切、图例压线或压标记。实际 PNG 及 PDF 灰度版已目检，实虚线和圆方峰标黑白可辨。建议按原生尺寸置入，不直接缩至单栏。

| 证据 | SHA-256 |
| --- | --- |
| 作者批准的 155 dpi `sqrt_sNN_shared.png` | `e94f50e80d370e8f9fbcade1430be1f0efb9154756ef29687319b5f9f0d2ee18` |
| 同名审图 PDF | `255c860eefda3cfdee8ae04a6403d49f139ecd31e2a3d71a5bfbb4693bb92e18` |
| 正式 PDF | `6761826b2048e02e994b8fece60a2c72de7389e6234d124ce2f6c366123204f6` |
| 正式 PNG | `383e729b0ee16011928a0dcfaded2ca8f2f66dcdc5d60d2e5ce90c1b5f8958e6` |
| 图件元数据 | `7b6d62d7014bf5bdaff6b96168888a4a7bd68c37b13e40d2160b230074b6f783` |
| v2 生成器 | `82e298ddb1b5ba802eebfa4e09635af3c3aff25329f3db31e0b9782b52f5e337` |
| 审计顶点表 | `0c9316ae6ca9c575a9881978316720191dd212ff781fa6c6044bcbadbbc907d6` |
| 审计区间表 | `947b044503e32b99d8476898cc64bacbccc9fcfa8189f76ee4928e951961bfc0` |
