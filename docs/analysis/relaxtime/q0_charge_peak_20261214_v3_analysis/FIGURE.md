# 图 3：正电荷比值的区间平均对数斜率与采样峰（v3）

[矢量 PDF](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v3/fig.pdf) · [600 dpi PNG](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v3/fig.png) · [plot_meta.json](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v3/plot_meta.json) · [生成器](../../../../scripts/analysis/relaxtime/plot_q0_charge_peak_v3.py) · [专项测试](../../../../tests/scripts/python/test_q0_charge_peak_v3_plot.py)

本版只把 [v2](../q0_charge_peak_20261214_v2_analysis/FIGURE.md) 左上纵轴改为两行 **Interval-averaged / logarithmic slope**，直接提示上排画的是相邻区间的平均对数斜率，不是连续导数。分式共图例、颜色、线型、标记、线条、坐标、范围及数据皆未改。图件编号 q0_charge_peak_balance，处方 q0_lambda_reference，属诊断用的有限频窗结果。v1/v2 原件保留。

## 数据来源和定义

使用原版 [配对密度比值表](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/freezeout_ratios.csv)，其参考设置为下限 $10^{-5}\,\mathrm{fm}^{-1}$、各积分分段 128 个频率节点、32 个动量节点。与 [热背景](../q0_thermal_background_20261214_v1_analysis/FIGURE.md) 及 [双电荷比值图](../q0_charge_pair_20261214_v2_analysis/FIGURE.md) 同源。元数据锁定两套结果（freezeout_defaults_20261017_fine、q0_charge_pair_20261214_v1）各自的 freezeout_ratios.csv、run.json、manifest.json。其余频窗与节点数对照仅用于稳定性核查，不替换图中数据。

设 $R_\pm=n_{K^\pm}/n_{\pi^\pm}$、$G=\sqrt{R_+R_-}$、$F=\sqrt{R_+/R_-}$。取 6.27 至 12.32 GeV 两条路径各 17 个原始双电荷有效点，无重采样。Andronic 17.27 GeV 的双 K 缺口在图外；未跨缺口求差。[34 个顶点](../q0_charge_peak_20261214_v1_analysis/vertices.csv) 与 [32 个区间](../q0_charge_peak_20261214_v1_analysis/intervals.csv) 的旧列名 E 指 $\sqrt{s_{NN}}$ 的 GeV 数值。生成器按原输入重构，两份 CSV 的 SHA-256 均须逐字节匹配。

- 左列 Cleymans，右列 Andronic。(a,b) 共用 (b) 内的图例：绿色实线 $a=\Delta\ln G/\Delta\ln\sqrt{s_{NN}}$，紫色虚线 $b=-\Delta\ln F/\Delta\ln\sqrt{s_{NN}}$。分母取两端能量比的自然对数。每个斜率放在该区间两端能量的几何平均处，折线仅导眼。
- 由恒等式 $R_\pm=GF^{\pm1}$，两比值的区间对数斜率分别为 $a-b$、$a+b$。$a-b$ 由正转负，表示这一采样点高于左右邻点；不能用连线交点定位连续极大值。
- (c,d) 各自除以该路径在 7.7 GeV 的 $R_+$，水平点线为 1。蓝色圆点、橙色方点和灰竖虚线标示原始网格峰位。

| 路径 | 7.7 GeV 的 $R_+$ | 采样峰 (GeV) | 归一化峰高 | 左侧 $a-b$ | 右侧 $a-b$ |
|---|---:|---:|---:|---:|---:|
| Cleymans | 0.41539336 | 9.50 | 1.01058801 | +0.00406875 | −0.00779051 |
| Andronic | 0.38988076 | 9.25 | 1.01437636 | +0.01117364 | −0.00864621 |

## Suggested caption

Interval-averaged logarithmic slopes and sampled maxima of $R_+$ on the Cleymans (left) and Andronic (right) freezeout paths. Panels (a,b) compare the growth of $G$ (solid) and the decrease of $F$ (dashed), as defined in the shared key in (b). Slopes are evaluated over adjacent energy intervals and plotted at their geometric midpoints. The lines guide the eye. Panels (c,d) show $R_+$ normalized to its value at 7.7 GeV on the corresponding path. Vertical dashed lines mark the sampled maxima, not fitted peak positions.

## 产物验收、边界和复现

按[制图 SOP](../../../guides/sop/workflows/figure_production.md) 保留 6.75 × 5.50 英寸双栏版式，以保证上下两排和分式图例的印刷字高。4050 × 3300 像素，最小大写字/数字高度 2.252 mm，最小线宽 0.75 pt，最小峰标 2.046 mm，最低对比度 3.545。单页 PDF 内嵌 3 个字体，无 Type 3、无栅格图层。无文字裁切、文字或图例遮挡。灰度复核可凭实线/虚线及圆点/方点辨别曲线，两行标题未被裁切。

相对二审核准图，PNG 及 PDF 经 600 dpi 渲染逐像素一致。相对 v2，像素变化仅在左上纵轴，PNG 边界框 (111,373,319,1151)，PDF 边界框 (107,372,320,1149)，以左上为原点。构图检查覆盖 14 个数据和参考图元。PDF 的生成时间可改变文件摘要，复建应同时核对渲染内容。图件按 plot_meta_v3 常规产物校验通过，专项测试 3/3 通过。

**发布状态：** 生成时 HEAD 为 3a2964c2ac7f2fbac915e68f1de64395ba8210cf，code_dirty=true。口径和原始数值记录见输入各自的运行记录，不可用本次作图 HEAD 代替物理计算版本。本图通过的是计算仓产物验收，不代表干净提交快照、严格发布验收或投稿许可。

| 文件 | SHA-256 |
|---|---|
| fig.pdf | f20ba7d31eef9c6b7c8ed2b93440c3fcd97d6515071504741a5b7e5d101648bd |
| fig.png | b90cdeeffb856b002bdbf59ec2c0cdc8cf22bb48122791d671862b5edf285141 |
| plot_meta.json | 8ead0ac859134c555b66778a35ce9361a948cdcc057abd81746142eb0c440035 |
| plot_q0_charge_peak_v3.py | 76f5ac5440bcff09c63ab71e34ecbfe190fcc774b457e2461310cfd915d65d99 |
| test_q0_charge_peak_v3_plot.py | 29de35728d389e927b23084d94e92a34c4d9947b6d4d9a4643c54699b29d5b04 |

在仓根使用既有绘图环境与完整旧图档案。目标目录必须不存在，不要覆盖旧版：

    python -B scripts/analysis/relaxtime/plot_q0_charge_peak_v3.py --check-review
    python -B scripts/analysis/relaxtime/plot_q0_charge_peak_v3.py --out data/outputs/working/q0_peak_v3_recheck
    python -B scripts/plotting/validate_plot_artifact.py data/outputs/working/q0_peak_v3_recheck/plot_meta.json
    python -B -m pytest -q -p no:cacheprovider tests/scripts/python/test_q0_charge_peak_v3_plot.py
