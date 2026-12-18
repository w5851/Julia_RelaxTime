# 图 3：两种对数变化率与正电荷比值的网格峰

2026-12-14，采用作者选择的曲线版，按复核意见在标签中直接写出各自的 **7.7 GeV 参考值**。没有用零能量归一化。导出的是计算仓标准图件，处方仍是 `q0_lambda_reference` 诊断参考；非独立的动力学归因，也没有新做模型计算。

[矢量 PDF](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v1/fig.pdf) · [600 dpi PNG](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v1/fig.png) · [质量与输入记录](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v1/plot_meta.json) · [生成器](../../../../scripts/analysis/relaxtime/plot_q0_charge_peak.py) · [专项测试](../../../../tests/scripts/python/test_q0_charge_peak_plot.py)

## 如何读图

令 $E=\sqrt{s_{NN}}$，$R_+=K^+/\pi^+$，$R_-=K^-/\pi^-$。定义两种电荷比的几何平均 $G=\sqrt{R_+R_-}$ 和不对称因子 $F=\sqrt{R_+/R_-}$。故 $R_+=GF$、$R_-=G/F$。上排实线是共同增长率 $a=\Delta\ln G/\Delta\ln E$，虚线是不对称因子的相对下降率 $b=-\Delta\ln F/\Delta\ln E$；两者都是无量纲**区间平均**。$a>b$ 时正比值在该区间上升，反之下降。

- [同源宽表](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/freezeout_ratios.csv)和 [run.json](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/run.json) 沿用[热背景图](../q0_thermal_background_20261214_v1_analysis/FIGURE.md)和[配对图](../q0_charge_pair_20261214_v2_analysis/FIGURE.md)的两套冻结参数与相同背景。仅取 6.27–12.32 GeV 的完整连续网格，每条路径 17 个双电荷有效点；该窗不含 17.27 GeV 的已知缺口。左列为 Cleymans，右列为 Andronic。
- 上排每条折线有 16 个相邻区间值，按两个能量的几何中点 $\sqrt{E_iE_{i+1}}$ 放置。连接线仅帮助追踪先后次序；不外推到端点，不生成额外采样点，不估计连续导数。
- 下排显示原有 17 个能量点的 $R_+(E)/R_+(7.7\,\mathrm{GeV})$。两列的分母分别为 0.4153933566 和 0.3898807631；参考能量同为 7.7 GeV，分母数值不共用。水平点线是 1。竖虚线对齐相应路径的真实网格最大值，并非上排折线交点的拟合。

| 冻结线 | 网格峰 GeV | 原始正比值 | 归一化峰高 | 峰前 $a-b$ | 峰后 $a-b$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cleymans | 9.50 | 0.41979155 | 1.01058801 | +0.00406875 | −0.00779051 |
| Andronic | 9.25 | 0.39548583 | 1.01437636 | +0.01117364 | −0.00864621 |

[34 个顶点](vertices.csv)和[32 个区间](intervals.csv)是由宽表得到的审计副本，脚本不从副本读取绘图值。所有行逐字节复现原曲线审图数据。$a-b$ 和 $a+b$ 分别与从原 $R_+$、$R_-$ 直接算出的独立对数差分核对，最大绝对残差为 $1.30\times10^{-14}$ 与 $2.55\times10^{-14}$，仅衡量代数一致性。顶点表中的 `growth`、`loss`、`net` 是累计对数差的附加对照，不能作为本图的区间斜率。

## 英文图注建议

Competition between the growth of $G=\sqrt{R_+R_-}$ and the decrease of $F=\sqrt{R_+/R_-}$ along the Cleymans (left) and Andronic (right) freeze-out paths. With $E=\sqrt{s_{NN}}$, panels (a,b) show the interval averages $a=\Delta\ln G/\Delta\ln E$ (solid) and $b=-\Delta\ln F/\Delta\ln E$ (dashed). Lines connect geometric midpoints of adjacent energy intervals only to guide the eye. Since $R_+=GF$, its logarithmic slope on each interval is $a-b$. Panels (c,d) show $R_+(E)/R_+(7.7\,\mathrm{GeV})$, normalized separately for each path. The vertical dashed lines mark sampled maxima, not fitted crossings.

## 复建和验收

在计算仓根目录执行。正式复建需要冻结输入、完整逐点记录、Times New Roman 字体和 Poppler。审图哈希核验使用 Python 3.13.2、Matplotlib 3.10.1。正式输出直接从数据导出，不放大或拼接低分辨率预览。

```powershell
python -B scripts/analysis/relaxtime/plot_q0_charge_peak.py --check-review
python -B -m pytest -q -p no:cacheprovider tests/scripts/python/test_q0_charge_peak_plot.py tests/scripts/python/test_q0_thermal_background_plot.py tests/scripts/python/test_q0_charge_pair_plot.py tests/scripts/python/test_q0_charge_pair_v2_plot.py
python -B scripts/plotting/validate_plot_artifact.py data/outputs/figures/relaxtime/meson_density/q0_charge_peak_20261214_v1/plot_meta.json
python -B scripts/analysis/relaxtime/plot_q0_charge_peak.py --out data/outputs/working/q0_peak_balance_new_proof
```

- 复建目录须不存在。上述三张图涉及的测试 18 项通过，无跳过（本图 4 项）。首轮导出因无颜色编码描述遗漏下排圆/方峰标而被拒绝，未发布；补齐真实符号描述，审图字节不变。正式验证器返回 `OK (artifact contract)`，实际 PNG 和 PDF 灰度版均已目检。
- `size_override_reason`：两列各自对齐斜率和原比值，保留全长参考值标签及轴内公式图例。6.75 × 5.50 in 双栏，PNG 4050 × 3300。PDF 单页，3 种字体全嵌，零 Type 3 字体、零光栅。最小字形 2.309 mm、最细线 0.75 pt、最小峰标 2.046 mm，最低对比度 3.545:1，无裁切或碰撞。包含 PNG 的尺寸门槛约 5.846–6.750 in，不能直接缩成单栏。
- 导出前后 Git HEAD 为 `371adc980a9e1b9ff889cd43f303f86eeed7a5bd`，`code_dirty=true`。尚未提交，图目录有 PDF 忽略规则，留档需带上实体文件。六项直接输入和正式 PDF、PNG 摘要见图件元数据。

| 证据 | SHA-256 |
| --- | --- |
| 155 dpi 已复核标签版 | `3a75990445f8c86dd330c3d671851ac590704d9344e71fb75378724e7f9e3948` |
| 生成器 | `857cdd1348479abb27124a477bd85f87bb2820eb10fee459617989ac5d6b4325` |
| 审计顶点表 | `0c9316ae6ca9c575a9881978316720191dd212ff781fa6c6044bcbadbbc907d6` |
| 审计区间表 | `947b044503e32b99d8476898cc64bacbccc9fcfa8189f76ee4928e951961bfc0` |
| 图件元数据 | `7e14377d268e596a3ea97cb8688d80872be6d2ce795ecc35e1121a7a6a7fbf39` |
