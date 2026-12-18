# 正负电荷 K/π：实验覆盖视窗 v2

2026-12-14，作者人工选定 [版式审查](FIGURE_REVIEW.md) 中的 **B_window**，作为上下对照图。该版在计算仓按 `plot_meta_v3` 正式导出，不覆盖[初版全能区图](../q0_charge_pair_20261214_v1_analysis/FIGURE.md)或原始计算。一次图号涵盖 (a) 正电荷和 (b) 负电荷。此处的“正式”是指图件交付，不改变 `q0_lambda_reference` 的诊断性质，不把图件验收等同于物理生产门槛或论文接收。

[fig.pdf](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_pair_20261214_v2/fig.pdf) · [fig.png](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_pair_20261214_v2/fig.png) · [plot_meta.json](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_pair_20261214_v2/plot_meta.json) · [生成器](../../../../scripts/analysis/relaxtime/plot_q0_charge_pair_v2.py) · [专项测试](../../../../tests/scripts/python/test_q0_charge_pair_v2_plot.py)

## 视窗，不是另一轮计算

[宽表](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/freezeout_ratios.csv)仍是两冻结线各 50 个原有能量点，2.35–5020 GeV。[配对实验表](../../../../data/inputs/meson_freezeout_experiment_q0_charge_pair_20261214_v1/experimental_ratios.csv)及[来源](../../../../data/inputs/meson_freezeout_experiment_q0_charge_pair_20261214_v1/sources.json)不变。v2 逐一核对 v1 的 13 个直接输入及 SHA-256，保留所有 28 对实验值和上、下误差，未调整数据坐标。只显示 2.35–200 GeV 的模型原顶点，每条路径各 44 个，其中 Cleymans 44 个有效、Andronic 43 个有效。后者在 17.27 GeV 的两个 K 通道均未通过起点检查，分别保留 NaN，未跨点连接。横轴对数范围 2.08–240 GeV，两端为标记和刻度留白，**曲线在 200 GeV 截止只因显示选择**。

上图线型图例和下图实验图例由两图共用。空心菱形/三角形与实心圆/方形在单色内仍有形状区分。误差按来源单列总误差或逐侧合并统计与系统误差；先画误差线再画数据符号。7.62 与 7.7 GeV 两点很近，不对测量做错位。原模型、守恒荷背景和实验出处见[初版说明](../q0_charge_pair_20261214_v1_analysis/FIGURE.md)。

### 建议英文图注

Charge-resolved kaon-to-pion density ratios, (a) $K^+/\pi^+$ and (b) $K^-/\pi^-$, along the Cleymans (solid) and Andronic (dashed) freeze-out parametrizations in the same $q=0$ reference-phase prescription. The display is restricted to 2.35–200 GeV; the model grid extends to 5020 GeV. The missing Andronic point at 17.27 GeV is not interpolated. Filled circles and squares denote midrapidity measurements in Au+Au and Pb+Pb, respectively; open diamonds and triangles denote the corresponding full-phase-space ratios. Bars show reported total errors or statistical and systematic errors added in quadrature on each side. The two acceptances are not combined in a fit.

## 再现与验收

从计算仓根目录运行；需完整旧档和新点文件、项目字体、Matplotlib 和 Poppler。`--check-review` 只在内存按人工审图环境（Python 3.13.2、Matplotlib 3.10.1、161 dpi）复现低分辨率预览；发布入口独立直出 600 dpi PNG 和同画布 PDF，不从预览缩放。新输出目录不能已经存在。

```powershell
python -B scripts/analysis/relaxtime/plot_q0_charge_pair_v2.py --check-review
python -B -m pytest -q -p no:cacheprovider tests/scripts/python/test_q0_charge_pair_plot.py tests/scripts/python/test_q0_charge_pair_v2_plot.py
python -B scripts/plotting/validate_plot_artifact.py data/outputs/figures/relaxtime/meson_density/q0_charge_pair_20261214_v2/plot_meta.json
python -B scripts/analysis/relaxtime/plot_q0_charge_pair_v2.py --out data/outputs/working/q0_charge_pair_v2_new_proof
```

- 预览 SHA-256 与审图文件逐字节一致：`8188cd28d2a890110ead625b5319930c526389627c742929aa96c2cf6cc2a54e`。v1/v2 测试 9 项通过，无跳过；含每一根误差线端点、显示边界、原有缺口、源档及图例位置。正式验证器返回 `OK (artifact contract)`。已目检实际 PNG。
- `size_override_reason`：上下各留轴内图例并提高相近实验值的纵向可分辨度。按 6.75 × 5.45 in 双栏绘制。PNG 4050 × 3270，PDF 单页 486 × 392.4 PDF pt，3 字体全嵌入，零 Type 3 和光栅图片；字形最小 2.309 mm、标记最小 1.376 mm、曲线 1.6 pt、最低对比度 3.867:1。按项目检查器可用宽度约 5.846–6.750 in，不能直接缩为单栏。
- 生成脚本 SHA-256：`ffe1de3252144e3b56765794cecb13b4497e0fce4add1b3188895fd7221d7a7c`；元数据：`5d93a3b9d807aed19f19df73cc5682d871b50bace38036750d112e16f43fea2b`。计算仓存在未提交修改，图目录对 PDF 有忽略规则，留档应核实体文件而非仅检查 Git 清单。
