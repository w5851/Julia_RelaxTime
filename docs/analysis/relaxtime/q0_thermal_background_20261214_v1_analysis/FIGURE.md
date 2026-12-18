# 冻结输入与守恒荷结果：图 1

2026-12-14，人工通过与独立目检通过的 `r1_first.png` 版式，(c) 标号在右下角。计算仓已正式输出；不改论文文件，不改变原处方的物理授权状态。[矢量 PDF](../../../../data/outputs/figures/relaxtime/meson_density/q0_thermal_background_20261214_v1/fig.pdf) · [600 dpi PNG](../../../../data/outputs/figures/relaxtime/meson_density/q0_thermal_background_20261214_v1/fig.png) · [元数据](../../../../data/outputs/figures/relaxtime/meson_density/q0_thermal_background_20261214_v1/plot_meta.json) · [生成器](../../../../scripts/analysis/relaxtime/plot_q0_thermal_background.py) · [测试](../../../../tests/scripts/python/test_q0_thermal_background_plot.py)

## 物理定义和筛选

两条冻结线的能量同时给出 (a) 温度 $T_f$ 和 (b) 重子化学势 $\mu_B$。在该背景下，$n_S=0$、$n_Q=0.4n_B$ 约束给出 $\mu_Q$、$\mu_S$。下排显示 (c) $\mu_{\pi^+}=\mu_Q$ 和 (d) $\mu_{K^+}=\mu_Q+\mu_S$，不是另拟合的独立粒子参数。$\xi=0$，介子不反馈到固定夸克背景。各面板纵轴分别使用 MeV、独立取值范围；下排灰色点线为零，横轴共用对数能标。

[同一份双电荷宽表](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/freezeout_ratios.csv)和 [run.json](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/run.json) 提供全部源值及物理设置，六个直接来源的 SHA-256 存于元数据。原表 2.35–5020 GeV；采用与[配对图](../q0_charge_pair_20261214_v2_analysis/FIGURE.md)一致的 2.35–200 GeV 展示范围，两路径各 44 个原始热背景，轴界限 2.08–240 GeV 的多余宽度仅为留白。沿原网格相邻点连线，不拟合。不按产额掩码剔除热背景；Andronic 17.27 GeV 的 K 通道未通过参考相移起点检查，但其热背景有效、在四面板均保留。此点 $T_f=154.6924$、$\mu_B=218.8739$、$\mu_{\pi^+}\simeq-6.417$、$\mu_{K^+}\simeq50.479$ MeV。图只读保存的源值，做相加和检查，不启动求解。

## 建议英文图注

Freeze-out inputs and charge-constrained meson chemical potentials along the Cleymans (solid) and Andronic (dashed) parametrizations. The collision energy fixes (a) $T_f$ and (b) $\mu_B$. With $n_S=0$ and $n_Q=0.4n_B$, the same background determines (c) $\mu_{\pi^+}=\mu_Q$ and (d) $\mu_{K^+}=\mu_Q+\mu_S$. Dotted lines denote zero. The interval shown is 2.35–200 GeV on a logarithmic energy axis. The Andronic background at 17.27 GeV remains valid even though the reference-phase kaon yields are unavailable there.

## 再现和验收

```powershell
python -B scripts/analysis/relaxtime/plot_q0_thermal_background.py --check-review
python -B -m pytest -q -p no:cacheprovider tests/scripts/python/test_q0_thermal_background_plot.py tests/scripts/python/test_q0_charge_pair_plot.py tests/scripts/python/test_q0_charge_pair_v2_plot.py
python -B scripts/plotting/validate_plot_artifact.py data/outputs/figures/relaxtime/meson_density/q0_thermal_background_20261214_v1/plot_meta.json
python -B scripts/analysis/relaxtime/plot_q0_thermal_background.py --out data/outputs/working/q0_thermal_new_proof
```

- 第一条仅在审图环境复建 155 dpi 预览，SHA-256 `3c2880447c25ad76c2e935b835e20d8026858b45386284e2d85cb2bc3c89cd09` 与作者审核文件一致。实际图件直接从数据导出。上述测试 14 项均通过（其中本图 5 项），验证器返回 `OK (artifact contract)`，已目检实际 PNG。重绘必须指定全新目录。
- `size_override_reason`：四个面板的 MeV 量程不同，为使符号、主次刻度和下排零线有足够空间，采用 6.75 × 5.40 in 双栏画布。PNG 4050 × 3240，PDF 单页、3 种字体全嵌、无 Type 3 字体或光栅图。最小字形 2.257 mm、最小线宽 0.8 pt、最低对比度 3.867:1，无标签和图例冲突。含 PNG 的可用宽度约 5.981–6.750 in，不宜缩成单栏。
- 导出前后 Git HEAD 一致：`371adc980a9e1b9ff889cd43f303f86eeed7a5bd`；工作树有未提交改动，`code_dirty=true`。生成器 SHA-256 `f7e2fd65618b3a52523285db8bd6a6f46155c273df005f8e5bcf81e7dd6d5e39`，元数据 SHA-256 `9b469fac5d21f54772c7d04f9751f9ce0429c53159b93ef1f0dd7060e92913a9`。图目录忽略 PDF；归档需将实体文件和来源一并留存。
