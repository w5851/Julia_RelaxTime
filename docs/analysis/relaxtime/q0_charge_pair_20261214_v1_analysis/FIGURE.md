# 同处方下的正、负电荷 K/π 对照图

版本 `q0_charge_pair_20261214_v1`。这是一张用正式绘图流程导出的 **q=0 参考处方诊断图**，不等同于通过全有限动量生产门槛，也不改变已接受的原正电荷图。仅计算仓留存，未同步论文。

[矢量 PDF](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_pair_20261214_v1/fig.pdf) · [600 dpi PNG](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_pair_20261214_v1/fig.png) · [质检及文件摘要](../../../../data/outputs/figures/relaxtime/meson_density/q0_charge_pair_20261214_v1/plot_meta.json) · [100 点模型宽表](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/freezeout_ratios.csv) · [28 对实验表](../../../../data/inputs/meson_freezeout_experiment_q0_charge_pair_20261214_v1/experimental_ratios.csv) · [来源及剔除记录](../../../../data/inputs/meson_freezeout_experiment_q0_charge_pair_20261214_v1/sources.json)

## 读图与适用范围

**正电荷比值有峰，负电荷比值在两条冻结线各自的已通过网格上均随能量升高。** 正电荷的网格最大值分别为 Cleymans 的 0.41979（9.5 GeV）和 Andronic 的 0.39549（9.25 GeV），不是连续极值估计。到 5020 GeV，两种电荷对应的比值已接近：Cleymans 正/负为 0.28691/0.28590，Andronic 为 0.26520/0.26443。图内分电荷实验仅到 200 GeV，末端趋近是模型结果，并非该能区的实验验证。

两种电荷及配对通过数均为 **99/100**。Cleymans 50/50、Andronic 49/50。后者在 17.27 GeV 的两个 K 通道均报 `ArgumentError: q0 reference onset is not positive real`；正负两幅图的橙色虚线均从 16.0 到 19.6 GeV 断开，蓝线照常保留。负电荷两条曲线在该区间很接近，不能把连续的蓝线当作橙线也通过。正电荷共有 61 个背景带端点警告（33、28），负电荷为 0。正电荷 100 行比值文本与冻结控制逐一相同，含缺失行。

两面板横轴都是 $\sqrt{s_{NN}}$（GeV，对数刻度），纵轴都是无量纲密度比，同量程。蓝实线和橙虚线分别表示 Cleymans (2006) 与 Andronic (2018) 的发表中心参数，沿用[既有比较](../meson_freezeout_defaults_20261017_analysis/README.md)，未重新拟合、换支或加参数带。每条线仅连接同一电荷相邻且均通过检查的原网格点，不插值补点、平滑或外推。两图共享顶部图例，避免遮挡曲线与低能实验簇；圆/方区分核系统，实/空区分中快度和全相空间。极相近的 7.62 和 7.7 GeV 测量按原能量绘出，不作横向错位。小于标记的误差棒仍按数值绘制。

- **模型与来源**：[run.json](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/run.json) 和 [manifest.json](../../../../data/outputs/results/relaxtime/meson_density/q0_charge_pair_20261214_v1/manifest.json) 固定程序、处方、逐点文件与哈希。正电荷控制为 [freezeout_defaults_20261017_fine](../../../../data/outputs/results/relaxtime/meson_density/freezeout_defaults_20261017_fine/freezeout_ratios.csv)。两冻结线各 50 点，2.35–5020 GeV。对照表按 `profile_name` 和能量对齐，不依赖行顺序；逐点核旧背景哈希和新点文件哈希。
- **背景与单位**：`FixedMuBConservedCharges`，$n_S=0$、$n_Q=0.4n_B$、$\xi=0$，不反馈介子。每一行共用同一个冻结背景。表中温度及守恒荷化学势单位为 MeV，夸克化学势为 fm$^{-1}$，密度为 fm$^{-3}$。按原背景的 $u,d,s$ 化学势导出 $\mu_Q=(\mu_u-\mu_d)\hbar c$、$\mu_S=(\mu_d-\mu_s)\hbar c$；`background_source` 指旧归档背景，`point_path` 指本轮四通道逐壳记录。图只读已保存的比值和状态。
- **生效的计算口径**：`q0_lambda_reference`，$\lambda=\omega+(\mu_1-\mu_2)$，$\lambda\ge q$ 使用 $\lambda_0=\sqrt{\lambda^2-q^2}$，否则相移置零，Bose 因子使用外频 $\omega$。`finite_window` 的 fine 设置为 $q_{\max}=8$ fm$^{-1}$、$\omega_{\min}=10^{-5}$ fm$^{-1}$、32 个动量壳、128 个频率节点、mesh=256、tail/cut 各 96。以上读自本次 `settings`，不可将通用配置的默认值当作本次生效值。
- **检查**：原正电荷掩码、端点警告壳计数不变；原正电荷两种密度和比值以 `rtol=1e-9, atol=1e-12` 对照。两种电荷分别按 `plus_passed`、`minus_passed` 显示，核验密度和比值有限、正值及相乘还原；交集另核 `paired_passed`。失败必须有原因且比值为 NaN。端点警告保留，并不自动判失败。本图没有对未覆盖能区主张实验检验，也没有对不同接受度求平均或做联合拟合。

## 实验点如何配对

以 [20261107 正电荷索引](../../../../data/inputs/meson_freezeout_experiment_20261107/experimental_ratios.csv) 的 39 条为候选。仅保留同一来源、能量、体系、中心度及接受度下直接发表的两种电荷比值；每个面板有 18 个中快度点及 10 个全相空间点，3.32–200 GeV。下表组号为原 HEPData JSON 的零起始 `group`。早期汇编按索引的逐行实验与体系处理，不把整列都当 Pb+Pb。

| 来源 | 条件 | 正/负组 | 配对数 |
| --- | --- | --- | ---: |
| NA49 (2008), [表 10](https://doi.org/10.17182/hepdata.25169.v1/t10) | AGS Au+Au 中快度；NA49 Pb+Pb，K: $\lvert y\rvert<0.1$，π: $0<y<0.2$ | 0 / 1 | 9 |
| NA49 (2008), [表 9](https://doi.org/10.17182/hepdata.25169.v1/t9) | AGS、NA49 和 BRAHMS 200 GeV，$4\pi$ | 0 / 1 | 10 |
| STAR (2017), [表 55](https://doi.org/10.17182/hepdata.76977.v1/t55) | Au+Au 中快度，7.7、11.5、19.6、27、39 GeV；按分组限定语读列 | **1 / 0** | 5 |
| STAR (2026), [表 14](https://doi.org/10.17182/hepdata.168419.v1/t14) | Au+Au 中快度，54.4 GeV | 0 / 1 | 1 |
| STAR (2009), [表 IX](https://doi.org/10.1103/PhysRevC.79.034909) | Au+Au 中快度，62.4、130、200 GeV；按[留存原表](../../../../data/inputs/meson_freezeout_experiment_20261017/raw/star2009_tableIX_crop.png)转录，非曲线读点 | 具名列 | 3 |

STAR 采用 $\lvert y\rvert<0.1$。Au+Au 取 0–5%，惟 STAR 130 GeV 是 0–6%。NA49 取 0–7.2%，17.27 GeV 的两种接受度均为 0–5%。单列合并误差沿用原值；统计和系统分列时，上、下侧各自平方和开方，保留不对称性与原误差分量。STAR 表 IX 负电荷依次为 $0.137\pm0.010$、$0.153\pm0.010$、$0.151\pm0.018$。2.35 GeV 负电荷缺失，ALICE 电荷和不是分电荷比；其余未配对、初步、派生或数字化项目及原因见来源记录。此筛选与原来正电荷图的全量实验覆盖不同。

## 建议英文图注

Charge-resolved kaon-to-pion density ratios along two published freeze-out parametrizations: (a) $K^+/\pi^+$ and (b) $K^-/\pi^-$. Both panels use the same fixed quark background ($n_S=0$, $n_Q=0.4n_B$, $\xi=0$) and the same finite-window $q=0$ reference-phase prescription. Lines join adjacent accepted grid points only; the missing Andronic point at 17.27 GeV is not interpolated. Circles (Au+Au) and squares (Pb+Pb) show matched measurements at midrapidity (filled) and in full phase space (open), without acceptance conversion. Bars show the published combined errors or statistical and systematic errors added in quadrature on each side. The horizontal energy scale is logarithmic. The comparison is diagnostic, not a joint fit.

## 再现与验收

在计算仓根目录执行。复验已有图不写文件；重抽实验、重绘须分别指定尚不存在的文件和单图目录，不能覆盖既有版本。逐点哈希检查需要完整 `points/` 目录。正式图使用 `strict_aps_v2`、Times New Roman 和 Poppler；绘图入口不会调用求解器。

```powershell
python -B -m pytest -q -p no:cacheprovider tests/scripts/python/test_q0_charge_pair_plot.py
python -B scripts/plotting/validate_plot_artifact.py data/outputs/figures/relaxtime/meson_density/q0_charge_pair_20261214_v1/plot_meta.json
$proof = 'data/outputs/working/q0_charge_pair_new_proof'
python -B scripts/analysis/relaxtime/plot_q0_charge_pair.py --prepare-experiments --experiment "$proof/experimental_ratios.csv"
Get-FileHash "$proof/experimental_ratios.csv", 'data/inputs/meson_freezeout_experiment_q0_charge_pair_20261214_v1/experimental_ratios.csv'
python -B scripts/analysis/relaxtime/plot_q0_charge_pair.py --out "$proof/figure"
```

绘图及验证使用 Python 3.13.2、Matplotlib 3.10.1。上述提取入口复建实验 CSV 的 SHA-256 与留存文件完全相同。6 项自动测试均通过，无跳过；`validate_plot_artifact.py` 返回 `OK (artifact contract)`。已核对实际 PNG 的正负号、图例、低值、曲线缺口和跨面板刻度。13 项直接 CSV/JSON 输入及两份导出哈希见 `plot_meta.json`；旧表截图和逐点文件只供来源及完整性检查，哈希由 `sources.json` 和模型清单绑定。

- 采用 6.75 × 4.6 in 双栏；PNG 4050 × 2760，600 dpi。PDF 单页，嵌入 3 种字体，无 Type 3 字体和光栅图。测得最小字形 2.309 mm、曲线 1.6 pt、数据标记 1.517 mm、最低对比度 3.867:1；没有文字裁切和图例碰撞。按项目 `placement_limits`，包含 PNG 的尺寸门槛区间约 5.846–6.750 in；**不可直接缩作 3.375 in 单栏**。更改版心须重验排版。
- 本地代码以 `20809cf37f5683d1305755fa32055c8577ba9a64` 为基底，工作树含未提交修改，不能用 HEAD 替代这次脚本。生成器 [plot_q0_charge_pair.py](../../../../scripts/analysis/relaxtime/plot_q0_charge_pair.py) 的 SHA-256 为 `3380acf7c4b59b7ee87b86dd49aa38e67d20671c8f8eecf78b4c073c6ae668c7`；[测试](../../../../tests/scripts/python/test_q0_charge_pair_plot.py)为 `0843562f873b1bed0616cdc2ae4221346028654e94b8b4093a5dc0cffebcf5c2`。本地 PDF 受计算仓图目录的 `*.pdf` 忽略规则约束，当前三件套在磁盘有效；归档或迁移须一并带上 PDF 与完整输入链。
- 正式宽表 SHA-256：`2716f5183c305185c8aa931e3971305cf78078a541210e2e73cbddefc6bed962`；实验表：`27a3c37fdae18a98fdb9fb619c1bbedf3b0e9567ae0b468cac403b8c5882669a`；图元数据：`dfe9a89ca072267b1405715e0b4c937904fb0c54e9ae8956dd8cdfb9f86be626`。
