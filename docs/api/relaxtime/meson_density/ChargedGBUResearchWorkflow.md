# PNJL 带电 RPA、BU 与 GBU

## 计算路线

`Models.solve_charged_meson_density_point` 计算给定 `(T, muB)` 的部分数密度。
`Models.run_charged_gbu_freezeout_scan` 沿所选冻结线映射能量并调用同一个计算核。
适用对象是固定夸克 BQS 背景上的 GBU 部分产额。扫描使用现有 smoke 配置及逐点验收条件。

1. `FixedMuBConservedCharges` 求解各向同性 PNJL 平衡，满足
   `rho_Q - 0.4 rho_B = 0` 与 `rho_S = 0`。夸克背景固定后计算介子贡献。
2. 对 `pi_plus`、`pi_minus`、`K_plus`、`K_minus` 分别构造有序的两个味夸克
   传播线及对应的 KMT 通道耦合。真空项使用双球 `Lambda`，PNJL 热差积分到无穷。
3. 在内部频率 `z = omega + mu_i - mu_j + i eta` 求有序极化函数
   `Pi_a`，使用 `Delta_inv = 1 - 4K_a Pi_a` 和实轴 retarded 相移
   `delta = -arg(Delta_inv)`。
4. 独立计数解析隙中的束缚态根，再用 GBU 权重 `delta - sin(2delta)/2`
   积分有符号 Landau 与成对连续谱。计数和连续谱分账包含阈值端点补偿。
5. 通过背景、积分和拓扑判据后给出带电密度与两个同号比值。单通道简并度为 1。

2026-09-07 的 v2 验收覆盖该方法和配置下的 10 个能量点、40 个通道。

## 调用

```julia
include("src/models/Models.jl")
point = first(Models.build_freezeout_scan_points([200.0]))
result = Models.solve_charged_meson_density_point(point.T_MeV, point.muB_MeV)
result.channels.K_plus.density
result.Kplus_over_pi_plus

Models.run_charged_gbu_freezeout_scan(
    output="data/outputs/results/relaxtime/meson_density/charged_gbu_infinite/my_run",
    energies=[3.,5.,7.7,11.5,19.6,27.,39.,62.4,130.,200.],
    workers=3,
)
```

`solve_charged_meson_density_point(T_MeV::Real, muB_MeV::Real; config=DEFAULT_CONFIG)`
要求有限正温度和有限重子化学势，单位为 MeV。`background` 保存味质量、化学势、
Polyakov 场、耦合及求解残差。它可传给 `RelaxTime.ChargedGBU.kernel`。
`channels` 是以四通道符号为字段的命名元组。单通道返回 `status`、`passed`、
`density` 和可用的积分诊断。`Kplus_over_pi_plus` 与 `Kminus_over_pi_minus`
受各自的 `plus_passed`、`minus_passed` 标记约束。背景不收敛时抛出
`ConvergenceError`。通道数值失败返回对应状态，无法通过的比值为 `NaN`。
同一 Julia 进程中请串行调用单点入口，因为近端点的宽精度求积临时提升 BigFloat 精度。

`run_charged_gbu_freezeout_scan(; output, config=DEFAULT_CONFIG, energies=nothing,
workers=3, resume=false, make_plot=true, figure_output=nothing)` 接受以 GeV 为
单位的有限正能量，要求能量互异。省略能量时使用配置列表。扫描由高能向低能传递
背景种子，CSV 按能量升序写出。返回输出目录、状态、通过两个比值的点数和总点数。
绘图使用独立 Julia 进程。

命令 `scripts/relaxtime/run_charged_gbu_freezeout_scan.jl` 支持
`--output DIR`、`--figure-output DIR`、`--config TOML`、`--sqrts-list ...`、
`--workers 1..4`、`--resume` 和 `--no-plot`。默认方法配置为
`config/models/pnjl/charged_gbu_infinite_v1.toml`。

## 在固定动量使用 BU 和 GBU

`RelaxTime.ChargedGBU.kernel(result.background, channel, q_inv_fm)` 生成原始谱，
再用 `profile(kernel)` 构造供反复求值的谱剖面。`polarization(profile, z)`
返回 fm⁻² 的极化函数，`inverse_propagator(profile, z)` 返回无量纲分母。
`cut_phase(profile, omega; eta=0.0)` 在外部 Bose 频率上求相移。
`gap_roots(profile)` 返回负、正解析隙内根的内部频率。

`shell(profile; formulation=:gbu)` 给出固定动量壳的总量和
`bound`、`landau`、`pair` 分账，量纲为 fm⁻²，随后对 `q` 积分得到 fm⁻³。
通过 Bose 零点与相位条件的动量壳可用 `formulation=:bu` 改用普通 BU 权重。
Landau 谱延伸到 Bose 零点时，普通 BU 积分可能出现红外发散，入口会拒绝该壳。
`cut_integral(profile, lo, hi, T; formulation=:bu)` 可计算 `lo > 0` 的
有符号连续谱窗口项。使用分部积分时，调用方负责补齐窗口端点项和独立的极点项。
全动量单点和冻结线产额使用 GBU。内部频率、Bose 频率、温度和动量均以 fm⁻¹ 计。

## 数值与失败合同

- 固定 `FixedMuBConservedCharges`、rhoQ/rhoB=0.4、rhoS=0、xi=0。
  从高能向低能延续背景种子；背景求解48个动量节点、残差<=1e-7。
- 真空项使用双球 Λ。非零动量的 PNJL 热差按能量区间计算占据数原函数的端点差，半无穷区间的上端取零。零动量保留径向 Jacobian。外部频率为 k0。
- 保留同一分段线性谱表、阈值尖点减除和尾部求积。近区逐段计算主值，远区用区间矩加速柯西变换。距离至少为区间半径四倍时取 20 项。
- Mott 附近若首次实轴间隙围道计数失败，可继续倍增至 16384 阶粗网格及对应细网格。矩形、边界最小模、最大相位步长和绕数的判据保持不变。
- 四通道逐个q1.4代表探针：原cut/独立径向/快速核、两种近轴围道、
  eta序列0.001/0.0003/0.0001及两个IR端点、内层加阶。
- 正常Mott动量处分割q积分；bulk每个节点独立根/cut检查。
  q采用8/16阶，不通过则32阶；总数和bound/pair/Landau分账均需收敛。
  q尾带8--12、12--16、16--24、24--32；尾部属于数值衰减证据，非解析全频界。
- 全频正谱、全复平面区间证明和所有可能拓扑不在已通过声明内。
  额外拓扑、Bose不安全或验收失败会拒绝合格ratio。
- 宽坐标求积使用临时BigFloat精度，因此使用独立进程而非共享线程。

目录只可新建或显式续算；续算核对配置、能量列表、源码和checkpoint哈希。
已结束的失败通道也保留，不因resume变成成功；需修复时开新版本目录。

## 产物

`ratios.csv`始终保留全部请求能量：`sqrt_s_NN_GeV`、`T_MeV`、`muB_MeV`、
`Kplus_over_pi_plus`、`Kminus_over_pi_minus`及独立passed标记。
失败ratio为NaN，图中断线，不插值跨失败点。`densities.csv`保留通道状态/原因。
密度单位fm^-3，ratio无量纲，内部q/omega为fm^-1。

每个energy子目录保存背景、通道结果、积分shell checkpoint。
JSON中的非有限值使用null，CSV中使用NaN；两者不代表零。
`run.json`固定配置/源码身份；`manifest.json`汇总最终状态及结果输出哈希，
图像目录另有 `plot_manifest.json` 记录图像与 `ratios.csv` 的输入哈希。
完整遍历但有失败点的状态为`complete_scan_with_failed_points`，不能冒充
`complete_research_curve_accepted`。PNG/PDF仅连通过点，线段用于引导视线。

公式及既有验收见
[无限热目标](../../../reference/formula/relaxtime/ChargedGBU_InfiniteThermal.md)。
