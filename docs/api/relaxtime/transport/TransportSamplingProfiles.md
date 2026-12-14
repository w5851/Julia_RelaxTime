# TransportSamplingProfiles

`Models.TransportSamplingProfiles` 把输运计算的背景、A、热平均及末端积分绑定为同一版本配置。
配置位于 `config/models/pnjl/transport_sampling/`。`run_gap_transport_scan.jl` 和
`run_phase_guided_transport_scan.jl` 默认使用 `invariant_mass_v1`；Ward 口径显式选择
`ward_moller_sphere_invariant_v1`。旧 5 维离散事件 profile（`thermal_weighted_v1`、
`thermal_weighted_reference_v1`、`ward_moller_aligned_v1`、`ward_moller_sphere_v1`）已退役，
如需重放历史 p48 结果须在对应 Git 历史提交（如 `2abec019`）的独立 checkout 运行。
[性能与精度报告](../../../analysis/relaxtime/invariant_mass_transport_analysis/README.md)给出 12 点主面板和补充混合道阈值点的误差与计时。

```julia
include("src/models/Models.jl")  # 在仓库根目录启动 julia --project=.
profile = Models.TransportSamplingProfiles.load_profile("invariant_mass_v1")
T = 200.0 / Main.Constants_PNJL.ħc_MeV_fm
r = Models.solve_gap_and_transport(profile, T, 0.0; xi=0.0)
(tau=r.tau, eta_over_s=r.transport.eta/r.thermo_background.entropy,
 zeta_over_s=r.transport.zeta/r.thermo_background.entropy, sigma_over_T=r.transport.sigma/T)
```

该重载的温度与**夸克**化学势用 fm⁻¹，要求 `T>0`、`xi>-1`；默认
`compute_bulk=true, channel_workers=1, propagator_xi_policy=:match_thermo`。
`tau` 按 u、d、s、ū、d̄、s̄ 给出，单位 fm。η、ζ 为 fm⁻³，σ 为 fm⁻¹。
已有同一背景、温度、化学势和 ξ 的平衡态时，可调用
`Models.solve_transport_from_equilibrium(profile, eq, T, mu; xi)`。多点可复用
`rt = Models.TransportSamplingProfiles.build_runtime(profile)`，逐点调用
`Models.TransportSamplingProfiles.solve_profile_transport(rt, eq, T, mu; xi)`。
该入口需要 `x_state`、`masses` 和 `mu_vec`；不变量质量算法要求能隙残差 ≤10⁻⁹，
输入未携带 `residual_norm` 时按该 profile 的背景方程计算。共存处可显式传入各自的分支。

## 配置与实际积分

| 层次 | 默认 `invariant_mass_v1` | `ward_moller_sphere_invariant_v1` |
| --- | --- | --- |
| 物理处方 | `full_RS` + `aligned` + `cm` | `ward_matched` + `sphere_average` + `medium_moller` |
| PNJL 背景 | 热上限 25 fm⁻¹，p96/cos24，残差 ≤10⁻⁹ | 相同 |
| 极化与耦合 A | full-RS，半无穷 p32/cos16，尺度 5 fm⁻¹ | ward_matched，半无穷 p32/cos16，尺度 5 fm⁻¹ |
| 热平均 | 连续 w=√s；ξ=0 时占据的能量原函数，ξ≠0 时共享入射对的转动平均；t48 按转移折点分段 | 相同（相对速度改用 `medium_moller`） |
| 热平均内部密度 | 半无穷 p64，尺度 5 fm⁻¹，使用精确 RS 变量变换 | 相同 |
| workflow 密度与末端积分 | 密度上限 25 fm⁻¹、p64/cos8；末端半无穷 p32/cos16、尺度 5 fm⁻¹ | 相同 |
| 每道积分预算 | 针对率的求积误差估计，rtol=6×10⁻⁵、atol=10⁻¹² | 相同 |

物理散射支持仍使用模型的 Λ 截断。半无穷动量积分不代表放宽物理散射支持。
`effective_config(profile)` 返回结构化配置、源路径及 SHA-256；
`profile_model(profile; template=..., thermal_p_max_inv_fm=...)` 只替换 PNJL 模型的热积分上限。
自定义 TOML 仅接受 `algorithm = "invariant_mass"`，可以改变数值参数，但不会自动继承已验收配置的收敛资格。

## 缓存、诊断与失败

每个背景独立持有静态圈表、最近运动学点和入射热权重。严格相等的同位旋或电荷共轭条件成立时复用通道率。
在串行计算中，若 `us_to_us` 与 `ubarsbar_to_ubarsbar` 均需重算且不能直接复用整道率，
只在有序味码、交换道和传播子背景一致时复用相同 `(s,t)` 上的 `|M|²`。
末态阻塞、截面、入射热权重与自适应积分仍分开计算，不要求有限化学势下两道率相等。
每个背景最多保存 98,304 对 `(t, |M|²)`，只发布完整行；节点不符或超出容量时按原公式计算。
单侧恢复和并发通道不启用这张表。
17 道按 `RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU` 的顺序交给 workflow。
不变量质量 profile 可设 `channel_workers=n`（CLI：`--channel-workers n`），
其中 `1 ≤ n ≤ Threads.nthreads()`；并行时工作区归各任务，回调顺序保持一致。

`on_channel(row)` 在每道成功建表后调用，提供 `channel`、`seconds`、`rate`、`estimated_error`、
节点/求值/事件数和停止原因。返回值包含原 workflow 结果以及
`sampling_diagnostics`、`sampling_profile` 和 `stage_profile`（秒、累计分配字节；bulk 包含在 post 内）。
连续积分的 `events=0`，`evaluations` 是实际 σ 求值数；对称复用见 `reason`。
保存的 σ 节点用于诊断，`get_sigma` 对连续积分缓存的区间内查询直接计算截面。

任一道预算耗尽、无效输入或 bulk 导数失败都会抛出异常；不会退回旧缓存或无 ζ 的结果。
连续积分的误差估计控制给定热权重和截面下的外层率积分，背景、热权重、截面和末端量需另行验证。
现行 profile 对 12 个代表点及一个补充混合道阈值点采用独立热积分和加密参考，九个最终量逐点门槛为 0.1%。

两个扫描入口均接受 `--sampling-profile 名称或TOML路径`，拒绝与其冲突的网格、扣除和有限末端上限选项。
`<result_stem>_sampling.csv` 保存逐道诊断；`<result_stem>_sampling_contract.json` 绑定配置和数值源码。
续算时身份不一致或缺失会报错。`effective_config.json` 沿用现有包装格式，实际选项位于 `options` 中。

完整验证入口见[采样验证指南](../../../guides/scripts/transport_sampling_qualification.md)。

## 固定背景与物理处方对照

`ward_moller_sphere_invariant_v1` 使用 `algorithm = "invariant_mass"` 与
`sampling.relative_velocity = "medium_moller"`。可选 `[physics]` 节要求
`a_method` 与 `b0_direction` 两项；未提供该节时沿用 `quadrature` 与 `aligned`。
Ward 系列 profile 使用 `a_method="ward_matched"`，以变分 RS 能隙方程的热凝聚定义
同步极化与耦合 A。`b0_direction` 取 `aligned` 或 `sphere_average`。
后者在构造线性两线圈时把占据中的极角平方替换为 `1/3`，保持在壳色散、
虚部支集及 `k=0` 处方。它是平均圈函数的近似，不是对完整散射振幅平方取方向平均。

```julia
profiles = Models.TransportSamplingProfiles
profile = profiles.load_profile("ward_moller_sphere_invariant_v1")
runtime = profiles.build_runtime(profile)
state = profiles.fixed_point_state(profile, quark_params, thermo_params)
result = profiles.solve_frozen_transport(runtime, quark_params, thermo_params,
    species_densities, entropy_inv_fm3; bulk_coeffs=isentropic_coefficients,
    on_channel=(row, cache)->nothing)
```

该入口接收原始背景、六种物种密度、熵与同背景的等熵导数，逐道重建散射率后
计算六种 τ 及 η、ζ、σ；不求解新能隙或相图。`existing_rates` 仅供上层已验证
源码／profile／输入身份的断点续算；输入单位沿用 fm 自然单位。
`bulk_coeffs` 缺省时 ζ 返回 `NaN`；要求全部三个输运量的生产入口必须提供它。
逐道回调可保存插值节点、通道率和时间。新处方的数值资格须由对应对照建立。

冻结 CSV 重跑入口为 `scripts/relaxtime/run_frozen_transport_scan.jl`：

```powershell
julia --project=. scripts/relaxtime/run_frozen_transport_scan.jl --input mode_a_grid.csv --outdir output --sampling-profile ward_moller_sphere_invariant_v1 --shard-index 1 --shard-count 32
```

点表包含原稿的质量、Polyakov 环、T、μ、ξ、密度、熵和原 τ/输运量。
程序先以原 τ 重放三个末端积分，再使用新通道率；体黏滞导数锁定在传入分支。
同一输出目录的断点续算要求输入、profile、源码树和点集合身份完全一致。
