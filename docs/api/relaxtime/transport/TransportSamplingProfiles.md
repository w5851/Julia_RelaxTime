# TransportSamplingProfiles

`Models.TransportSamplingProfiles` 把输运计算的背景、A、热平均及末端积分绑定为同一版本配置。
配置位于 `config/models/pnjl/transport_sampling/`。`run_gap_transport_scan.jl` 和
`run_phase_guided_transport_scan.jl` 默认保留 `invariant_mass_v1`。试用 `invariant_mass_v2`，或对 Ward 口径显式选择
`ward_moller_sphere_invariant_v2`。旧 5 维离散事件 profile（`thermal_weighted_v1`、
`thermal_weighted_reference_v1`、`ward_moller_aligned_v1`、`ward_moller_sphere_v1`）已退役，
如需重放历史 p48 结果须在对应 Git 历史提交（如 `2abec019`）的独立 checkout 运行。
[原 v1 性能与精度报告](../../../analysis/relaxtime/invariant_mass_transport_analysis/README.md)给出 12 点主面板和补充混合道阈值点的误差与计时。

```julia
include("src/models/Models.jl")  # 在仓库根目录启动 julia --project=.
profile = Models.TransportSamplingProfiles.load_profile("invariant_mass_v2")  # 可选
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
即使输入已有 `residual_norm`，仍按当前 profile 的背景方程复核。共存处由调用者声明和传入所需分支；
复核只能确认这是当前离散方程的根，不能认证全局最低势，也不会代为重选分支。外传的热力学量
（如压强、熵、能量）由调用者保证出自同一模型和网格；跨网格时请先重求平衡态。

## 配置与实际积分

| 层次 | 可选 `invariant_mass_v2` | `ward_moller_sphere_invariant_v2` |
| --- | --- | --- |
| 物理处方 | `full_RS` + `aligned` + `cm` | `ward_matched` + `sphere_average` + `medium_moller` |
| PNJL 背景 | 热上限 25 fm⁻¹，p96/cos24，显式使用原张量背景；残差 ≤10⁻⁹ | 相同 |
| 极化与耦合 A | full-RS，半无穷 p32/cos16，尺度 5 fm⁻¹ | ward_matched，半无穷 p32/cos16，尺度 5 fm⁻¹ |
| 热平均 | 连续 w=√s；ξ=0 时占据的能量原函数，ξ≠0 时共享入射对的转动平均；按转移折点分段，每段三次映射 t16 | 相同（相对速度改用 `medium_moller`） |
| 热平均内部密度 | 半无穷 p64，尺度 5 fm⁻¹，使用精确 RS 变量变换 | 相同 |
| workflow 密度与末端积分 | 密度上限 25 fm⁻¹、p64/cos8；末端半无穷 p32/cos16、尺度 5 fm⁻¹ | 相同 |
| 每道积分预算 | 针对率的求积误差估计，rtol=6×10⁻⁶、atol=10⁻¹² | 相同 |

物理散射支持仍使用模型的 Λ 截断。半无穷动量积分不代表放宽物理散射支持。
`effective_config(profile)` 返回结构化配置、源路径及 SHA-256；
`profile_model(profile; template=..., thermal_p_max_inv_fm=...)` 按配置绑定 PNJL 热积分上限与有限球规则。
自定义 TOML 仅接受 `algorithm = "invariant_mass"`，可以改变数值参数，但不会自动继承已验收配置的收敛资格。

## 选择与回退

- 常规 gap、phase-guided、manual 和 offline-patch 入口默认 v1。显式传 `--sampling-profile invariant_mass_v2` 试用新版；改回 `--sampling-profile invariant_mass_v1`
  即可恢复原线性 t48、rtol=6×10⁻⁵ 与张量背景，Ward 版本使用 `ward_moller_sphere_invariant_v1`。
  API 对应 `Models.TransportSamplingProfiles.load_profile("invariant_mass_v1")`。原始低层截面与
  `InvariantMassSamplingConfig()` 保持原默认值。历史基线导出和冻结重算仍按指定版本执行。
- gap / phase-guided 中单独传旧 `--tau-n-sigma 48` 且未指定 profile 时，保留旧口径。
  显式 profile 与命令行阶数冲突时拒绝，不会把阶数不同的表复用。
- v1 和 v2 均固定使用原张量背景。有限球消角 C2（`rs_finite_c2`）须显式选择，
  可能改变离散方程和多根选支。换支后的差异不能归因于 t 积分；下方对照未使用 C2。
- 自定义配置从完整 TOML 复制、另取 id，单独调整 `[sampling].transfer_map`（`"affine"` 或 `"cubic"`）、
  `[tau_integral].t_nodes`、`[sampling].rtol` 和 `[background].finite_rs_rule`（`"tensor_gauss"`
  或 `"rs_finite_c2"`）。旧表缺少映射或背景规则时分别按线性或张量处理。
  三次映射为每段标准坐标 `x → x(3−x²)/2`，权重乘 `3(1−x²)/2`。热权重插值精度
  `shape_tol=min(1e-5, rtol/5)` 按原联动关系计算，v2 为 1.2×10⁻⁶，v1 为 10⁻⁵。
- 离线补算不会从已有 CSV 识别历史档位，必须明确选择与原始运行一致的 profile、物理处方和容差。
  旧版来源请显式选对应 v1，不要用另一档结果填补同一条曲线。
- 对比或回退用独立输出目录。v1 与 v2 的旧结果可按相应配置重跑；源码已变、缺少合同的旧断点不得拼接，
  完全一致的历史复现应保留原提交、环境、输入与完整配置。仅提供可选配置不启动 [#402](https://github.com/w5851/Julia_RelaxTime/issues/402) 的观察期。
  新默认首次实际用于生产后，至少观察 14 天，再人工复核旧档是否可退役。

## t16 的冷密区限制

在 μB=1200 MeV（μq=400 MeV）、ξ=0.4 时，`invariant_mass_v2` 的奇异夸克弛豫时间 τs 对转移动量积分的阶数仍然敏感。
复算使用原张量背景（`tensor_gauss`，上限 25 fm⁻¹，96×24 节点），在每个温度分别锁定同一轻质量解。
复制 v2 配置并另取 id，保留三次映射、`rtol=6e-6` 和 `shape_tol=1.2e-6`，只改变 `[tau_integral].t_nodes`。
下表的相对差定义为 `|τs(tN) / τs(tM) − 1|`，以较高阶 M 作比较基准。

| T (MeV) | 轻夸克质量 (fm⁻¹) | t16 对 t96 | t96 对 t128 |
| ---: | ---: | ---: | ---: |
| 75 | 0.188155 | 1.043% | 0.637% |
| 85 | 0.176064 | 0.180% | 0.481% |

两点的 t96 与 t128 之差也超过 0.1%，因此这些差值不是相对真值的误差。
旧档 v1 使用线性映射和不同的容差；固定其自身设置时，t48 对线性 t128 在两点分别相差 0.710% 和 0.157%。
回退到 v1 可复现旧口径，不能保证冷密区已收敛。两档都应先核对解支，再逐点加密检查。

同一 μB 下，T=80 MeV、ξ=−0.3 时，v2 的 t16、t96、t128 均报
`incoming pair weight interpolation did not converge`。这是入射对权重插值失败，没有可用于比较的 τs；
不得记作零速率或数值误差。仅加密转移动量积分未解决这次失败。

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
