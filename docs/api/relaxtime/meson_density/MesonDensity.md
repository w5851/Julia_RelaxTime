# MesonDensity 模块 API 文档

## 模块概述

`MesonDensity` 模块提供当前介子数密度主线的解耦入口，当前覆盖四类算法族：

- `stable_particle_limit`：稳定粒子极限数密度
- `reduced_strict_bw`：reduced strict BW 数密度
- `q_pole_strict_bw`：`q` 依赖复极点 strict BW 数密度
- `phase_shift_bu`：相移双积分 BU 数密度（含 `current` 和 `gbu_reference` 权重）

玻色分布、`π/K` 简并因子、比值/扫描以及 real-axis/Bose-domain metadata 是这些
算法族共享的辅助契约，不单独构成第五种数密度算法。

后续 BU / BW / 各向异性扩展将在该模块基础上继续演化。

## 单位约定

与项目其他 `relaxtime` 模块一致，内部计算使用自然单位制：

- `mass`, `T`, `μ`, `q`：`fm^-1`
- 返回的数密度：`fm^-3`

## API 参考

### `meson_degeneracy(meson; charge_resolved=false)`

返回当前主线的 `π/K` 简并因子。

- 聚合通道：`d_π = 3`、`d_K = 4`
- 电荷分辨通道：`d = 1`

### `bose_distribution(E, μ, T)`

计算玻色分布函数：

```math
g(E) = \frac{1}{\exp((E-\mu)/T)-1}.
```

约束：

- `T >= 0`
- `E > μ`

### `stable_meson_number_density(mass, T; μ=0.0, degeneracy=1, qmax=nothing, num_q_nodes=256)`

计算稳定粒子极限介子数密度：

```math
n_M = d_M \int_0^\infty \frac{dq\,q^2}{2\pi^2}
\frac{1}{\exp((E_M-\mu_M)/T)-1},
\qquad E_M=\sqrt{q^2+m_M^2}.
```

### `stable_kpi_ratio(m_pi, m_K, T; μ_pi=0.0, μ_K=0.0, d_pi=3, d_K=4, kwargs...)`

返回稳定粒子极限的聚合通道 `K/π` 数密度比值。

### `stable_kpi_scan(temperatures; m_pi, m_K, μ_pi=0.0, μ_K=0.0, d_pi=3, d_K=4, kwargs...)`

对一组温度执行稳定粒子极限扫描，返回：

- `temperatures`
- `n_pi`
- `n_K`
- `kpi_ratio`

### `strict_bw_meson_number_density(mass, gamma, T; ...)`

计算当前 Stage-1 的 reduced strict BW 单通道介子数密度 helper。

当前采用：

```math
E_M(q)=\sqrt{q^2+m_M^2},
\qquad
\Gamma_M(q)=\Gamma_M.
```

并计算：

```math
n_M^{BW,red}(T)
= d_M \int_0^\infty \frac{dq\,q^2}{2\pi^2}
\int_{\omega_{\min}}^{\omega_{\max}} d\omega\,
g(\omega)
\frac{\Gamma_M}
{2\pi[(\omega-E_M(q))^2+\Gamma_M^2/4]}.
```

实现上使用 `theta = atan(2(omega-E_M(q))/Gamma_M)` 的等价变量变换完成内层谱窗口积分，以避免小宽度下固定 `omega` 节点欠采样 Lorentzian 峰。有限窗口谱权不做逐 `q` 归一化；`omega_min` 必须高于介子化学势以避开 Bose pole。该口径只吸收有限宽度谱平滑思想，仍沿用本项目当前复极点约定，不直接照搬文献中的 pole 符号约定。

当前返回除 `density` 外，还包含：

- `q_integral_estimate`
- `omega_shell_at_qmax`
- `mode`
- 当前积分配置回显，包括 `omega_min`

### `strict_bw_meson_density_summary(pi_mass, pi_gamma, k_mass, k_gamma, T; ...)`

基于 `strict_bw_meson_number_density` 聚合 `π/K` 两个通道，返回：

- `n_pi`
- `n_K`
- `kpi_ratio`
- `pi_density`
- `k_density`

### `strict_bw_qpole_meson_number_density(meson, mass0, gamma0, quark_params, thermo_params; ...)`

计算当前 Stage-2 的 `q` 依赖复极点 strict BW 单通道介子数密度 helper。

当前做法是：

1. 在 `q` 网格上逐点调用介子极点方程求解器；
2. 用上一个 `q` 点的 `(mass, gamma)` 作为下一个 `q` 点的 continuation seed；
3. 将得到的 `E_M(q)` 与 `Gamma_M(q)` 代回 strict BW 双积分核；
4. 内层积分按严格口径直接执行 `\omega \in [0,\omega_{\max}]`，而不是只积 `\omega \ge E_M(q)` 的右半边。

当前返回除 `density` 外，还包含：

- `q_values`
- `E_values`
- `gamma_values`
- `residual_norms`
- `converged_flags`
- `accepted_flags`

**精度边界**　`accepted_flags` 只描述极点求解。对 `μ=0`、`T>0` 和非零宽度，当前能量核在零频的值是
`(Γ/2)/(E²+(Γ/2)²)`，玻色因子则按 `T/ω` 增长。因此该壳层积分的低频端有对数发散。
有限阶 Gauss 节点不含端点，能给出有限数值。加密节点无法据此认证连续极限下的密度或 K/π。
零宽度走稳定粒子分支。计算保留原积分区间和失败标记，未加入隐含红外截断。

### `strict_bw_qpole_density_summary(pi_mass, pi_gamma, k_mass, k_gamma, quark_params, thermo_params; ...)`

基于 `strict_bw_qpole_meson_number_density` 聚合 `π/K` 两个通道，返回：

- `n_pi`
- `n_K`
- `kpi_ratio`
- `pi_density`
- `k_density`

### `phase_shift_meson_number_density(meson, quark_params, thermo_params; scheme=:current, ...)`

当前 Phase E3 最小口径下的单通道相移介子数密度 helper。

当前约束：

- 仅支持 `xi = 0`
- 支持 `:pi` / `:K` 聚合通道以及 `:pi_plus` / `:pi_minus` / `:K_plus` / `:K_minus` 电荷分辨通道
- 积分方案固定为 GL + 硬截断
- `omega_measure=:legacy_domega_over_2pi` 保持历史默认；对 `d=1`、单 Bose
  因子的电荷分辨绝对密度，它比 strict `domega/pi` 少一半
- `omega_measure=:single_charge_domega_over_pi` 显式启用 strict 单电荷绝对密度
  归一化；当前不会自动成为 production 默认
- 两种 measure 的共同因子在同口径 `K/pi` 比值中抵消

当前默认参数：

- `qmax = 12`
- `q_nodes = 48`
- `omega_min = 0.05`
- `omega_max = 10`
- `omega_nodes = 48`
- `eta = 1e-6`
- `real_axis_mode = :finite_eta`
- `phase_convention = :arg_propagator`
- `phase_display = :unwrapped`
- `phase_anchor = :none`
- `omega_measure = :legacy_domega_over_2pi`
- `density_policy = :strict_normal_domain`
- `noanom_policy = :none`

可选的 `interaction` 仅用于显式诊断耦合 A/B：

- `nothing`（默认）继续使用旧 `EffectiveCouplings` 的 `K123/K4567`；
- `PhaseShiftInteractionSpec` 允许调用方提供一个带有 `backend`、`pair`、
  `channel`、`coupling`、`numerator_factor` 和 `denominator_factor` 的不可变规格；
- `FullKMTInteraction` 会把 `π^±` 映射到 `K12`，把物理 `K^±`
  （`u\bar s/s\bar u`）映射到 `K45`；`K^0/\bar K^0`
  （`d\bar s/s\bar d`）对应 `K67`。旧 `EffectiveCouplings` 的
  `K4567` 使用 `H_u=-phi_u`，在 `u\\ne d` 时因此只与 `K67` 代数对应，
  不能直接作为 charged `K^±` 的完整核耦合。

分析层若向 `quark_params` 附加已经求得的
`phi=(u=..., d=..., s=...)`，legacy `nothing` 分支会通过
`EffectiveCouplings.calculate_effective_couplings_from_phi` 生成兼容字段，避免
再次从 `A_f` 构造 `H_f`。没有 `phi` 字段的历史 `m,mu,A` 输入仍使用原有回退路径。

完整 KMT A/B 诊断当前故意沿用相移密度旧的标量分母
`D = 2K/(1-4KΠ)`，并在返回值中回显 `interaction_*` 字段。它只改变给定
平均场背景上的带电耦合，不修改 PNJL/BQS 平衡方程，也不代表完整
`Omega_M` 反馈或已经认证的 charged-RPA 归一化。

当前支持两个可调用的 `scheme`：

- `:current` -> `:phase_shift_current`
  - 兼容/对照口径；保留为显式调用选项
  - 使用 `F(\delta)=\delta`
- `:gbu_reference`（兼容别名 `:gbu`, `:generalized_bu`）-> `:phase_shift_gbu_reference`
  - 当前最终比较默认口径；尚未因该默认而获得 production 授权
  - 使用 `F(\delta)=\delta-\frac{1}{2}\sin 2\delta`

real-axis 分支：

- `real_axis_mode=:finite_eta`
  - legacy / 默认路径
  - 通过有限虚部展宽调用 finite-width polarization backend
  - 要求 `eta > 0`，不允许把 `eta=0` 静默塞进 finite-width backend
- `real_axis_mode=:pv_b0_eta0`（兼容别名 `:bu2020_pv_eta0`, `:eta0_pv_b0`）
  - BU2020 FIG2 审计所需的独立实轴 principal-value 分支
  - 返回 metadata 中 `eta=0.0`
  - 通过 real-axis polarization 路径进入 `OneLoopIntegrals.B0` 的 PV 实部与解析虚部处理

相位口径：

- `phase_convention=:arg_propagator`：legacy 默认，对传播子取相位
- `phase_convention=:arg_inverse_propagator`：BU2020 诊断口径，对 inverse propagator 取相位并按当前符号约定返回
- `phase_display=:unwrapped`：默认密度核使用 unwrap 后的相移，不强制限制到 `0..pi`
- `phase_display=:fold_0_pi`：显式诊断/FIG3-like 口径，先用 `pi - abs(mod(delta, 2pi) - pi)` 映射到 `0..pi` 再进入密度权重
- `phase_anchor=:none`：保持历史从低能端 unwrap、无常数锚定的行为
- `phase_anchor=:high_energy_zero`：把 `omega_max` 端点纳入相位序列，从高能向低能
  unwrap 并平移到 `delta(omega_max)=0`；返回 `max_abs_high_energy_phase_before_anchor`、
  `max_abs_phase_anchor_shift` 和 `max_high_energy_tail_span`

高能锚点只处理相位常数与分支，不等同于 `omega_max` 收敛。严格路线仍需通过
[`BUPhaseGates.md`](BUPhaseGates.md) 的 tail、Levinson 和 Mott 门禁。

Bose-domain policy：

- `density_policy=:strict_normal_domain`
  - 默认生产/审计口径
  - 当积分支持触及 `omega <= μ_M` 时不继续积分，返回 `density=NaN` 与 `status=:unsafe_bose_domain`
- `density_policy=:excitation_only_E_gt_mu`
  - 显式诊断延拓，只在 `omega > μ_M` 区域积分
- `density_policy=:x_min_cut`
  - 显式诊断延拓，按 `(omega-μ_M)/T >= bose_x_min` 设定下界
  - 该策略只定义在带显式 `omega` 积分的 phase-shift density kernel 上；stable 理想气体和 strict BW helper 的 Bose-domain guard 不会因此自动延拓

No-anomalous policy：

- `noanom_policy=:none`
  - 默认 full phase-shift 输出，不做 anomalous-mode 扣除
- `noanom_policy=:low_energy_branch_subtraction`
  - reconstructed diagnostic policy
  - 按 temp7 审计口径，在 `K_plus` 的 folded `0..pi` display phase 上识别 positive-energy Landau window 内的低能正相位连通分量，并把该低能分量置零
  - 该口径用于显式输出 no-anomalous 对照，不改变默认生产口径，也不改变上游 FixedMu 分支选择策略

治理约束：

- 四类算法族都必须保持可调用并回显各自算法元数据
- 最终比较固定使用 `gbu_reference`；`current` 作为可重复运行的对照 branch
- 二者共用同一套 `workflow + continuation + scan` 契约，不允许脚本层平行重组流程
- `pv_b0_eta0` 与 `finite_eta` 必须在 API 和返回 metadata 中保持可区分；`B0` PV 奇点处理不能和 Bose occupation pole 混为一谈

返回值除 `density` 外，还包含：

- `q_integral_estimate`
- `omega_shell_at_qmax`
- `scheme`
- `real_axis_mode`
- `eta`
- `polarization_backend`
- `phase_convention`
- `phase_display`
- `density_policy`
- `noanom_policy`
- `noanom_applied`
- `noanom_removed_component_count`
- `noanom_removed_omega_min`
- `noanom_removed_omega_max`
- `noanom_landau_omega_min`
- `noanom_landau_omega_max`
- `unsafe_bose_count`
- `min_E_minus_mu`
- `bose_x_min`
- `interaction_backend`
- `interaction_pair`
- `interaction_channel`
- `interaction_coupling`
- `interaction_numerator_factor`
- `interaction_denominator_factor`
- `status`
- `message`
- 当前积分配置回显

### `phase_shift_meson_density_summary(quark_params, thermo_params; scheme=:current, ...)`

基于 `phase_shift_meson_number_density` 聚合 `π/K` 两个通道，返回：

- `n_pi`
- `n_K`
- `kpi_ratio`
- `pi_density`
- `k_density`
- `scheme`
- `real_axis_mode`
- `phase_convention`
- `density_policy`
- `noanom_policy`
- `noanom_removed_component_count`
- `unsafe_bose_count`
- `min_E_minus_mu`
- `status`
- `message`

当前它是 workflow 层 Phase-E3 后处理入口所依赖的正式数值 helper。
