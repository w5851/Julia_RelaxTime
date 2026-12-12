# 平均散射率与不变量质量积分缓存

`average_scattering_rate(process, quark_params, thermo_params, K_coeffs; ...)`
默认使用连续不变量质量 `w = √s` 的自适应分段高阶 Gauss 求积（`invariant_mass`）。
外层默认 p48/cos36/phi36，截面的 t 积分默认 48 点并按转移折点分段；
完整生产配置还包括背景、A 和末端积分，见 [TransportSamplingProfiles](TransportSamplingProfiles.md)。

## 积分与连续热测度

平均散射率是分布加权的相对速度与截面平均。将整体方位角积分提出后，系数为
`d_q²/(32π⁵ n_i n_j)`，原始 5 维积分为
`∫dp_i dp_j p_i²p_j² ∫dc_i dc_j dφ f_i f_j v_rel σ(s)`。
当前实现将外层热测度化为不变量质量 `w = √s` 上的一维光滑热权重：

- `ξ = 0` 时使用占据数的解析能量原函数精确坍缩为 1D 积分；
- `ξ ≠ 0` 时按共享入射对构造转角平均热权重表；
- 物理散射支持仍由模型 `Λ` 决定，单位：`s` 为 fm⁻²，截面和平均散射率为 fm²。

## 缓存接口

```julia
using .AverageScatteringRate
config = InvariantMassSamplingConfig(rtol=6e-5)
options = (p_nodes=48, angle_nodes=36, phi_nodes=36,
           n_sigma_points=48, sampling_config=config)
cache = build_invariant_mass_cache(:uubar_to_uubar,
    quark_params, thermo_params, K_coeffs; options...)
rate = average_scattering_rate(:uubar_to_uubar,
    quark_params, thermo_params, K_coeffs; options..., cs_cache=cache)
sigma = get_sigma(cache, s)
direct_sigma = get_sigma(cache, s; direct=true)
```

未传 `cs_cache` 时自动构建；已构建的 `InvariantMassRateCache` 保存采样节点表（`SigmaSampleTable`）、
平均速率、误差估计、上下文身份与统计信息。复用时强制核对物理参数、传播子输入、A、耦合、
全部有效节点及权重、物理截断、t 节点、相对速度口径和误差预算。上下文改变必须重建，表数组应当只读。

`get_sigma` 在物理区间外返回 0；在物理区间内默认直接调用 `total_cross_section(..., split_transfer=true)`
计算 `σ(s)`（`direct=false` 且命中已采样节点时返回记录值），不改变缓存速率或认证状态。

## 误差与失败语义

`InvariantMassSamplingConfig` 默认 `rtol=6e-5, atol=1e-12, max_evaluations=40_000, max_nodes=12_000, max_rounds=40, relative_velocity=:cm`。
取点结合两体阈值、传播子实轴特征（`real_axis_feature_seeds`）与余弦换元高阶自适应 Gauss 分段求积，不使用 ξ 例外清单。

误差估计控制**不变量质量外层求积下的通道率收敛预算**；评估数、节点或轮数耗尽时抛出异常，不能得到有效缓存。
入射密度必须有限且正；自定义网格必须成对提供，权重必须为正。

`sigma_cache_policy=:invariant_mass` 是唯一策略；
`interpolation_mode=:auto|:invariant_mass` 仅保留输入校验。
旧 5 维离散事件枚举（`ThermalWeightedCache` / `ThermalWeightedSampling` / `ThermalAngularQuadrature`）、
旧 `CrossSectionCache`、w0cdf/PCHIP 建表、阈值扣除/加回、无身份 CSV 表加载和旧网格参数已移除。
历史实验使用各自保存的源码快照或 Git 历史提交重现，不能以新默认运行后覆盖旧结果。

## 传播子与密度

默认 `propagator_xi_policy=:match_thermo` 使传播子和外层分布使用同一 ξ。
诊断选项 `:isotropic` 只把传播子上下文置为 ξ=0，外层分布和密度仍用真实 ξ；
可显式提供 `propagator_quark_params`。未给 A 时沿用独立的 A 构造默认值（角度 4 点），
完整生产配置则显式提供已验证的 A，避免把外层角度节点误当作 A 节点。

`number_density` 默认 p32、极角 36、scale=10。也接受显式的成对网格；
有限动量区间必须独立检查尾项。τ 聚合所用外部密度由调用方负责，见 [RelaxationTime](RelaxationTime.md)。

性能、独立收敛验证与复算命令见
[不变量质量输运分析](../../../analysis/relaxtime/invariant_mass_transport_analysis/README.md) 与
[输运采样指南](../../../guides/scripts/transport_sampling_qualification.md)。
