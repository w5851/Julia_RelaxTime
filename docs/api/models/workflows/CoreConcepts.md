# Models 工作流职责核心

本文档面向需要理解 `Models` 工作流边界的读者，解释公开入口、物理计算层与输运 provider 之间的职责分工。

## 为什么需要单独的 workflow 主题

`src/models/entrypoints.jl` 汇总工作流调用入口。调用方从 `Models` 开始，workflow 子模块和参数适配器留在实现层。

因此，这个主题说明公开入口如何连接平衡态求解、介子后处理和输运积分。

## 计算边界

### 1. Models 工作流入口

这一层是大多数用户真正该调用的入口：

- `solve_gap_and_transport`
- `solve_transport_from_equilibrium`
- `solve_gap_and_meson_point`
- `solve_meson_point_from_equilibrium`

它们的共同特征：

- 面向完整任务闭环，而不是单个局部算法
- 从 `Models` 聚合入口直接可用
- 返回可继续消费的结构化结果，而不是只暴露底层中间量

## 输运 workflow 的边界

transport workflow 的实现位于 [src/models/workflow_apps/TransportWorkflow.jl](../../../../src/models/workflow_apps/TransportWorkflow.jl#L1)。

应重点理解三层输入：

- 平衡层：`T_fm`、`mu_fm`、`xi`、`seed_state`、`solver_kwargs`
- τ 计算层：`compute_tau`、`K_coeffs`、`tau_kwargs`
- 输运层：`tau`、`transport_kwargs`、`prefer_energy_aniso`

这解释了为什么 `Models.solve_gap_and_transport` 和 `Models.solve_transport_from_equilibrium` 需要并存：

- 前者负责完整闭环
- 后者负责复用已有平衡态，避免重复求解

### Provider 桥接边界

`Models` 内部的 provider helper 包括：

- `transport_provider`
- `TransportProvider`
- `prepare_transport_provider`

但它们的主题角色并不是“再提供一层业务入口”，而是把 `Models` 平衡态结果桥接到 transport 积分层可消费的 provider 契约。

因此：

- 这些 helper 属于实现边界，不是稳定 workflow 入口；
- 具体字段、回退规则、`prefer_energy_aniso` 路径与 `ctx` 语义，主说明放在 `../../relaxtime/transport/CoreConcepts.md`；
- workflow 页只保留“何时需要 provider、provider 如何在 workflow 中被预备”的桥接说明。

## meson workflow 的边界

meson workflow 的实现位于 [src/models/workflow_apps/MesonMassWorkflow.jl](../../../../src/models/workflow_apps/MesonMassWorkflow.jl#L1)。

其职责是把：

- 平衡态求解
- 介子质量/宽度求解
- Mott 阈值与 gap 计算

串联成一个单点工作流。

这个入口的价值主要在于：

- 统一返回 `equilibrium`、`quark_params`、`thermo_params`
- 在多个 meson 通道之间复用状态
- 将“物理通道扫描”组织成可直接消费的结果字典

`solve_meson_point_from_equilibrium` 是同一职责边界内的 adapter。它消费已经求解
完成的 `SolverResult`，只执行 meson mass / width / Mott 后处理，不重新运行 gap
solver。这样 `FixedMu`、`FixedAsymmetricRho` 等不同 equilibrium source 可以进入
同一套 meson point 与 density 后处理，而不需要脚本层重组 `QuarkParams`、
`ThermoParams` 或介子根求解。

## 禁止抽象清单（Gate B 守卫）

为保证“接口同构、内核异构”，以下做法在 Models workflow 层明确禁止：

- 使用一个 flag-heavy 的超大函数覆盖全部模型内核分支。
- 以统一命名/目录为理由删除模型特有物理语义或参数。
- 以临时 shim 长期替代正式迁移路径且无明确移除点。
- 在 workflow 适配层引入模型核心方程重写（应留在各模型 `core/`）。

允许的统一化范围：

- 统一入口签名与错误语义。
- 统一参数归一化边界。
- 统一 unit/integration/regression 模板与验收矩阵。
