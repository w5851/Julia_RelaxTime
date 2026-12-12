# 连续热平均输运：验收数据来源

本族检验给定 PNJL 物理处方下的数值积分。测试读取两个固定目标：[12 点主面板](../../../targets/relaxtime/reference/invariant_mass_transport_v1.csv)和[额外的混合 η 阈值点](../../../targets/relaxtime/reference/invariant_mass_mixed_threshold_v1.csv)。完整误差、求积参数和复算命令见[计算报告](../../../../../../docs/analysis/relaxtime/invariant_mass_transport_analysis/README.md)。

## 提取规则

- 每行对应独立实验室系热积分的加密档 `*_steady.json`。从该记录取坐标、分支、`masses[1]`（Julia 下标）和九个 `observables`，保留原始 Float64 值，不使用候选输出来生成目标。原始目录为 `data/outputs/working/transport_e2e_20261209/oracle_dense1` 及 `mixed_1211d_oracle_dense`。相应参考档分别为 `oracle` 和 `mixed_1211d_oracle`。
- `profile` 填要验证的生产 profile；参考始终使用与之匹配的 A 处方、圈方向和相对速度。普通档和加密档的热积分与生产算法独立，散射物理、能隙及隐式热力学公式同源。旧 p128 事件求积仅作交叉检查。
- T、μB 用 MeV（传入 workflow 的是 μB/3），ξ 无量纲。轻夸克质量用 fm⁻¹，六种 τ 用 fm；η/s、ζ/s、σ/T 无量纲。`stable` 选择合格根中自由能较低的一支；`high` 和 `low` 是同一共存坐标的两个明确质量分支。
- [自动验证](../../../../relaxtime/test_invariant_mass_transport_panel.jl)要求 17 道率完整、非负，能隙残差和导数基态残差均 ≤10⁻⁹，导数锁定所选分支。六种 τ 和三个末端量逐项要求 `abs(actual/reference - 1) < 0.001`。这个容差来自端到端精度要求；旧 p48 的复现承诺继续由其冻结回归维护。

原始点文件和 profile 的 SHA-256 见 [run_identity.json](../../../../../../docs/analysis/relaxtime/invariant_mass_transport_analysis/run_identity.json)；混合阈值点、参考算法和两个目标文件的身份见 [verification.json](../../../../../../docs/analysis/relaxtime/invariant_mass_transport_analysis/verification.json)。
