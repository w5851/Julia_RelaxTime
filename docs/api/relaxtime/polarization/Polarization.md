# Polarization：各向同性旧接口迁移

各向同性和各向异性计算现在都使用 [PolarizationAniso](PolarizationAniso.md)。旧脚本不再单独加载 `Polarization.jl`。

迁移 `polarization(...)` 调用时：

1. 从仓库根目录加载 `src/relaxtime/RelaxTime.jl`，从 `.RelaxTime.PolarizationAniso` 导入 `polarization_aniso`。
2. 在 `Φbar` 和 `A1_value` 之间插入位置参数 `0.0`（即 `ξ`），其余参数顺序不变。两个单线积分取各向同性值。
3. 返回值仍按 `(ReΠ, ImΠ)` 解包，两个分量的单位均为 fm⁻²。

[可运行示例](PolarizationAniso.md#使用示例)中的 `ξ = 0.0` 分支同时展示赝标量和标量通道。

## 更新日志

- **v0.2.0 (2025-11-04)**：新增 `num_s_quark` 参数说明及使用建议。
- **v0.1.0 (2025-11-04)**：初始撰写 Polarization API 文档，覆盖函数签名、参数说明与示例。