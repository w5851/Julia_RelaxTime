# PolarizationAniso 模块 API 文档

[PolarizationAniso.jl](../../../../src/relaxtime/PolarizationAniso.jl) 计算 PNJL 介子的赝标量（`:P`）和标量（`:S`）极化函数。各向同性计算也用这个入口，将 `ξ` 设为 `0.0` 即可。旧脚本见[迁移说明](Polarization.md)。

## API 参考

### 函数签名

```text
polarization_aniso(channel::Symbol, k0::Real, k_norm::Real,
                   m1::Real, m2::Real, μ1::Real, μ2::Real,
                   T::Real, Φ::Real, Φbar::Real, ξ::Real,
                   A1_value::Real, A2_value::Real, num_s_quark::Int;
                   b0_direction::Symbol=:aligned)
```

返回二元组 `(ReΠ, ImΠ)`，两项的单位均为 fm⁻²。需要复数时使用 `complex(ReΠ, ImΠ)`。

`Real` 是入口签名，不代表所有底层积分都能处理任意实数类型。非零各向异性修正中，`B0_correction` 除能量参数 `λ` 外的数值参数要求 `Float64`。

| 参数 | 含义 | 单位 |
| --- | --- | --- |
| `channel` | `:P` 或 `:S`，其他符号会抛出 `ArgumentError` | — |
| `k0`、`k_norm` | 外部能量、三动量模长 | fm⁻¹ |
| `m1`、`m2`、`μ1`、`μ2`、`T` | 两条传播线的质量、化学势和体系温度 | fm⁻¹ |
| `Φ`、`Φbar`、`ξ` | Polyakov 圈变量和各向异性参数 | 无量纲 |
| `A1_value`、`A2_value` | 调用方按相同热力学状态和所选处方预先计算的单线积分 | fm⁻² |
| `num_s_quark` | 奇异夸克数；`1` 启用能量对称化，`0` 或 `2` 不启用 | — |

### 计算细节

- 令 `λ = k0 + μ1 - μ2`。当 `num_s_quark == 1` 时，对 `λ` 和 `-k0 + μ1 - μ2` 两个能量点的 `B0` 及其修正分别取平均。翻转的是 `k0`，并非整个 `λ`。
- 仅在 `abs(ξ) > EPS_SEGMENT` 时加入 `B0_correction`，所以负的 `ξ` 也能触发修正。此判断不会替调用方重算单线积分。只改变 `k0` 和 `k_norm` 时可以复用单线积分；改变 `ξ` 时应核对单线积分的处方。
- `b0_direction` 接受 `:aligned`（默认）和 `:sphere_average`。后者只对有限动量两线圈的显式线性占据修正取球面方向平均，将角核 `x²/(Ax+B)` 替换为 `1/[3(Ax+B)]`，并非对散射振幅平方取平均。在 `k_norm = 0` 或 `ξ = 0` 时两种处方一致。`TotalPropagator` 与 `MesonMass` 从 `thermo_params.b0_direction` 读取此选择，未指定则用 `:aligned`。
- `polarization_aniso` 不接收 `rtol` 或 `atol`。单线积分的节点、权重和修正见 [OneLoopIntegrals](../../integrals/OneLoopIntegrals.md) 和 [OneLoopIntegralsCorrection](../../integrals/OneLoopIntegralsAniso.md)。

### 宽度与复数能量

`polarization_with_width` 在 `k0` 后增加位置参数 `gamma`（fm⁻¹）。`polarization_complex` 用 `p0` 替换 `k0`，按 `k0 = real(p0)`、`gamma = 2 * imag(p0)` 调用前者。两者都接受 `b0_direction`，保留实能量的 `B0` 积分路径，不做完整的复能量解析延拓。

## 使用示例

从仓库根目录启动 `julia --project=.`。下面用 `A + A_correction` 演示一阶修正；`ξ = 0.0` 时修正为零。文件 `OneLoopIntegralsAniso.jl` 定义的模块名是 `OneLoopIntegralsCorrection`。

```julia
include("src/relaxtime/RelaxTime.jl")
using .RelaxTime.GaussLegendre: gauleg
using .RelaxTime.OneLoopIntegrals: A
using .RelaxTime.OneLoopIntegralsCorrection: A_correction
using .RelaxTime.PolarizationAniso: polarization_aniso

nodes, weights = gauleg(0.0, 20.0, 128)
T, Φ, Φbar = 0.15, 0.2, 0.2
m1, m2, μ1, μ2 = 0.30, 0.35, 0.10, 0.05
line(m, μ, ξ) = A(m, μ, T, Φ, Φbar, nodes, weights) +
                A_correction(m, μ, T, Φ, Φbar, ξ, nodes, weights)

for ξ in (0.0, 0.1, -0.1)
    A1, A2 = line(m1, μ1, ξ), line(m2, μ2, ξ)
    for channel in (:P, :S)
        re, im_part = polarization_aniso(channel, 0.4, 0.2, m1, m2, μ1, μ2,
                                         T, Φ, Φbar, ξ, A1, A2, 0)
        @assert isfinite(re) && isfinite(im_part)
        println((; channel, ξ, Π=complex(re, im_part)))
    end
end
```

示例只检查两个通道能否返回有限值。宽度、复数能量等行为见[极化单元测试](../../../../tests/unit/relaxtime/test_polarization_aniso.jl)。

## 更新日志

- **v0.1.0 (2025-11-10)**：初始撰写 PolarizationAniso API 文档，覆盖函数签名、参数说明、各向异性物理意义与示例。
