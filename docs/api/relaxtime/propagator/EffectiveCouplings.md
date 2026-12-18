# EffectiveCouplings 模块 API 文档

## 模块概述

`EffectiveCouplings` 模块计算3味PNJL模型中的有效耦合常数。这些耦合系数是介子传播子计算的核心输入，由原始耦合常数（G、K）和夸克凝聚函数（通过单圈积分 A 计算）共同决定。物理基本量是 `phi_f = <bar q_f q_f>`；旧接口中的 `G_u/G_s` 只是 `H_f=-phi_f` 的历史 helper 命名。

**物理背景**: 在随机相位近似(RPA)下，夸克-反夸克对形成的介子传播子由有效耦合系数 K_α^± 描述。这些系数编码了不同味道通道（单态、八重态）和自旋-宇称通道（标量S、赝标量P）的相互作用强度。

**在计算链中的位置**:
```
A函数(T,μ,m) → phi_f → H_f=-phi_f（旧适配层）→ K系数 → 介子传播子D → 散射振幅M → 弛豫时间τ
```

若平衡态已经提供 `phi_f`，推荐直接走 `calculate_effective_couplings_from_phi`；
上面的 `A_f → H_f` 仅保留给没有凝聚值的历史调用者。

## 依赖

在仓库根目录执行 `julia --project=.`，先运行以下代码一次。后面的示例按顺序共享这些导入；示例参数仅用于演示接口，不是平衡态解或数值基线。

```julia
include("src/relaxtime/RelaxTime.jl")
using .Constants_PNJL: G_fm2, K_fm5, ħc_MeV_fm
using .RelaxTime.GaussLegendre: gauleg
using .RelaxTime.OneLoopIntegrals: A
using .RelaxTime.OneLoopIntegralsCorrection: A_aniso
using .RelaxTime.EffectiveCouplings: calculate_G_from_A, calculate_effective_couplings,
                                     calculate_effective_couplings_from_phi,
                                     coupling_matrix_determinant
```

- `Constants_PNJL` —— 提供原始耦合常数 G_fm2、K_fm5
- `OneLoopIntegrals` —— 提供各向同性A函数
- `OneLoopIntegralsCorrection` —— 提供各向异性单线积分（源码文件 `OneLoopIntegralsAniso.jl`）

## 单位约定

- 原始耦合常数：G (fm²)、K (fm⁵)
- 单圈积分：A_f (fm⁻²)
- 物理夸克凝聚：phi_f (fm⁻³)
- 历史 helper：H_f=-phi_f，API 参数名仍为 G_u/G_s (fm⁻³)
- 有效耦合系数：K_α^± (fm²)
- 耦合矩阵行列式：det K (fm⁴)
- 乘积 `K H_f`：fm²

---

## API 参考

### `calculate_G_from_A(A_f, m_f; Nc=3)`

从单圈积分 A 函数计算历史 helper `H_f=-phi_f`。函数名和返回变量名保留旧 API 兼容性；完整 KMT 后端应直接使用已经得到的 `phi_f`。

#### 函数签名

```text
calculate_G_from_A(A_f::Real, m_f::Real; Nc::Int=3)
```

#### 物理公式

```
phi_f = N_c / (4π²) × m_f × A_f(T, μ)
H_f = -phi_f = -N_c / (4π²) × m_f × A_f(T, μ)
```

其中 A_f 由 `OneLoopIntegrals.A` 或 `OneLoopIntegralsCorrection.A_aniso` 计算。

#### 参数

| 参数 | 类型 | 说明 | 单位 | 默认值 |
|------|------|------|------|--------|
| `A_f` | `Real` | 单圈积分 A 函数的值 | fm⁻² | — |
| `m_f` | `Real` | 该味夸克质量 | fm⁻¹ | — |
| `Nc` | `Int` | 色数（QCD中固定为3） | 无量纲 | 3 |

#### 返回值

返回历史 helper `H_f=-phi_f`（单位：fm⁻³）。

**物理意义**:
- `phi_f` 描述温度和密度下的夸克凝聚；`H_f` 只是其相反数
- 手征对称破缺时 `phi_f` 与 `H_f` 均非零
- 高温极限（T → ∞）时 `phi_f,H_f → 0`（手征对称恢复）

#### 量纲关系

数值取决于质量、化学势、Polyakov 背景、截断和积分节点，不在 API 文档中固定“典型值”。量纲关系为：

| 量 | 单位 | 关系 |
|------|------|------|
| `A_f` | fm⁻² | 单圈动量积分 |
| `phi_f` | fm⁻³ | `N_c*m_f*A_f/(4π²)` |
| `H_f`（旧参数名 `G_f`） | fm⁻³ | `-phi_f` |

单参数 `calculate_G_from_A(A_f)` 会抛出 `ArgumentError`。带质量的调用见下方[双味示例](#双味示例)。

---

### `calculate_effective_couplings_from_phi(G, K, phi_l, phi_s)`

旧 `u=d` 有效耦合接口的 `phi` 原生适配层。它直接使用已经由平衡态求解得到的
轻味凝聚 `phi_l`（旧接口中的共同 `u/d` 投影）和奇异味凝聚 `phi_s`，不重新计算
`A_f`，也不把 `H_f=-phi_f` 暴露为新的物理输入。

```text
calculate_effective_couplings_from_phi(
    G::Real, K::Real, phi_l::Real, phi_s::Real,
) -> NamedTuple
```

该函数与
`calculate_effective_couplings(G, K, -phi_l, -phi_s)`
保持纯代数等价，并返回相同的 `K0/K123/K4567/K8/K08/det_K` 字段。它不是完整的
非对称 KMT 核：在 `phi_u != phi_d` 时，旧 `K4567` 仍只对应 `K67`，物理
`K^±` 必须使用 `MesonInteractionKernel` 的 `K45`。

```julia
phi_u = -0.30  # fm⁻³；作为旧 u/d 对称投影的 phi_l
phi_s = -0.10  # fm⁻³
K_coeffs = calculate_effective_couplings_from_phi(G_fm2, K_fm5, phi_u, phi_s)
```

在分析 runtime 中，若 `quark_params` 额外携带
`phi=(u=..., d=..., s=...)`，`MesonDensity` 会优先使用该适配层；没有 `phi` 字段
的旧 `m,mu,A` 输入仍保留原有 `calculate_G_from_A` 回退路径。

---

### `calculate_effective_couplings(G, K, G_u, G_s)`

计算10个有效耦合系数 K_α^±，用于介子传播子计算。

#### 函数签名

```text
calculate_effective_couplings(G::Real, K::Real,
                               G_u::Real, G_s::Real) -> NamedTuple
```

#### 物理公式

```
K₀±    = G ∓ (1/3)K(2H_u + H_s)         # 单态通道
K₁₂₃± = G ± (1/2)KH_s                  # π介子通道
K₄₅₆₇± = G ± (1/2)KH_u                 # 旧合并 K 通道
K₈±    = G ± (1/6)K(4H_u - H_s)        # 八重态通道
K₀₈±   = ±(1/6)√2 K(H_u - H_s)          # 混合通道
```

**符号约定**:
- `+`: 赝标量通道（P，自旋0负宇称）
- `-`: 标量通道（S，自旋0正宇称）
- `H_u`（API 参数名 `G_u`）和 `H_s`（API 参数名 `G_s`）的单位均为 fm⁻³
- 旧公式假设 u/d 味道简并；完整非对称核应分别使用 `phi_u`、`phi_d`、`phi_s`

#### 参数

| 参数 | 类型 | 说明 | 单位 | 典型值 |
|------|------|------|------|--------|
| `G` | `Real` | 四夸克相互作用耦合常数 | fm² | 由模型配置给定 |
| `K` | `Real` | 't Hooft六夸克相互作用耦合常数 | fm⁵ | 由模型配置给定 |
| `G_u` | `Real` | 历史 helper `H_u=-phi_u` | fm⁻³ | 由 A 与 `m_u` 计算 |
| `G_s` | `Real` | 历史 helper `H_s=-phi_s` | fm⁻³ | 由 A 与 `m_s` 计算 |

#### 返回值

返回 12 个字段的 `NamedTuple`：

- `K0`、`K123`、`K4567`、`K8`、`K08` 各有 `_plus`（赝标量）和 `_minus`（标量）两个字段，单位为 fm²。
- `det_K_plus`、`det_K_minus` 是按通道预计算的行列式，单位为 fm⁴。

#### 物理意义详解

**味道通道分类**:

| 通道 | SU(3)表示 | 对应介子（P通道） | 对应介子（S通道） |
|------|-----------|------------------|------------------|
| K₀ | 单态 | η₀ (η') | σ, f₀(500) |
| K₁₂₃ | 三重态 | π⁰, π± | a₀(980) |
| K₄₅₆₇ | 旧接口合并的四重态 | K⁰, K±, K̄⁰（`u≠d` 时不应视为单一耦合） | K₀*(1430) |
| K₈ | 八重态 | η₈ | f₀(980) |
| K₀₈ | 混合 | η-η' 混合 | σ-f₀ 混合 |

**零修正检验**：取 `K = 0` 或同时令 `H_u = H_s = 0` 时，`K0`、`K123`、`K4567`、`K8` 的两个分量都等于 `G`，而混合项 `K08` 的两个分量都为零。这个代数检验不要求在给定温度下求解手征相变。

#### 非对称背景下的通道映射

`calculate_effective_couplings` 是旧的 u/d 简并接口。令
`H_f=-phi_f`，则其代数映射为：

| 旧字段/通道 | 完整 KMT 后端 | 适用的物理通道 |
|---|---|---|
| `K123` | `K12` | `pi^±` |
| `K4567`（使用 `H_u`） | `K67` | `K^0/\bar K^0`（d-s spectator） |
| — | `K45` | `K^±`（u-s charged channel） |

因此在 `phi_u=phi_d` 时 `K45=K67=K4567`，旧接口与完整后端相容；
在 `phi_u≠phi_d` 时，旧 `K4567` 不应直接标注为 charged `K^±` 的耦合。
现有旧函数签名保持不变，迁移到非对称生产路线时应改用
`MesonInteractionKernel.charged_coupling(kernel, :K45, :P/:S)`。

**SU(3)对称检验**:

当 `H_u = H_s`（等价于 `phi_u = phi_s` 的三味对称）时：

```
K₁₂₃± = K₄₅₆₇± = K₈±     # 味道简并
K₀₈± = 0                   # 无混合
```

#### 双味示例

```julia
T, μ = 150.0 / ħc_MeV_fm, 0.0
m_u, m_s = 300.0 / ħc_MeV_fm, 500.0 / ħc_MeV_fm
Φ, Φbar = 0.5, 0.5
nodes_p, weights_p = gauleg(0.0, 20.0, 64)
A_u = A(m_u, μ, T, Φ, Φbar, nodes_p, weights_p)
A_s = A(m_s, μ, T, Φ, Φbar, nodes_p, weights_p)
H_u = calculate_G_from_A(A_u, m_u)
H_s = calculate_G_from_A(A_s, m_s)
K_coeffs = calculate_effective_couplings(G_fm2, K_fm5, H_u, H_s)
from_phi = calculate_effective_couplings_from_phi(G_fm2, K_fm5, -H_u, -H_s)
@assert all(k -> isapprox(K_coeffs[k], from_phi[k]), keys(K_coeffs))
println(K_coeffs)
```

#### 各向异性场景

沿用上面的质量和热力学参数。`A_aniso` 的动量和角度节点、权重均为位置参数；两种味道需要使用同一套处方。已有平衡态凝聚时优先使用 `calculate_effective_couplings_from_phi`，无需从单线积分反推。

```julia
ξ = 0.25
nodes_x, weights_x = gauleg(-1.0, 1.0, 32)
aniso_line(m) = A_aniso(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p, nodes_x, weights_x)
H_u_aniso = calculate_G_from_A(aniso_line(m_u), m_u)
H_s_aniso = calculate_G_from_A(aniso_line(m_s), m_s)
K_aniso = calculate_effective_couplings(G_fm2, K_fm5, H_u_aniso, H_s_aniso)
```

---

### `coupling_matrix_determinant(K0, K8, K08)`

计算混合介子传播子所需的耦合矩阵行列式。

#### 函数签名

```text
coupling_matrix_determinant(K0::Real, K8::Real, K08::Real)
```

三个参数的单位为 fm²，返回 `K0 * K8 - K08^2`，单位为 fm⁴。`calculate_effective_couplings` 的返回值已含两个通道的行列式，可直接使用：

```julia
@assert K_coeffs.det_K_plus ≈ coupling_matrix_determinant(
    K_coeffs.K0_plus, K_coeffs.K8_plus, K_coeffs.K08_plus)
@assert K_coeffs.det_K_minus ≈ coupling_matrix_determinant(
    K_coeffs.K0_minus, K_coeffs.K8_minus, K_coeffs.K08_minus)
```

该接口只计算耦合矩阵的行列式，不检查其符号，也不直接定位极点。混合传播子还依赖极化函数和下述矩阵 `M`，见 [MesonPropagator](MesonPropagator.md)。

---

### `mixing_matrix_elements(Π_uu, Π_ss, K_coeffs, channel)`

构造混合介子（η/η′ 或 σ/σ′）传播子/极点方程所需的 2×2 对称矩阵元素 (M00, M08, M88)。

#### 函数签名

```text
mixing_matrix_elements(Π_uu::ComplexF64, Π_ss::ComplexF64,
                       K_coeffs::NamedTuple, channel::Symbol) -> NamedTuple
```

#### 约定

- `channel = :P`：赝标量通道（使用 `K*_plus` 与 `det_K_plus`）
- `channel = :S`：标量通道（使用 `K*_minus` 与 `det_K_minus`）

#### 公式

```
M00 = K0 - (4/3) * detK * (Π_uu + 2Π_ss)
M08 = K08 + (4/3) * sqrt(2) * detK * (Π_uu - Π_ss)
M88 = K8 - (4/3) * detK * (2Π_uu + Π_ss)
```

#### 返回值

返回 `NamedTuple`：`(M00, M08, M88, det_K)`。

---

## 注意事项与最佳实践

- **单位换算**：能量从 MeV 换成 fm⁻¹ 时除以 `ħc_MeV_fm`。四夸克耦合从 MeV⁻² 换成 fm² 则要乘以 `ħc_MeV_fm^2`，六夸克耦合从 MeV⁻⁵ 换成 fm⁵ 要乘以 `ħc_MeV_fm^5`。直接使用 [Constants_PNJL](../../../../src/Constants_PNJL.jl) 的 `G_fm2` 和 `K_fm5` 时，不要再换算。
- **参数自洽**：物理计算应使用同一模型、截断和热力学背景下的有效质量、凝聚与 Polyakov 圈。扫描温度或化学势后，不能沿用旧状态的凝聚或有效耦合。
- **检查方式**：优先检查代数恒等式，而非把示例数值或单组参数下的通道大小关系当作通用阈值。例如，令六夸克耦合为零：

```julia
zero_K = calculate_effective_couplings(G_fm2, 0.0, H_u, H_s)
@assert zero_K.K0_plus == zero_K.K0_minus == G_fm2
@assert zero_K.K08_plus == zero_K.K08_minus == 0.0
@assert zero_K.det_K_plus ≈ G_fm2^2
```

## 参考文档

- [有效耦合推导](../../../reference/formula/relaxtime/couplings/EffectiveCoupling_K_FromA.md) 和[源码](../../../../src/relaxtime/EffectiveCouplings.jl)
- 单线积分：[各向同性](../../integrals/OneLoopIntegrals.md)、[各向异性](../../integrals/OneLoopIntegralsAniso.md)
- 下游调用：[介子传播子](MesonPropagator.md)、[散射振幅](../scattering/ScatteringAmplitude.md)

---

## 版本历史

**v1.0** (2025-11-14)
- ✅ 实现 `calculate_G_from_A` 函数
- ✅ 实现 `calculate_effective_couplings` 函数
- ✅ 实现 `coupling_matrix_determinant` 辅助函数
- ✅ 完整的文档字符串和使用示例
- ✅ 支持各向异性场景

## 测试覆盖

[有效耦合单元测试](../../../../tests/unit/relaxtime/test_effective_couplings.jl)覆盖 `K = 0` 极限、SU(3) 味道简并、标准参数下的 `det K` 正定性，以及温度和化学势扫描。
