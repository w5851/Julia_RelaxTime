# MesonPropagator 模块 API 文档

## 模块概述

`MesonPropagator` 模块计算3味PNJL模型中的介子传播子，支持一般介子（π、K、σ_π、σ_K）和混合介子（η/η'、σ/σ'）的完整计算。传播子是计算散射振幅和弛豫时间的核心物理量。

**物理背景**: 在随机相位近似(RPA)下，夸克-反夸克对通过单圈图形成介子束缚态。介子传播子描述了这些束缚态的传播行为，其极点位置对应介子质量，留数对应耦合强度。

**在计算链中的位置**:
```
K系数 → 极化函数Π → 介子传播子D → 散射振幅M → 弛豫时间τ
```

## 依赖

- `Constants_PNJL` —— 提供Gell-Mann矩阵（λ₀、λ₈）和夸克味波函数（ψ_u、ψ_d、ψ_s及其共轭）
- `EffectiveCouplings` —— 提供耦合行列式和混合矩阵元素
- `ParticleSymbols` —— 解析夸克味与反粒子标记

## 单位约定

- 有效耦合系数K：fm²
- 极化函数Π：fm⁻²（ComplexF64）
- 耦合矩阵M：fm²（ComplexF64矩阵）
- det_K：fm⁴
- 传播子D：fm²（ComplexF64）

## 各向异性修正

在调用传播子前，用 [`polarization_aniso`](../polarization/PolarizationAniso.md) 计算 `(ReΠ, ImΠ)`。各向同性取 `ξ = 0.0`；各向异性还需按所选处方提供相应的单线积分。简单通道将 `complex(ReΠ, ImΠ)` 传给 `meson_propagator_simple`，无需向传播子另传 `ξ`。

---

## API 参考

下方含 `include` 的示例均从仓库根目录的干净 `julia --project=.` 会话开始。示例常数只用于说明接口。

### 主函数

#### `meson_propagator_simple(meson_type, K_coeffs, Π)`

计算一般介子（π、K、σ_π、σ_K）的传播子。

##### 函数签名

```text
meson_propagator_simple(meson_type::Symbol, K_coeffs::NamedTuple, Π::Complex{T}) where {T<:Real}
```

##### 物理公式

```math
D(q^2)=\frac{2K_\alpha^\pm}{1-4K_\alpha^\pm\Pi(q^2)}.
```

其中 α 为介子通道，± 表示自旋-宇称通道。该 `2/4` 组合与传入的 `Π`
归一化绑定，不能与 neutral `(0,3,8)` 矩阵的 `I-2KΠ` 形式机械混用。

##### 介子类型映射表

| 介子 | 通道 | 夸克组合 | 极化函数 | K系数变量名 |
|------|------|----------|---------|-------------|
| π | P | ūu/d̄d | Π_{uu}^P | `K123_plus` |
| K | P | ūs/d̄s | Π_{us}^P | `K4567_plus` |
| σ_π | S | ūu/d̄d | Π_{uu}^S | `K123_minus` |
| σ_K | S | ūs/d̄s | Π_{us}^S | `K4567_minus` |

##### K系数命名对照表

| 物理符号 | 代码变量名 | 说明 | 对应介子 |
|---------|-----------|------|----------|
| K₀± | `K0_plus/minus` | 单态通道 | η'/σ |
| K₁±=K₂±=K₃± | `K123_plus/minus` | π通道(三个分量相等) | π, a₀ |
| K₄±=K₅±=K₆±=K₇± | `K4567_plus/minus` | K通道(四个分量相等) | K, K₀* |
| K₈± | `K8_plus/minus` | 八重态通道 | η₈, f₀ |
| K₀₈± | `K08_plus/minus` | 混合通道 | η-η'混合 |

**关键映射规则**:
- 赝标量P（π、K）使用K⁺系数（`*_plus`）
- 标量S（σ_π、σ_K）使用K⁻系数（`*_minus`）
- 表中的 `K4567` 是 legacy 聚合接口；在 `phi_u != phi_d` 的 charged-kaon
  背景下它代数对应 `K67`，物理 `K^±` 必须由完整核显式使用 `K45`

##### K系数自动选择逻辑

函数内部根据`meson_type`自动选择正确的K系数，降低调用者使用难度：

| meson_type | 自动选择的K系数 | 物理原因 |
|------------|----------------|----------|
| `:pi` | `K123_plus` | π是赝标量P通道，用K⁺ |
| `:K` | `K4567_plus` | K是赝标量P通道，用K⁺ |
| `:sigma_pi` | `K123_minus` | σ_π是标量S通道，用K⁻ |
| `:sigma_K` | `K4567_minus` | σ_K是标量S通道，用K⁻ |

##### 参数

| 参数 | 类型 | 说明 | 单位 |
|------|------|------|------|
| `meson_type` | `Symbol` | 介子类型（`:pi`, `:K`, `:sigma_pi`, `:sigma_K`） | — |
| `K_coeffs` | `NamedTuple` | 预计算的K系数（通过`EffectiveCouplings.calculate_effective_couplings`获取） | fm² |
| `Π` | `Complex{T}` | 预计算的极化函数（注意：K介子使用Π_{us}，不是Π_{uu}） | fm⁻² |

##### 返回值

返回复数传播子 `D`（单位：fm²）；下方示例取 `T = Float64`。

当分母 `1 - 4KΠ` 的模小于 `PROPAGATOR_DENOM_EPS` 时，实现会给分母加上 `i * PROPAGATOR_DENOM_EPS`。返回的虚部不是衰变宽度本身；提取质量和宽度应使用[介子极点求解](MesonMass.md)。

##### 使用示例

```julia
include("src/relaxtime/RelaxTime.jl")
using .Constants_PNJL: G_fm2, K_fm5
using .EffectiveCouplings: calculate_effective_couplings
using .MesonPropagator: meson_propagator_simple

# 预计算K系数（所有介子共用，批量计算时只需计算一次）
G_u = -0.3  # 以下为接口示例输入，不是自洽求解结果
G_s = -0.2
K_coeffs = calculate_effective_couplings(G_fm2, K_fm5, G_u, G_s)

# 为各通道提供示例极化值，实际计算见下方集成示例
Π_uu_P = 1.0e-5 + 0.0im  # ūu极化函数（赝标量通道）
Π_us_P = 9.0e-6 + 0.0im  # ūs极化函数（赝标量通道）
Π_uu_S = 1.2e-5 + 0.0im  # ūu极化函数（标量通道）
Π_us_S = 1.0e-5 + 0.0im  # ūs极化函数（标量通道）

# 计算不同介子的传播子
D_pi = meson_propagator_simple(:pi, K_coeffs, Π_uu_P)
D_K = meson_propagator_simple(:K, K_coeffs, Π_us_P)  # 注意使用Π_us
D_sigma_pi = meson_propagator_simple(:sigma_pi, K_coeffs, Π_uu_S)
D_sigma_K = meson_propagator_simple(:sigma_K, K_coeffs, Π_us_S)

println("D_π = ", D_pi, " fm²")
println("D_K = ", D_K, " fm²")
println("D_σπ = ", D_sigma_pi, " fm²")
println("D_σK = ", D_sigma_K, " fm²")
```

---

#### `meson_propagator_mixed(det_K, M_matrix, q1, q2, q3, q4, channel)`

计算混合介子（η/η'、σ/σ'）的传播子。

##### 函数签名

```text
meson_propagator_mixed(det_K::Float64, M_matrix::Matrix{ComplexF64},
                      q1::Symbol, q2::Symbol, q3::Symbol, q4::Symbol,
                      channel::Symbol) -> ComplexF64
```

##### 推荐（低分配）签名

从性能角度，mixed 传播子只需要 2×2 对称矩阵 $M$ 的三个独立元素 $(M_{00}, M_{08}, M_{88})$。
代码里提供了对应的重载以避免构造 2×2 矩阵与 `det`/矩阵乘法：

```text
meson_propagator_mixed(det_K::Float64,
                      M00::ComplexF64, M08::ComplexF64, M88::ComplexF64,
                      q1::Symbol, q2::Symbol, q3::Symbol, q4::Symbol,
                      channel::Symbol) -> ComplexF64
```

##### 物理公式

```
D(q²) = [2det(K) / det(M)] × J^T M J'
```

其中：
- det(K)：耦合矩阵行列式（预计算）
- M：2×2耦合矩阵（包含极化函数修正）
- J, J'：流算符向量（由散射过程的味量子数决定）

##### 实现细节（性能优化同步）

本仓库在 mixed 传播子路径上做了几项关键的低分配优化，用于减少 `total_cross_section → scattering_amplitude_squared → total_propagator_mixed` 链路中的热点开销：

1) **显式展开 2×2 行列式与双线性型**

mixed 通道的耦合矩阵 $M$ 是在 $(0,8)$ 基底下的 2×2（数值上按构造为对称矩阵）。
因此：

$$
\det(M) = M_{00} M_{88} - M_{08}^2
$$

同时 $J^T M J'$ 可以用标量显式展开（避免构造矩阵、避免 `det(M)`、避免 `J'`/`J` 的矩阵乘法），这在 Julia 下能显著降低 allocations。

2) **one-hot 味波函数下的流向量计算**

mixed 传播子需要的流向量分量形如 $J_a = \bar\psi\,\lambda_a\,\psi$（$a\in\{0,8\}$）。
在本项目中，味波函数 $\psi_u,\psi_d,\psi_s$（以及反粒子对应）是 one-hot 形式（标准基向量）。
因此 $\bar\psi\,\lambda\,\psi$ 等价于直接取 Gell-Mann 矩阵的某个元素 $\lambda[row,col]$，无需执行 3×3 矩阵乘法。

3) **过程/味解析去字符串化**

为减少热点路径的字符串分配：
- `extract_flavor`/反粒子识别优先走 `Symbol` 分支匹配（`:u/:d/:s/:ubar/:dbar/:sbar`），减少 `string(...)`/`endswith(...)` 触发的分配。
- 相关调用链路中，散射过程解析会优先使用缓存的解析结果（对常见过程键）。

##### 散射道映射表

| 散射道 | 物理过程 | ψ | ψ̄ | ψ' | ψ̄' | 介子四动量 |
|-------|---------|---|---|----|----|----------|
| t道 | q₁+q₂→q₃+q₄(纯夸克) | q1 | q3 | q2 | q4 | q=p₁-p₃ |
| s道 | q₁+q̄₂→q₃+q̄₄(湮灭) | q1 | q2 | q3 | q4 | P=p₁+p₂ |
| u道 | q₁+q₂→q₃+q₄(交叉) | q1 | q4 | q2 | q3 | q=p₁-p₄ |

**场算符的产生/湮灭性质**（关键物理概念）：
- 对于**夸克**：ψ是**湮灭算符**，ψ̄是**产生算符**
- 对于**反夸克**：ψ是**产生算符**，ψ̄是**湮灭算符**
- 判断依据：费曼图中箭头指向顶点为湮灭，离开顶点为产生

**散射过程约束**：
- q1和q3必定是夸克（`:u`, `:d`, `:s`）
- q2和q4要么全为夸克，要么全为反夸克
- t道和u道：纯夸克散射
- s道：夸克-反夸克湮灭

##### 参数

| 参数 | 类型 | 说明 | 单位 |
|------|------|------|------|
| `det_K` | `Float64` | 预计算的耦合矩阵行列式（通过`EffectiveCouplings.coupling_matrix_determinant`获取） | fm⁴ |
| `M_matrix` | `Matrix{ComplexF64}` | 预计算的2×2复数耦合矩阵（通过`calculate_coupling_matrix`获取） | fm² |
| `q1, q2, q3, q4` | `Symbol` | 散射过程q₁+q₂→q₃+q₄的夸克/反夸克类型（`:u`, `:d`, `:s`, `:ubar`, `:dbar`, `:sbar`） | — |
| `channel` | `Symbol` | 散射道类型（`:t`, `:s`, `:u`） | — |

##### 返回值

返回 `ComplexF64`，表示混合介子传播子D（单位：fm²）。

##### 使用示例

```julia
include("src/relaxtime/RelaxTime.jl")
using .Constants_PNJL: G_fm2, K_fm5
using .EffectiveCouplings: calculate_effective_couplings
using .MesonPropagator: meson_propagator_mixed, calculate_coupling_matrix

# 预计算K系数
G_u = -0.3
G_s = -0.2
K_coeffs = calculate_effective_couplings(G_fm2, K_fm5, G_u, G_s)

# 预计算det_K（赝标量通道，用于η/η'）
det_K_P = K_coeffs.det_K_plus

# 预计算极化函数和M矩阵
Π_uu_P = 1.0e-5 + 0.0im
Π_ss_P = 8.0e-6 + 0.0im
M_P = calculate_coupling_matrix(Π_uu_P, Π_ss_P, K_coeffs, :P)

# 计算η/η'传播子（u+d→u+d散射，t道）
D_eta = meson_propagator_mixed(det_K_P, M_P, :u, :d, :u, :d, :t)
println("D_η/η' (t道) = ", D_eta, " fm²")

# 计算η/η'传播子（u+d̅→u+d̅散射，s道）
D_eta_s = meson_propagator_mixed(det_K_P, M_P, :u, :dbar, :u, :dbar, :s)
println("D_η/η' (s道) = ", D_eta_s, " fm²")

# 计算σ/σ'传播子（标量通道）
det_K_S = K_coeffs.det_K_minus
Π_uu_S, Π_ss_S = 1.2e-5 + 0.0im, 7.0e-6 + 0.0im
M_S = calculate_coupling_matrix(Π_uu_S, Π_ss_S, K_coeffs, :S)
D_sigma = meson_propagator_mixed(det_K_S, M_S, :u, :d, :u, :d, :t)
println("D_σ/σ' (t道) = ", D_sigma, " fm²")
```

---

### 辅助函数

#### `calculate_coupling_matrix(Π_uu, Π_ss, K_coeffs, channel)`

计算混合介子传播子所需的2×2复数耦合矩阵M。

##### 函数签名

```text
calculate_coupling_matrix(Π_uu::ComplexF64, Π_ss::ComplexF64, 
                         K_coeffs::NamedTuple, channel::Symbol) -> Matrix{ComplexF64}
```

##### 物理公式

M矩阵元素：
```
M00 = K0 - (4/3) * detK * (Π_uu + 2Π_ss)
M08 = K08 + (4/3) * sqrt(2) * detK * (Π_uu - Π_ss)
M88 = K8 - (4/3) * detK * (2Π_uu + Π_ss)
```

其中±表示通道类型（+为赝标量P，-为标量S）。

实现说明：代码侧的 `calculate_coupling_elements/calculate_coupling_matrix` 会委托给 `EffectiveCouplings.mixing_matrix_elements`，保证 `MesonMass` 与 `MesonPropagator` 共用同一套 (M00,M08,M88) 约定。

##### 参数

| 参数 | 类型 | 说明 | 单位 |
|------|------|------|------|
| `Π_uu` | `ComplexF64` | u/d夸克的极化函数 | fm⁻² |
| `Π_ss` | `ComplexF64` | s夸克的极化函数 | fm⁻² |
| `K_coeffs` | `NamedTuple` | 预计算的K系数 | fm² |
| `channel` | `Symbol` | 通道类型（`:P`为赝标量，`:S`为标量） | — |

##### 返回值

返回 2×2 复数矩阵 `M`。矩阵元素的单位为 fm²，与 `K` 和 `det_K * Π` 一致。

##### 重要修正

M₀₈系数使用`4*sqrt(2)/3` ≈ 1.8856，**不是**4/(3√2) ≈ 0.9428。这是根据公式文档的修正。

##### 使用示例

```julia
# 计算赝标量通道（η/η'）的M矩阵
M_P = calculate_coupling_matrix(Π_uu_P, Π_ss_P, K_coeffs, :P)

# 计算标量通道（σ/σ'）的M矩阵
M_S = calculate_coupling_matrix(Π_uu_S, Π_ss_S, K_coeffs, :S)
```

---

#### `extract_flavor(q)` 和 `get_quark_wavefunction(flavor, is_bar)`

从夸克/反夸克符号中提取味类型并返回对应的波函数（内部辅助函数）。

##### 函数签名

```text
extract_flavor(q::Symbol) -> (Symbol, Bool)
get_quark_wavefunction(flavor::Symbol, is_bar::Bool) -> Union{Vector{Float64}, Matrix{Float64}}
```

##### 参数与返回值

- `extract_flavor(:ubar)` 返回 `(:u, true)`（u味的反夸克）
- `get_quark_wavefunction(:u, false)` 返回列向量 `[1.0, 0.0, 0.0]`
- `get_quark_wavefunction(:u, true)` 返回行向量 `[1.0 0.0 0.0]`（1×3矩阵）

---

#### `calculate_current_vector(q1, q2, channel)`

调用方按散射道选好一对粒子后，函数从这对粒子的味计算流算符向量。`channel` 参数保留在接口中，函数体不依赖它重新配对。

##### 函数签名

```text
calculate_current_vector(q1::Symbol, q2::Symbol, channel::Symbol) -> Vector{Float64}
```

##### 物理公式

```
J = [ψ̄·λ₀·ψ, ψ̄·λ₈·ψ]
```

其中矩阵乘法顺序：ψbar (1×3) × λ (3×3) × ψ (3×1) = 标量。

##### 返回值

返回2×1列向量 J = [J₀, J₈]。

**物理意义**：
- J₀：单态分量
- J₈：八重态分量
- 流算符向量编码了介子的味量子数

---

## Gell-Mann矩阵和味波函数常量

本模块使用`Constants_PNJL`中预定义的常量：

### Gell-Mann矩阵（3×3矩阵）

```text
λ₀  # 味单位矩阵（归一化）
λ₈  # Gell-Mann第8矩阵（u,d对称，s不同）
```

### 夸克味波函数

**列向量**（夸克）：
```text
ψ_u = [1.0, 0.0, 0.0]
ψ_d = [0.0, 1.0, 0.0]
ψ_s = [0.0, 0.0, 1.0]
```

**行向量**（反夸克，1×3矩阵）：
```text
ψbar_u = [1.0 0.0 0.0]
ψbar_d = [0.0 1.0 0.0]
ψbar_s = [0.0 0.0 1.0]
```

反粒子常量的名字用 `bar` 后缀标记，例如 `ψbar_u`。这里的矩阵运算只作用于味空间，不计算 Dirac 旋量迹。

---

## 性能优化建议

同一热力学背景下可复用 `K_coeffs` 及其 `det_K_plus`、`det_K_minus`。改变能量、动量或通道后，要按对应的极化函数重算混合矩阵 `M`，不能只更新最外层的传播子。性能收益应以实际扫描为准。

## 物理约束与注意事项

### 常见错误

1. **K介子极化函数错误**：必须使用Π_{us}，不是Π_{uu}
2. **通道-K系数映射错误**：赝标量P用K⁺，标量S用K⁻（与直觉相反）
3. **M₀₈系数错误**：使用`4*sqrt(2)/3`，不是`4/(3√2)`
4. **散射道映射错误**：未正确根据channel选择场算符对应关系

---

## 与其他模块的集成

### 从单线积分到 π 传播子

本例在固定背景下比较 `ξ = 0.0` 与 `ξ = 0.1`，按一阶处方同步更新两种味道的单线积分、历史耦合输入和赝标量极化函数。使用平衡态凝聚的生产计算应优先参考[有效耦合说明](EffectiveCouplings.md)。

```julia
include("src/relaxtime/RelaxTime.jl")
using .Constants_PNJL: G_fm2, K_fm5
using .RelaxTime.GaussLegendre: gauleg
using .RelaxTime.OneLoopIntegrals: A
using .RelaxTime.OneLoopIntegralsCorrection: A_correction
using .RelaxTime.EffectiveCouplings: calculate_G_from_A, calculate_effective_couplings
using .RelaxTime.PolarizationAniso: polarization_aniso
using .RelaxTime.MesonPropagator: meson_propagator_simple

m_u, m_s, μ = 1.5, 2.5, 0.0
T, Φ, Φbar = 0.75, 0.5, 0.5
nodes, weights = gauleg(0.0, 20.0, 64)
line(m, ξ) = A(m, μ, T, Φ, Φbar, nodes, weights) +
             A_correction(m, μ, T, Φ, Φbar, ξ, nodes, weights)

for ξ in (0.0, 0.1)
    A_u, A_s = line(m_u, ξ), line(m_s, ξ)
    H_u, H_s = calculate_G_from_A(A_u, m_u), calculate_G_from_A(A_s, m_s)
    couplings = calculate_effective_couplings(G_fm2, K_fm5, H_u, H_s)
    re, im_part = polarization_aniso(:P, 0.4, 0.2, m_u, m_u, μ, μ,
                                     T, Φ, Φbar, ξ, A_u, A_u, 0)
    D_pi = meson_propagator_simple(:pi, couplings, complex(re, im_part))
    @assert isfinite(D_pi)
    println((; ξ, D_pi))
end
```

## 已知限制

这里计算的是单圈 RPA 传播子，不包括高阶量子修正。质量、宽度和 Mott 判据分别见 [MesonMass](MesonMass.md) 和 [MottTransition](MottTransition.md)。接口行为见[传播子单元测试](../../../../tests/unit/relaxtime/test_meson_propagator.jl)。
