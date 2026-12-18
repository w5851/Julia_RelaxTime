# OneLoopIntegralsAniso 模块 API 文档

## 模块概述

`OneLoopIntegralsAniso` 模块（正式名称为 `OneLoopIntegralsCorrection`）提供动量各向异性情况下的单圈积分修正计算。主要入口如下：
1. **一阶修正函数**：`A_correction` 和 `B0_correction`，计算各向异性参数 ξ 的一阶修正项
2. **完整各向异性函数**：`A_aniso`，直接计算包含 Romatschke-Strickland (RS) 分布的完整积分
3. **可选角约化函数**：`A_aniso_reduced`，用解析角权重把同一完整 RS 热项降为一维径向积分

本模块实现依据 `docs/reference/formula/relaxtime/integrals/OneLoopIntegral_A_Aniso_Collinear.md`、`docs/reference/formula/relaxtime/integrals/OneLoopIntegral_B0_Aniso_General.md` 等公式文档，适用于重离子碰撞等非平衡系统的早期动力学研究。

## 依赖

- `OneLoopIntegrals` —— 各向同性基础积分（内部依赖）
- `PNJLQuarkDistributions_Aniso` —— 各向异性夸克分布函数
- `GaussLegendre` —— 高斯-勒让德节点生成

## 单位约定

遵循项目统一的自然单位制 (ℏ = c = 1)：

- 所有动力学参数（`m`, `μ`, `T`, `λ`, `k`）单位为 fm⁻¹
- 各向异性参数 `ξ` 为无量纲（典型取值范围 0~0.5）
- `A_correction`、`A_aniso`、`A_aniso_ward` 和 `A_aniso_reduced` 返回值单位：fm⁻²
- `B0_correction` 返回值 `(real_part, imag_part)` 无量纲

## 变分匹配与方向平均

`A_aniso_ward(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p, nodes_cos, weights_cos)`
把 RS 热项的分母改为 `sqrt(m^2+p^2*(1+ξ*cos^2θ))`，真空积分仍使用普通
`sqrt(m^2+p^2)` 和模型 Λ。`AFieldBuilder` 的 `a_method=:ward_matched` 调用此函数。
该 A 与耦合共同使用时匹配变分凝聚和静态软 pion 关系；有限动量 B0 仍保持普通在壳色散。

`B0_correction(...; b0_direction=:sphere_average)` 对显式一阶占据修正的方向平均
使用极角余弦平方的球面平均值 `1/3`。默认 `:aligned` 保留历史共轴修正。
平均发生在圈函数中、在传播子和散射振幅平方构造之前。
完整配置和代表点对照见 [TransportSamplingProfiles](../relaxtime/transport/TransportSamplingProfiles.md)。

---

## 函数使用指南

### 一阶修正与完整计算

- `A + A_correction` 保留到 `ξ` 的一阶。仅改变 `ξ` 时可复用 `A`，但不能复用修正项。
- `A_aniso` 已包含完整 RS 占据的贡献，不能再加一次 `A`。一阶近似的适用范围取决于热力学背景和所需精度，可在相同节点上与它对照。

以下示例按顺序运行。从仓库根目录启动 `julia --project=.`，先加载一次依赖：

```julia
include("src/relaxtime/RelaxTime.jl")
using .RelaxTime.GaussLegendre: gauleg
using .RelaxTime.OneLoopIntegrals: A, B0
using .RelaxTime.OneLoopIntegralsCorrection: A_correction, A_aniso, B0_correction
```

---

## API 参考

### `A_correction(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p)`

计算单传播子积分 A 在动量各向异性下的**一阶修正项**。此函数返回的是 ξ 的线性响应，需与各向同性项 `A(m, μ, T, Φ, Φbar, nodes_p, weights_p)` 相加才得到一阶近似。

#### 函数签名

```text
A_correction(m::Float64, μ::Float64, T::Float64, Φ::Float64, Φbar::Float64,
             ξ::Float64, nodes_p::Vector{Float64}, weights_p::Vector{Float64}) -> Float64
```

#### 参数

| 参数 | 类型 | 说明 | 单位 | 典型值 |
|------|------|------|------|--------|
| `m` | `Float64` | 夸克有效质量 | fm⁻¹ | 0.2-0.4 |
| `μ` | `Float64` | 夸克化学势 | fm⁻¹ | 0-0.3 |
| `T` | `Float64` | 温度 | fm⁻¹ | 0.1-0.3 |
| `Φ` | `Float64` | Polyakov 圈参数 | 无量纲 | 0-1 |
| `Φbar` | `Float64` | 共轭 Polyakov 圈参数 | 无量纲 | 0-1 |
| `ξ` | `Float64` | 各向异性参数（0 表示各向同性） | 无量纲 | 0-0.5 |
| `nodes_p` | `Vector{Float64}` | 动量积分节点 | fm⁻¹ | 由 `gauleg(0, 20, 64)` 生成 |
| `weights_p` | `Vector{Float64}` | 动量积分权重 | fm⁻¹ | 与 `nodes_p` 配套 |

#### 返回值

返回 `Float64`，即 A 的一阶修正项 ΔA₁(ξ)。

#### 物理意义

记 `E = sqrt(p² + m²)`，导数对能量本身求取。[分布函数实现](../../../src/QuarkDistribution_Aniso.jl) 在一阶使用

```math
f^{\text{aniso}} \approx f^0 + \frac{\xi (p\cos\theta)^2}{2E} \frac{df^0}{dE}.
```

[单线积分实现](../../../src/relaxtime/OneLoopIntegralsAniso.jl) 保留普通在壳分母，完成角平均后得到

```math
\Delta A_1 = \frac{4}{3} \int dp \, \frac{p^2}{E}
 \frac{\xi p^2}{2E} \left(\frac{df_q}{dE} + \frac{df_{\bar q}}{dE}\right).
```

#### 数值实现要点

- 使用高斯-勒让德积分对动量 p 求积
- 角度项 `(cosθ)²` 的平均值为 1/3（已解析处理）
- ξ=0 时应严格返回 0（可用于验证实现正确性）
- 线性性质：`A_correction(2ξ) / A_correction(ξ) ≈ 2.0`（小 ξ 时）

#### 使用示例

```julia
# 生成积分节点
nodes_p, weights_p = gauleg(0.0, 20.0, 64)

# 物理参数
m = 0.3      # fm⁻¹
μ = 0.1      # fm⁻¹
T = 0.15     # fm⁻¹
Φ = 0.2
Φbar = 0.2
ξ = 0.1      # 小各向异性

# 计算各向同性项和修正项
A_iso = A(m, μ, T, Φ, Φbar, nodes_p, weights_p)
ΔA = A_correction(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p)
A_total = A_iso + ΔA

println((; A_iso, ΔA, A_total))  # fm⁻²
```

---

### `A_aniso(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p, nodes_cosθ, weights_cosθ)`

计算单传播子积分 A 在动量各向异性下的**完整形式**，使用 Romatschke-Strickland 分布函数直接积分，无需一阶近似。

#### 函数签名

```text
A_aniso(m::Float64, μ::Float64, T::Float64, Φ::Float64, Φbar::Float64,
        ξ::Float64, nodes_p::Vector{Float64}, weights_p::Vector{Float64},
        nodes_cosθ::Vector{Float64}, weights_cosθ::Vector{Float64}) -> Float64
```

#### 参数

| 参数 | 类型 | 说明 | 单位 | 典型值 |
|------|------|------|------|--------|
| `m` | `Float64` | 夸克有效质量 | fm⁻¹ | 0.2-0.4 |
| `μ` | `Float64` | 夸克化学势 | fm⁻¹ | 0-0.3 |
| `T` | `Float64` | 温度 | fm⁻¹ | 0.1-0.3 |
| `Φ` | `Float64` | Polyakov 圈参数 | 无量纲 | 0-1 |
| `Φbar` | `Float64` | 共轭 Polyakov 圈参数 | 无量纲 | 0-1 |
| `ξ` | `Float64` | 各向异性参数 | 无量纲 | 0-1 |
| `nodes_p` | `Vector{Float64}` | 动量积分节点 | fm⁻¹ | 由 `gauleg(0, 20, 64)` 生成 |
| `weights_p` | `Vector{Float64}` | 动量积分权重 | fm⁻¹ | - |
| `nodes_cosθ` | `Vector{Float64}` | 角度积分节点（cosθ ∈ [-1, 1]） | 无量纲 | 由 `gauleg(-1, 1, 32)` 生成 |
| `weights_cosθ` | `Vector{Float64}` | 角度积分权重 | 无量纲 | - |

#### 返回值

返回 `Float64`，即完整各向异性修正下的 A 积分值，可直接使用，无需额外叠加各向同性项。

#### 物理意义

使用完整的 RS 分布函数：
```math
f^{\text{RS}}(p, \theta) = f^0\left( \sqrt{p^2 + m^2 + \xi (p\cos\theta)^2} \right)
```

计算：
```math
A_{\text{aniso}} = 2 \int_0^\infty dp \int_{-1}^{1} d(\cos\theta) \, p^2 \frac{1}{E_{\text{kin}}} \left[ f_q^{\text{RS}} + f_{\bar{q}}^{\text{RS}} \right] - A_{\text{const}}
```

其中：
- $E_{\text{kin}} = \sqrt{p^2 + m^2}$ 是传播子分母中的普通在壳能量
- $f^{\text{RS}}$ 的变形自变量仍为 $E_{\text{dist}}=\sqrt{p^2 + m^2 + \xi (p\cos\theta)^2}$
- $A_{\text{const}}$ 为常数项（与 `OneLoopIntegrals.A` 相同）
- 因子 2 来自对 ϕ 角积分（各向异性仅沿 z 轴）

#### 数值实现要点

- 双重积分：外层对动量 p，内层对 cosθ
- ξ=0 时应退化为各向同性结果：`A_aniso(ξ=0) ≈ A(isotropic)`
- 对于大 ξ（>0.5），此函数比一阶近似更可靠
- 角度积分节点数建议 ≥32（确保角度依赖充分捕捉）

#### 使用示例

```julia
# 生成积分节点（动量 + 角度）
nodes_p, weights_p = gauleg(0.0, 20.0, 64)
nodes_cosθ, weights_cosθ = gauleg(-1.0, 1.0, 32)

# 物理参数
m = 0.3
μ = 0.1
T = 0.15
Φ = 0.2
Φbar = 0.2
ξ = 0.4      # 较大各向异性

# 直接计算完整各向异性结果
A_full = A_aniso(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p, nodes_cosθ, weights_cosθ)

println("A (完整各向异性, ξ=", ξ, "): ", A_full, " fm⁻²")
```

### `A_aniso_reduced(m, μ, T, Φ, Φbar, ξ; p_max=20.0, radial_nodes=16, semi_infinite_scale=5.0)`

`A_aniso_reduced` 是同一完整 RS 单线积分的可选一维实现。它保留普通在壳能量
`sqrt(p^2 + m^2)` 作为分母和现有真空项；只对热项作变量代换
`q = p*sqrt(1 + ξ*cosθ^2)`，再解析完成角积分。

- `p_max=Inf` 使用半无穷热积分映射，`semi_infinite_scale` 是映射尺度。
- 有限 `p_max` 仍表示原来的球形动量截止，函数会按 `q` 的完整角域和部分角域分段积分。
- `ξ` 必须满足 `ξ > -1`；负 `ξ` 分支使用等价的 `asinh` 表达式，避免接近 `-1` 时 `atanh` 自变量舍入到 1。
- 该入口默认不改变生产链；`AFieldBuilder.build_A_triplet(...; a_method=:reduced)` 才会显式启用它。默认
  `a_method=:quadrature` 仍调用二维 `A_aniso`。

它适合在固定背景下减少单线 A 的内核成本。是否替换生产默认，还需要独立的完整输运入口
基准与算法身份记录；本次优化没有改变正式数据口径。

#### 与 A_correction 的对比

```julia
# 方法 1：一阶近似
A_iso = A(m, μ, T, Φ, Φbar, nodes_p, weights_p)
ΔA = A_correction(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p)
A_approx = A_iso + ΔA

# 方法 2：完整计算
A_exact = A_aniso(m, μ, T, Φ, Φbar, ξ, nodes_p, weights_p, nodes_cosθ, weights_cosθ)

abs_error = abs(A_exact - A_approx)
rel_error = iszero(A_exact) ? missing : abs_error / abs(A_exact)
println((; abs_error, rel_error))
```

当参考值接近零时优先报告绝对误差。比较时保持热力学参数、积分上限和动量节点一致。

---

### `B0_correction(λ, k, m1, m2, μ1, μ2, T, Φ, Φbar, ξ; b0_direction=:aligned)`

计算双传播子积分 B₀ 在动量各向异性下的**一阶修正项**。只返回修正项的实部和虚部，需与各向同性的 `B0` 结果相加。

#### 函数签名

```text
B0_correction(λ::Real, k::Float64, m1::Float64, m2::Float64,
              μ1::Float64, μ2::Float64, T::Float64,
              Φ::Float64, Φbar::Float64, ξ::Float64;
              b0_direction::Symbol=:aligned)
```

#### 参数

| 参数 | 类型 | 说明 | 单位 | 默认值 |
|------|------|------|------|--------|
| `λ` | `Real` | 能量-化学势组合参数 | fm⁻¹ | - |
| `k` | `Float64` | 外部三动量模长 | fm⁻¹ | - |
| `m1`, `m2` | `Float64` | 两条传播线的夸克质量 | fm⁻¹ | - |
| `μ1`, `μ2` | `Float64` | 两条传播线的化学势 | fm⁻¹ | - |
| `T` | `Float64` | 温度 | fm⁻¹ | - |
| `Φ`, `Φbar` | `Float64` | Polyakov 圈参数 | 无量纲 | - |
| `ξ` | `Float64` | 各向异性参数 | 无量纲 | - |
| `b0_direction` | `Symbol` | `:aligned` 或 `:sphere_average` | — | `:aligned` |

#### 返回值

返回无量纲修正项 `(real_correction, imag_correction)`。与各向同性 `B0` 逐分量相加后才是一阶近似。两个接口的质量和化学势顺序不同，且均不接受 `rtol`、`atol`。

#### 物理意义

B₀ 积分在极化函数中的作用：
```math
\Pi \propto A_1 + A_2 + [k^2 - (k_0 + \mu_1 - \mu_2)^2 + (m_1 \mp m_2)^2] \times B_0
```

各向异性修正通过分布函数导数项传播到 B₀，影响极化函数的虚部（吸收/产生过程）和实部（质量重整化）。

#### 数值实现要点

- k=0 和 k>0 使用不同的积分策略（与 `B0` 相同）
- 此处修正的是占据权重。给定质量和运动学参数时，`ξ` 不进入实部的分段根或虚部的积分区间判据
- ξ=0 时应返回 (0.0, 0.0)
- 线性性质：`B0_correction(2ξ) / B0_correction(ξ) ≈ 2.0`（小 ξ 时）

#### 使用示例

```julia
# 物理参数
λ = 0.45
k = 0.30
m1 = 0.24
m2 = 0.38
μ1 = 0.12
μ2 = -0.05
T = 0.17
Φ = 0.15
Φbar = 0.15
ξ = 0.1

# 计算各向同性 B₀
B0_iso = B0(λ, k, m1, μ1, m2, μ2, T; Φ=Φ, Φbar=Φbar)

# 计算一阶修正
ΔB0 = B0_correction(λ, k, m1, m2, μ1, μ2, T, Φ, Φbar, ξ)

# 总结果
B0_total = (B0_iso[1] + ΔB0[1], B0_iso[2] + ΔB0[2])

println((; B0_iso, ΔB0, B0_total))  # 三者均无量纲
```

---

## 默认积分节点

[GaussLegendre](../../../src/integration/GaussLegendre.jl) 提供预生成的角度和动量节点。下例使用默认区间和点数，和上文自设的 `0–20 fm⁻¹`、32 个角度节点不同。

```julia
using .RelaxTime.GaussLegendre: DEFAULT_COSΘ_NODES, DEFAULT_COSΘ_WEIGHTS,
                               DEFAULT_MOMENTUM_NODES, DEFAULT_MOMENTUM_WEIGHTS

A_default = A_aniso(m, μ, T, Φ, Φbar, ξ,
                    DEFAULT_MOMENTUM_NODES, DEFAULT_MOMENTUM_WEIGHTS,
                    DEFAULT_COSΘ_NODES, DEFAULT_COSΘ_WEIGHTS)
```

---

## 性能优化建议

在扫描外生成节点与权重。固定热力学背景、只改变 `ξ` 时，各向同性项可用一次：

```julia
A_iso = A(m, μ, T, Φ, Φbar, nodes_p, weights_p)
results = [(x, A_iso + A_correction(m, μ, T, Φ, Φbar, x, nodes_p, weights_p))
           for x in (0.05, 0.10, 0.15, 0.20)]
```

先单独提高动量节点数和角度节点数，再增大热积分上限。如果误差仍然显著，检查一阶近似本身，不要把改变积分节点与改变物理处方混作同一种误差。

---

## 验证与测试

在全新 Julia 进程中只选取下列三个文件时，需要先加载 `RelaxTime.jl`。否则前一个文件加载了各向同性模块，却未定义 `Main.PNJLQuarkDistributions_Aniso`，第二个文件会在加载阶段报错。下面的 PowerShell 命令只为本次选测预加载依赖：

```powershell
$previous = $env:UNIT_FILES
try {
    $env:UNIT_FILES = "relaxtime/test_oneloopintegrals.jl;relaxtime/test_oneloopintegrals_aniso.jl;relaxtime/test_meson_propagator.jl"
    julia --project=. --threads=1 -L src/relaxtime/RelaxTime.jl tests/unit/runtests.jl
} finally {
    $env:UNIT_FILES = $previous
}
```

以下 Julia 片段沿用本页前面示例的变量。

### 边界条件检验

```julia
# 1. ξ=0 时，修正项应为零
ΔA = A_correction(m, μ, T, Φ, Φbar, 0.0, nodes_p, weights_p)
@assert abs(ΔA) < 1e-10  # 应几乎为零

# 2. ξ=0 时，A_aniso 应等于 A_iso
A_iso = A(m, μ, T, Φ, Φbar, nodes_p, weights_p)
A_aniso_zero = A_aniso(m, μ, T, Φ, Φbar, 0.0, nodes_p, weights_p, nodes_cosθ, weights_cosθ)
@assert isapprox(A_aniso_zero, A_iso; rtol=1e-3, atol=1e-12)
```

### 线性响应检验

```julia
# 小 ξ 时，修正项应线性于 ξ
ξ1 = 0.05
ξ2 = 0.10
ΔA1 = A_correction(m, μ, T, Φ, Φbar, ξ1, nodes_p, weights_p)
ΔA2 = A_correction(m, μ, T, Φ, Φbar, ξ2, nodes_p, weights_p)
@assert isapprox(ΔA2, 2 * ΔA1; rtol=0.025, atol=1e-12)
```

### 收敛性测试

```julia
# 增加节点数，结果应收敛
for n_points in [32, 64, 128, 256]
    nodes, weights = gauleg(0.0, 20.0, n_points)
    A_val = A_correction(m, μ, T, Φ, Φbar, ξ, nodes, weights)
    println("n=", n_points, " -> A_correction=", A_val)
end
```

---

## 常见问题

### 为什么 `A_correction` 可以为负？

一阶修正与 `ξ` 和分布函数的能量导数成正比，不能预设符号。完整的 `A` 还包含真空减项，也不必为正。

### `B0_correction` 的虚部什么时候非零？

运动学判据给出非空积分区间后，实际结果还取决于该区间内的权重和各项之间的抵消。若各向同性虚部为零，不应计算相对其的百分比。

---

## 相关文档

- **公式推导**：`docs/reference/formula/relaxtime/integrals/OneLoopIntegral_A_Aniso_Collinear.md`
- **各向同性基础**：`docs/api/integrals/OneLoopIntegrals.md`
- **分布函数**：`docs/reference/formula/models/pnjl/distribution/PNJL_夸克有效分布函数_动量各向异性.md`
- **测试**：[各向异性单元测试](../../../tests/unit/relaxtime/test_oneloopintegrals_aniso.jl)、[B0 修正集成测试](../../../tests/integration/relaxtime/test_b0_correction.jl)

---

## 更新日志

- **2025-12-24**: 增强 `tilde_B0_correction_k_positive` 函数，添加聚簇 GL 积分策略，显著提升 A±B 根处的数值稳定性
- **2025-11-14**: 初始版本，添加 `A_correction`、`A_aniso`、`B0_correction` 的完整 API 文档

---

## 数值积分策略

### 当前固定策略

`tilde_B0_correction_k_positive` 当前不暴露 `strategy`、`cluster_n`、`rtol` 或 `atol` 关键字。实现先解析求出 A±B=0 的根并分段，再根据根在区间端点的位置选择固定的 hybrid 规则：

1. **单侧奇点（左端）**：使用幂次变换 `t = u^(1/α)` 聚簇于左端
2. **单侧奇点（右端）**：使用幂次变换 `t = 1 - (1-u)^(1/α)` 聚簇于右端
3. **双侧奇点**：使用 DE (tanh-sinh) 变换，两端都有聚集
4. **无奇点**：使用 `power_left` 聚簇于低能端

无根时仍在低能端聚簇，因为 `p = sqrt(E² - m²)` 在 `E → m` 时变化很快。这里用的是幂次映射，不是可调 `β` 的 tanh 聚簇。

### 使用与诊断

```julia
using .RelaxTime.OneLoopIntegralsCorrection: tilde_B0_correction_k_positive
m, m_prime, μ = m1, m2, μ1

# production 调用使用固定 hybrid 规则
result = tilde_B0_correction_k_positive(:quark, λ, k, m, m_prime, μ, T, Φ, Φbar, ξ)

# 获取诊断信息
real_part, imag_part, diag = tilde_B0_correction_k_positive(:quark, λ, k, m, m_prime, μ, T, Φ, Φbar, ξ;
    diagnostics=true)

println("策略: ", diag.strategy)
println("找到的根数: ", diag.n_roots)
println("根位置: ", diag.roots)
println("区间数: ", diag.n_intervals)
println("耗时: ", diag.elapsed_ms, " ms")
```

`diag.strategy` 当前始终记录 `STRATEGY_HYBRID`。其他历史枚举名不构成可选择的公共 API。

### 实部分段与节点数

[分段实现](../../../src/relaxtime/OneLoopIntegralsAniso.jl)先剔除过短区间，再按下表选择[积分规则](../../../src/integration/IntervalQuadratureStrategies.jl)。幂次映射使用 `α = 0.35`，DE 使用 `h = 0.15`。

| 有效区间 | 类型 | 默认采样数 |
| --- | --- | ---: |
| 无根 | `SING_NONE`，左端聚簇 | 16 |
| 有根且仅余一个区间 | `SING_BOTH`，DE | 33 |
| 有根、多个区间中的首段 | `SING_RIGHT` | 32 |
| 有根、多个区间中的中段 | `SING_BOTH`，DE | 33 |
| 有根、多个区间中的末段 | `SING_LEFT` | 16 |

DE 虽然收到 `n = 32`，实际遍历预生成的 `-16:16` 共 33 个节点。两个内根分出三段时，实部采样数为 `32 + 33 + 16 = 81`；此数不含虚部积分。

精度应通过代表点的独立高节点收敛或 `benchmark/` 隔离环境中的外部 oracle 审计；固定节点数本身不是误差估计。预计算的标准 GL 节点和变换系数用于避免热路径重复分配。

### 根的解析求解

A±B=0 的根可以通过二次方程解析求解：

```
(k² - λ²)E² - λCE - (k²m² + C²/4) = 0
```

其中 `C = λ² + m² - m'² - k²`。二次项系数接近零时，实现会另走线性或退化分支。

### 诊断输出结构

```text
struct IntegrationDiagnostics
    strategy::IntegrationStrategy  # 使用的策略
    n_roots::Int                   # 找到的 A±B=0 根数
    roots::Vector{Float64}         # 根位置
    n_intervals::Int               # 分割的区间数
    intervals::Vector{Tuple{Float64,Float64}}  # 区间列表
    real_part::Float64             # 计算的实部
    imag_part::Float64             # 计算的虚部
    elapsed_ms::Float64            # 耗时（毫秒）
end
```
