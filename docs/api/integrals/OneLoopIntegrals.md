# OneLoopIntegrals 模块 API 文档

## 模块概述

`OneLoopIntegrals` 模块提供有限温度/密度下的单圈极化积分实现，当前包含历史实轴积分 `B0`、显式实轴 PV+cut 诊断适配 `B0_pv_cut`、显式有限 `eta` 的 ordered retarded 积分 `B0_retarded` 与单传播子积分 `A`。实现依据 `docs/reference/formula/relaxtime/integrals/OneLoopIntegral_B0.md`、`docs/reference/formula/relaxtime/ChargedRPA_BU_ProductionRoute.md` 与 `docs/reference/formula/relaxtime/integrals/OneLoopIntegral_A.md` 中的推导。

## 依赖

- `GaussLegendre` —— 提供分段、端点聚簇和高斯-勒让德节点生成（内部工具）
- `PNJLQuarkDistributions` —— 提供夸克/反夸克有效分布函数及其积分
- `Constants_PNJL` —— 提供能量截断 `Λ_inv_fm` 等常量

## 单位约定

模块遵循项目统一的自然单位制 (ℏ = c = 1)：

- 外部参数 `λ`, `k`, `m1`, `m2`, `μ1`, `μ2`, `T` 均以 fm⁻¹ 表示
- 分布函数为无量纲
- `B0`、`B0_pv_cut` 与 `B0_retarded` 均为无量纲；`A` 为 fm⁻²

---

## API 参考

含 `include` 的示例各自从仓库根目录的干净 `julia --project=.` 会话开始。若已加载 `RelaxTime.jl`，无需再次加载。

### 2026-09-05 物理 cut 审查警告

现有 `B0_pv_cut` 与 `B0_retarded` 在等质量、近真空的 spacelike 区域产生非零
虚部，且冻结 BQS 的有限 q、`k0=0` 检查也失败。二者相互接近不能证明正确，
因为它们共享四个 shifted-residue/log 的解析结构。旧实现保留供追溯，不能据此
认证 finite-q physical sheet 或 production 密度。证据见 strict-audit 任务第 20 节。

### `B0_spectral_cut(lambda,q,m1,mu1,m2,mu2,T; ...)`

独立两条谱线的实轴 cut oracle；只返回虚部，不返回复传播子：

- `imaginary=pair+landau`：无量纲 `Im B0`，按 `s!=t` / `s==t` 分开。
- `regulator=:both_line_momenta`：两条内部线均满足 `p<pmax_inv_fm`。
- `pmax_inv_fm` 默认 `Λ_inv_fm`，`energy_nodes` 默认 64、至少 4。
- `component=:full` 保留原语义；`:vacuum` 仅取 `theta(-s)`，`:thermal` 取
  `n_s-theta(-s)`，允许以两个显式 cutoff 构造完整真空/热谱分解。
- q 非负，质量、T、pmax 为正且有限；所有能量量均用 `fm^-1`。
- `static_degeneracy_unresolved=true` 表示 q=lambda=0 且质量相同的退化静态点，
  返回的零值不认证潜在 delta 分布；`production_authorized=false` 始终保留。
- pair/Landau 各有符号分支先用同一两球交集的精确能量极值排除支撑外与端点，
  再求角向 delta 的允许区间；q>=2pmax 时交集无体积。该几何判定不按谱幅值裁零，
  防止浮点二次式在 cutoff 端点生成伪非零值并被后续插值延伸进 gap。

该 oracle 从 Matsubara 两线 occupation difference 与 on-shell delta 支撑计算，
不复用旧 complex-log 分支。来源结构与不等质量推广见公式路线第 6.4.4 节。
它通过真空无 Landau、unitary 归一化、flavor 反射和零外频率占据差检验，但没有
给出相同 regulator 下的实部。禁止与旧 PV 实部直接拼接为新物理传播子。
同域完整泡及独立 Cauchy/PV 重建现由
[CausalSpectralBubble](CausalSpectralBubble.md) 提供，仍不替换旧默认。

### `B0_pv_cut(λ, q, m1, μ1, m2, μ2, T; ...)`

在已有 `B0` 的实轴主值实部基础上，按四个 `tilde_B0` 复对数项的各自
`i0` 方向构造当前项目 `e^{-iωt}` retarded 边界的复数值。它不是
`Complex(Re(B0), -Im(B0))` 的全局翻号；后者只在部分 cut 区域成立。它是
严格 phase/BU 审计用的显式 diagnostic，不改变 `B0` 的历史返回语义；
`eta`、能量节点和截断收敛仍必须与 `B0_retarded` 分别比较。

以下两个诊断示例共享输入，仅演示调用方式，不构成对上述物理 cut 的认证。

```julia
include("src/relaxtime/RelaxTime.jl")
using .RelaxTime.OneLoopIntegrals: B0_pv_cut, B0_retarded

k0, q = 0.30, 0.20
m1, mu1, m2, mu2 = 0.25, 0.10, 0.38, -0.05
T, Phi, PhiBar = 0.18, 0.15, 0.15
pv = B0_pv_cut(
    k0 + mu1 - mu2,
    q,
    m1, mu1, m2, mu2, T;
    Φ=Phi,
    Φbar=PhiBar,
)
```

### `B0_retarded(λ, q, m1, μ1, m2, μ2, T; ...)`

在 `z=λ+i*eta_inv_fm` 上直接进行复数 Gauss--Legendre 求积。这里 `λ` 已包含
`k0+μ1-μ2`，返回值为无量纲 `ComplexF64`。该入口保持 ordered flavor pair，
用于 strict charged-RPA 实轴上半平面探针；它不替换历史 `B0` oracle。

```julia
retarded = B0_retarded(
    k0 + mu1 - mu2,
    q,
    m1,
    mu1,
    m2,
    mu2,
    T;
    Φ=Phi,
    Φbar=PhiBar,
    eta_inv_fm=1e-3,
    energy_nodes=128,
)
```

`eta_inv_fm` 必须为正，`energy_nodes>=4`。有限 `eta` 是数值探针，不是介子物理
宽度；调用方必须分别验证 `eta` 与能量节点收敛。该函数使用上半平面复对数，
不会复用历史 `B0` 的主值/解析切口虚部符号。

---

### `A(m, μ, T, Φ, Φbar, nodes_p, weights_p)`

计算单传播子积分 A。常数项按解析公式截断到 `Λ_inv_fm`，分布函数部分通过高斯-勒让德积分节点进行数值求积。

#### 函数签名

```text
A(m::Real, μ::Real, T::Real, Φ::Real, Φbar::Real,
  nodes_p::AbstractVector{<:Real}, weights_p::AbstractVector{<:Real})
```

#### 参数

| 参数 | 类型 | 说明 | 单位 |
|------|------|------|------|
| `m` | `Real` | 传播子质量 | fm⁻¹ |
| `μ` | `Real` | 化学势 | fm⁻¹ |
| `T` | `Real` | 温度 | fm⁻¹ |
| `Φ` | `Real` | Polyakov 圈参数 Φ | 无量纲 |
| `Φbar` | `Real` | 共轭 Polyakov 圈参数 Φ̄ | 无量纲 |
| `nodes_p` | `AbstractVector{<:Real}` | 动量积分节点（通常由 `gauleg` 生成，范围建议覆盖 `[0, p_{max}]`，`p_{max} ≥ Λ_inv_fm`） | fm⁻¹ |
| `weights_p` | `AbstractVector{<:Real}` | 对应节点权重 | fm⁻¹ |

#### 返回值

返回单线积分 `A` 的数值，单位为 fm⁻²。

#### 数值实现要点

- 常数项积分由 `const_integral_term_A` 解析计算，自动使用 `Λ_inv_fm` 作为截断。
- 分布函数项通过节点求积；节点的上限应足够大以覆盖自由粒子尾部（默认推荐 `p_{max} ≈ 15–20 fm⁻¹`）。
- 可通过增大节点数来检验收敛性，不需要额外调整 `rtol`/`atol`。
- `const_integral_term_A` 为内部辅助函数，不在模块导出列表中；如需单独调用，请使用限定名称 `OneLoopIntegrals.const_integral_term_A`。

#### 使用示例

```julia
include("src/relaxtime/RelaxTime.jl")
using .RelaxTime.GaussLegendre: gauleg
using .RelaxTime.OneLoopIntegrals: A

nodes, weights = gauleg(0.0, 20.0, 128)
result = A(0.3, 0.1, 0.15, 0.2, 0.2, nodes, weights)
```

---

### `B0(λ, k, m1, μ1, m2, μ2, T; Φ=0.0, Φbar=0.0)`

计算有限温度/密度下的双传播子单圈积分 B₀，自动组合四个 `\tilde{B}_0` 分量，并根据 `k` 是否接近零选择不同的数值策略。

#### 函数签名

```text
B0(λ::Real, k::Real, m1::Real, μ1::Real, m2::Real, μ2::Real, T::Real;
   Φ::Real=0.0, Φbar::Real=0.0)
```

#### 参数

| 参数 | 类型 | 说明 | 单位 | 默认值 |
|------|------|------|------|--------|
| `λ` | `Real` | Matsubara 频率与化学势的组合量 | fm⁻¹ | — |
| `k` | `Real` | 外部三动量模长，`k ≈ 0` 时走主值积分分支 | fm⁻¹ | — |
| `m1` | `Real` | 第一条费米子传播线的质量 | fm⁻¹ | — |
| `μ1` | `Real` | 第一条传播线的化学势 | fm⁻¹ | — |
| `m2` | `Real` | 第二条费米子传播线的质量 | fm⁻¹ | — |
| `μ2` | `Real` | 第二条传播线的化学势 | fm⁻¹ | — |
| `T` | `Real` | 温度 | fm⁻¹ | — |
| `Φ` | `Real` | Polyakov 圈参数 Φ | 无量纲 | `0.0` |
| `Φbar` | `Real` | 共轭 Polyakov 圈参数 Φ̄ | 无量纲 | `0.0` |

#### 返回值

返回无量纲二元组 `(Re, Im)`：

- `Re` —— B₀ 的实部
- `Im` —— B₀ 的虚部，虚部仅在满足判据时非零

#### 数值实现要点

- 当 `|k| < 1e-9` (`EPS_K`) 时，函数进入主值积分分支，奇点通过解析处理获得虚部贡献。
- 当 `|k| ≥ 1e-9` 时，函数使用对数形式的解析表达式，并在需要时对奇点区间执行一维积分以获得虚部。
- 截断能量 `Λ_E = √(m² + Λ_inv_fm²)` 自动由模块内部计算。
- 实部在 A±B 根处分段；光滑/单侧/双侧区间分别使用预计算 Gauss--Legendre、幂次聚簇或 DE 映射。`k=0` 主值分支使用奇点减法与解析对数项。

#### 使用示例

```julia
include("src/relaxtime/RelaxTime.jl")
using .RelaxTime.OneLoopIntegrals: B0

λ = 0.45
k = 0.30
m1, μ1 = 0.25, 0.10
m2, μ2 = 0.38, -0.05
T = 0.18
Φ = 0.15
Φbar = 0.15

real_part, imag_part = B0(λ, k, m1, μ1, m2, μ2, T; Φ=Φ, Φbar=Φbar)
println("Re(B0) = $real_part, Im(B0) = $imag_part")
```

**k → 0 极限验证**

```julia
B0_zero = B0(λ, 0.0, m1, μ1, m2, μ2, T)
B0_small = B0(λ, 1e-4, m1, μ1, m2, μ2, T)
@show B0_zero, B0_small
```

---

## 性能建议

- `B0` 当前没有公开 `rtol`/`atol` 参数；高精度审计应在代表点上与独立高节点或隔离 benchmark oracle 比较。
- 对同一组参数重复调用时，应复用外层状态，并用节点/分段收敛证据确认误差，而不是假定固定规则自带容差估计。
- 当需要批量评估不同的 `λ` 或 `k` 时，建议在外层循环中缓存公共的分布函数参数以减少重复计算。
- 对 `A` 的积分，优先通过增加高斯-勒让德节点数或扩大上限 `p_{max}` 来验证收敛。

## 数值稳定性

- 选择 `λ` 时应避免过接近零的值，因为虚部在 `k = 0` 分支中含有 `1/λ` 项；若物理上必须接近零，可通过外层极限或对称性进行处理。
- 对于较大的 `k`，被积函数中的对数项可能出现数值负值；实现中使用绝对值、显式根分段和端点聚簇确保稳定。
- 在 PNJL 模型中，建议保持 `0 ≤ Φ, Φbar ≤ 1` 以避免分布函数的极端尖峰。

## 常见问题

- **返回值为何不是复数？** 当前实现直接返回 `(Re, Im)` 二元组，方便调用侧分别处理实部和虚部；若需要复数，可在调用侧使用 `complex(real_part, imag_part)` 构造。
- **如何验证结果收敛？** 在少量代表性参数上提高独立固定节点数或使用 `benchmark/` 环境中的外部 oracle，并检查结果随节点/分段加密稳定。
- **性能如何评估？** 可使用 `@elapsed` 或 `BenchmarkTools.jl` 对 `B0` 进行多次重复调用，项目测试中也内置了简易性能回归。

## 更新日志

- **v0.2.1 (2025-11-03)**：将 `const_integral_term_A` 调整为内部辅助函数并更新 `A` 的使用说明。
- **v0.2.0 (2025-11-03)**：新增单线积分 `A` 及常数项说明，补充性能建议。
- **v0.1.0 (2025-11-03)**：初始撰写 API 文档，覆盖 `B0` 函数的调用约定、数值策略与性能建议。
