# PNJL–GBU q₀：两条冻结线的 K⁺/π⁺、K⁻/π⁻ 配对

**范围。** 本目录为论文已用 q0_lambda_reference 处方的电荷对照，不是 direct_finite_q 生产扫描，不套用后者的验收标签。模型量是固定夸克背景下介子 GBU 部分数密度之比，不自动等价于含馈入的实验产额。该版使用历史 fine 离散；没有宣称频率趋零极限、全积分收敛或生产闸门已闭合。项目脚本计算，绘图脚本只读结果。

## 输入、物理方向与判据

- 历史运行 `freezeout_defaults_20261017_fine`（正电 CSV SHA256 `d309b78c23d01bb2974c5539a1ce558de995bc4a7cdbf385c5922021e00be225`）。使用 `freezeout_review_20261022/freezeout_defaults_20261017_raw.zip` 中 fine 子树的 100 个逐点背景和 18 个源文件，核对归档、run.json、manifest.json、旧 CSV 及逐点摘要；底座为 `698feaf8fada670fde81c93bab6093b50093935f`。本轮工具基线 `20809cf37f5683d1305755fa32055c8577ba9a64`。不从现行默认 CLI 的能量列表反推历史网格。逐点种子只用于独立代数恢复一致性检查；实际四道直接读同一个历史 bg 的 m、μ、T、Φ、Φbar、耦合和截断，不另求平衡态或改选支。
- FixedMuBConservedCharges，nS=0、nQ/nB=0.4、ξ=0、无介子反馈；实算背景残差最大 1.4821e−10。表中温度和守恒荷化学势为 MeV，质心能量为 GeV，味化学势为 fm⁻¹，数密度为 fm⁻³。用归档 Models.conserved_mu_from_flavor：μQ=(μu−μd)ℏc、μS=(μd−μs)ℏc，复核 μB=(μu+2μd)ℏc，ℏc=197.3269804 MeV·fm。
- 历史 ChargedRPAKernel 给 π⁺、π⁻、K⁺、K⁻ 的有序味对分别为 (u,d)、(d,u)、(u,s)、(s,u)。每个通道独立调用归档 ChargedGBUContourScan._channel_record，负电荷不是正电比值倒数，也不通过改变物理点 μB 得到。移位 Δ=μ1−μ2，λ=ω+Δ，λ≥q 时 λ₀=√[(λ−q)(λ+q)]，否则相位为零；支上 δ=−arg F(λ₀)，映射后根能量为 hypot(λ根,q)−Δ，成对阈值与 Landau 边分别来自 hypot(m1+m2,q)−Δ 与 max(0,hypot(m1−m2,q)−Δ)。Bose 权重始终取外部 ω；沿原频窗保留分部积分上下端项和 bound、landau、pair 分项，壳内测度 q²/(2π²)，再对 q 权重求和。
- fine：mesh=256、cut_nodes=tail_nodes=96、omega_nodes=128、q_nodes=32、q∈[0,8] fm⁻¹、finite_window 下界 10⁻⁵ fm⁻¹，上界 max(24,q+24T) fm⁻¹。原生低端实性、根数、阈值相移、UV 相移及壳有限性判据不变。端点虚部 warning 计数保留，不能解释为严格零极限通过。每个电荷只在两密度通道通过、均有限且 π 密度为正时形成比值；`paired_passed` 用于同点对照。失败保留 NaN、逐道理由和原始记录，不补线或插值。
- 正电验收预先要求原掩码、失败原因、壳数、警告、根数、节点和权重相同，密度、壳贡献、比值 rtol=1e−9、atol=1e−12；另对 CSV 重积分及全量出处核验。在 Cleymans 7.7 的非物理控制中将三味 μ 清零且 Φ=Φbar，K 和 π 的正负电荷密度分别相等；取三味 μ 反号且互换 Φ/Φbar 时，四道密度分别互换。控制不计入 100 个物理点。

## 实算验收

- Julia 1.12.5、CPU alderlake、4 个计算线程、1 个 BLAS 线程；单点验证及独立归档校验各用一个线程。全量 runner 的内部实测 183.36 秒，不含 Julia 启动和加载。两条冻结曲线各 50 点；正、负、配对有效数均为 99。正电有 61 行端点警告，负电 0 行。原正通道密度与比值最大绝对差均为 0，反推 μB 最大误差 1.14×10⁻¹³ MeV。逐点独立验收 4,123 条通过，另有与第一次原始 100 点的对照 4,300 条通过，覆盖 400 条通道记录、12,736 个保留下来的壳数据，所有非时间性通道字段一致。
- 唯一失败为 Andronic 2018 的 17.27 GeV：BQS 残差 5.95×10⁻¹⁵，K⁺/K⁻ 的 F(0) 实部分别为 −0.040116732291178625、−0.04011673229117996，虚部为零；未满足实部 >0 且 |虚部|<10⁻⁸。两道均在积分前停止，π 通道原始结果保留，两比值留空。不是断定该能量不存在物理解。
- Cleymans 2006 / Andronic 2018 在 7.7 GeV 的正比值分别为 0.41539336 / 0.38988076，负比值为 0.10564778 / 0.10866433。正向最大采样值在 9.50 / 9.25 GeV；负向最大采样值在 5,020 GeV 网格右端，不声称是物理峰位。
- 主表 SHA-256：`2716f5183c305185c8aa931e3971305cf78078a541210e2e73cbddefc6bed962`。日志与控制由 `evidence/checksums.tsv` 独立记录。

## 复现

只在独立空目录解包；不要向原始分析目录覆盖。先在计算仓用 `git archive --format=tar.gz -o BASE.tar.gz 698feaf8fada670fde81c93bab6093b50093935f -- Project.toml Manifest.toml src config 'scripts/analysis/relaxtime/*.jl' 'scripts/utils/*.jl' 'scripts/relaxtime/*.jl'` 生成历史底座。把新 runner、验收脚本和下列历史文件按相对路径送入隔离工作目录（原始输入前缀 `raw/`）：

- `data/outputs/results/relaxtime/meson_density/freezeout_review_20261022/freezeout_defaults_20261017_raw.zip`，sha256 `9955ac3038e571c0b7f6454dc64706d15512698497140b473c648a78363562b7`。
- `data/outputs/results/relaxtime/meson_density/freezeout_defaults_20261017_fine/{run.json,run.json.sha256,manifest.json,manifest.json.sha256,freezeout_ratios.csv}`。

将 BASE.tar.gz 解至新建的 `kernel/`，将 zip 内的 fine 子树解到 `raw/`，把 fine/source_snapshot 的 18 份文件按原目录覆盖到该临时 kernel；保留所有其余底座文件。Julia 1.12.5，以现有离线依赖运行。runner 在本仓为 `scripts/analysis/relaxtime/run_q0_charge_pair.jl`，计算机工作副本名为 `run_q0_charge_pair_v2.jl`，SHA 一致。主验收为 `tests/scripts/relaxtime/test_q0_charge_pair.jl`。在隔离根目录执行：

```powershell
$env:JULIA_PKG_OFFLINE='true'
$env:OPENBLAS_NUM_THREADS='1'
julia -t1 --gcthreads=1 --startup-file=no --project=kernel test_q0_charge_pair_pilot.jl raw kernel pilot
julia -t4 --gcthreads=1 --startup-file=no --project=kernel run_q0_charge_pair_v2.jl raw kernel full2
julia -t1 --gcthreads=1 --startup-file=no --project=kernel test_q0_charge_pair.jl raw full2 pilot
```

`run.json` 含 100 组输入、处方、版本及源码摘要，`kernel_files.json` 为归档重建后的 .jl/.toml SHA 清单。`manifest.json` 绑定上述数据、CSV 及 100 点原始输出；背景原始哈希与点文件相对路径分列。计算中不能改用当前 HEAD 的 GBU 内核。图件另行按绘图 SOP 审核。`evidence/` 另存原日志及对照程序，`data/outputs/working/q0p04_20261214_v1/` 保留首轮 100 个点、启动错误和未提交状态快照。首轮完成积分后汇总 CSV 发生 `InexactError: Int64(62.4)`（JSON3 将 5020.0 读作整数），仅给表头数值字段显式指定 Float64 后，在全新目录重算四通道。首个启动探针缺失旧脚本依赖 `scripts/relaxtime/config/WorkflowConfig.jl`，已从同一历史提交补齐，未替换数值公式或改判据。
