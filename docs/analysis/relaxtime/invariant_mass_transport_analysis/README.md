# PNJL 单点输运：不变量质量积分的性能与精度

2026-12-11，Julia 1.12.5。12 点主面板上，新默认算法的单线程逐点加速为 **22.65–87.50 倍，中位 38.42 倍**。九项最终量相对加密参考的最大误差为 **0.001332%**。面板外再测一个已定位的混合 η 阈值点，包含该点后的最坏误差为 **0.011351%**，仍小于 0.1% 门槛。gap 与 phase-guided 两个扫描 CLI 已使用新默认值；参见 [API 及两套 profile](../../../api/relaxtime/transport/TransportSamplingProfiles.md)。

## 比较了什么

每个点从 PNJL 能隙求解开始，重新构造 A/有效耦合、全部 17 道散射率和六种 τ，锁在该平衡态分支上做隐式等熵导数，再算 η/s、ζ/s、σ/T。包括逐道诊断回调；不包括 Julia 进程/模块载入、相图锚点扫描、画图或整批文件整理。总分配为 Julia 的累计分配字节，不是峰值驻留内存。

正式计时在同一 Windows 主机 W（Alder Lake），固定同一逻辑核心、Julia 线程=1、BLAS=1、GC 线程=1。原版来自 `2abec0197a06441f16b1c7da1f2c9abcf1993af1`，八个 full-RS 点用其默认 `thermal_weighted_v1`；四个 Ward 点用其相同物理处方的 `ward_moller_sphere_v1`。每次从头计算，初次调用单列；两边全部 24 个正式样本的 `compile_seconds=0`。初轮在三条新代码路径上仍有编译，已保留原测量并重新计时，没有扣减 JIT 秒数。一点一个正式稳态样本，倍数不是置信下界。

## 分阶段成本

下表各项是 12 点的中位数；“加速”先按同机同点配对再取最小/中位数，不能用两列中位秒数相除代替。Phase 0–3 属于开发机 Skylake，使用当时的按 profile/分支预热；其历史计时含少数首次特化。最后两行是发布门禁。不同机器的绝对秒数不作阶段间加速比。

| 版本 | 单点 s | 平衡态 s | 17 道 s | 累计分配 GB | 加速 最低 / 中位 | 累计采样时间前三项 |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| P0 原版（开发机） | 228.15 | 2.887 | 210.68 | 23.15 | 1 / 1 | us→us、uu→uu、ū s̄→ū s̄ |
| P1 点级缓存与循环清理 | 308.72 | 2.913 | 302.85 | 14.39 | 0.43 / 0.96 | us→us、ū s̄→ū s̄、u d̄→u d̄ |
| P2 静态单圈表 | 72.34 | 2.670 | 71.51 | 7.70 | 0.97 / 2.99 | us→us、ud→ud、ū s̄→ū s̄ |
| P3 连续热测度 | 8.79 | 1.544 | 7.02 | 0.720 | 15.72 / 37.50 | us→us、ū s̄→ū s̄、平衡态 |
| 配对原版（发布机） | 66.780 | 0.585 | 60.632 | 23.048 | 1 / 1 | — |
| **P4 最终（发布机）** | **1.512** | **0.299** | **1.202** | **0.099** | **22.65 / 38.42** | us→us（5.63 s）、ū s̄→ū s̄（4.76 s）、平衡态（3.80 s） |

P1 减少了分配，但保留 5 维事件枚举时出现慢点，未达到 3–5 倍；P2 也未达到累计 8–15 倍。主要收益来自 P3 去掉外层枚举。若只筛选新旧两边都没有编译的开发机样本，P1 为 8 点、中位 0.90 倍；P2 为 8 点、2.99 倍；P3 为 7 点、47.79 倍。P4 的 12 对全部满足这项条件。发布机最小加速对应 `positive_finite_mu`（182.763 MeV、μB=450 MeV、ξ=+0.26），67.004 秒降至 2.959 秒。

最终整点中 A/耦合中位 34 µs、1.86 kB；率阶段 95.48 MB；率之后合计 20.72 ms、6.02 MB，其中 bulk 导数占 18.33 ms、37.2 kB。旧整点的 17 道列是通道内计时之和，不含通道之间的强制 GC；整点总耗时包含这些 GC。各点的原始单位是秒和字节，旧版未记录的细项留空，见 [逐点计时和分配](phase_timing.csv)。

为补测旧版细项，[分项重放脚本](../../../../benchmark/relaxtime/bench_transport_components.jl)在发布机上分别载入原版和最终版，重新求同一分支，读取该版本保存的 17 道率，调用各自的实际 A、bulk、τ 和末端积分。每个点、每个步骤取 5 次无 JIT 调用的中位数，再对 12 点取中位数；两版均逐点复现自己的九项输出（最大相对差为零）。重放省略了外层调度，这些时间不可加到整点上。

| 重放步骤 | 原版耗时 | 最终耗时 | 原版 / 最终累计分配 |
| --- | ---: | ---: | ---: |
| A 和有效耦合 | 28.15 µs | 28.00 µs | 2,912 / 2,304 B |
| 已知物种密度与 17 道率 → 六种 τ | 约 0.1 µs | 约 0.1 µs | 0 / 0 B |
| 锁定基态的隐式等熵导数 | 23.114 ms | 18.205 ms | 36,448 / 36,480 B |
| η、ζ、σ 动量积分 | 0.597 ms | 0.344 ms | 1,770,752 / 1,182,144 B |

τ 的时间接近计时分辨率，不据此计算加速比。[分项重放的 48 组配对数据](component_replay.csv)。

对预建表之后的振幅核，另在 ξ=0、+0.26 和 −0.30 三种背景各测全部 17 道。每道在 t 支集内部改变动量转移，分别测 16 个节点和连续 32 遍共 512 个节点；**51 组的堆分配均为 0 B**。建表、按区间分割、外层自适应积分和诊断仍有分配，已记入整点。见[振幅测量脚本](../../../../benchmark/relaxtime/bench_transport_amplitude_allocations.jl)和[逐道分配](amplitude_allocations.csv)。

### 各阶段的实现位置

- **P0**：[单线程面板](../../../../benchmark/relaxtime/transport_e2e_panel.jl)、[独立热积分](../../../../benchmark/relaxtime/transport_e2e_oracle.jl)和[逐点比较器](../../../../benchmark/relaxtime/compare_transport_panel.py)。高/低质量支共用坐标，分别验证；没有屏蔽失败点。
- **P1**：`TransportSamplingProfiles` 对单点持有 `PointScatteringContext`，按严格等质量、化学势、A 及共轭条件共享率，仍输出 17 道；`PolarizationAniso/PolarizationCache` 共享 P/S 的 B₀，`ScatteringAmplitude/TotalCrossSection` 将 s 道移出 t 循环。清除逐道强制 GC/reset 和热路径计时；`TransportCoefficients` 在标准 provider 上单遍求 η、ζ、σ，保留自定义 provider 语义。
- **P2**：`StaticLoopTable` 按 p=0、p=Λ 引出的折点分段，使用四个内部样本做局部三次插值。含 ξ 修正、按方向区分；五个独立位置检验失败则细分，深度耗尽或恰在折点直接算。`OneLoopIntegrals*` 与 `PolarizationAniso` 合并运动轻奇圈中可共享的占据项。在后续候选中，`TotalPropagator` 把中性混合写成轻/奇基底上的标量行列式。P2 快照的速度表不计后续才加入的核。
- **P3**：`InvariantMassRates` 构造每个入射对的连续权重，保留物理 Λ 支集和末态阻塞。ξ=0 时对第二条入射线使用 PNJL 占据原函数；CM 通量还需要含实部二重对数的一阶能量矩。ξ≠0 在 boost 坐标下用偶 Legendre 矩完成取向平均，较强各向异性回到显式转动积分。对光滑热权重作局部插值，σ 在积分点直接求；π、K、混合道分母和支点决定分段，在半宽两侧加节点，再以余弦换元的 8/16 点 Gauss 差估计全道误差。K 交换另按转移动量折点分割 t 积分。
- **P4**：`PNJLModel/PNJLIntegrals` 在固定 ξ=0 积掉常数角度，保留 ξ 的 AD 导数；有限密度时复用粒子/反粒子 fugacity，每味按化学势符号组织指数，费米面内采用倒数形式。`gap_transport_scan_phase_equilibrium/orchestration` 将已选根的热力学量直接传给 workflow 和 CSV，续接时仍比较候选分支；`TransportWorkflow` 在给定完整率时不重算 A，隐式级数容差为 10⁻¹⁰。`TransportSamplingProfiles` 提供可选通道并行，各任务持有自己的可变工作区，回调按原通道顺序返回。

## 精度与物理门禁

误差定义为 `abs(candidate/reference - 1)`。表中均为**百分数**，τ 一列取所有点及六种粒子的最大值。

| 阶段 | τ 最坏 | η/s 最坏 | ζ/s 最坏 | σ/T 最坏 |
| --- | --- | --- | --- | --- |
| P0 | 1.505895%，dense_pi，τū | 0.126909%，dense_pi | 0.126598%，dense_pi | 0.155706%，negative |
| P1 | 1.505895%，dense_pi，τū | 0.126909%，dense_pi | 0.126598%，dense_pi | 0.155706%，negative |
| P2 | 1.505895%，dense_pi，τū | 0.126909%，dense_pi | 0.126598%，dense_pi | 0.155706%，negative |
| P3 | 0.0011181%，dense_pi，τu | 0.0010374%，dense_pi | 0.0013315%，iso_hot | 0.0010511%，dense_pi |
| **P4** | **0.0011182%，dense_pi，τu** | **0.0010375%，dense_pi** | **0.0013315%，iso_hot** | **0.0010512%，dense_pi** |

P1 和 P2 相对旧 p48 自身的 108 项最大变化分别为 4.78×10⁻¹³% 和 6.67×10⁻⁹%；它们保留了旧事件离散化的误差。端到端误差从 P3 改用连续热测度后才通过本次门槛。

参考使用实验室系的两条入射能量、直接转角平均以及独立的权重插值；外层用 benchmark 环境中的 QuadGK，直接算单圈，不用候选的静态插值表。普通/加密两档分别用径向 72/96、取向 9×18/12×24、t56/t80、外层 rtol 9×10⁻⁶/2×10⁻⁶。另行检查相同物理处方的 p128 离散事件法。在 108 项中，独立两档最大差异为 **0.000553%**；p128 事件法相对加密参考最坏差 **0.375036%**（dense_pi 的 τū）。独立性限于热积分、求积规则和直接圈求值：谱分母定位共用物理函数，但参考用独立扫描网格并在支点两侧额外作几何加密。散射振幅、能隙和等熵公式同源。

最终能隙残差最大 **9.33×10⁻¹²**，导数基态残差最大 **6.52×10⁻¹²**，每点均锁定原分支。两条共存支的参考轻质量分别为 1.32212 和 0.66074 fm⁻¹。主面板温度为 125.736–240.107 MeV，μB 包括 0、450、900 MeV，ξ 从 −0.30 到 +0.26。Ward 的两个 μB=0 点分别位于已定位的 [π/K 阈温](../../../../data/outputs/results/relaxtime/transport/ward_moller/ward_moller_sphere_20261121_v1/mott_temperatures.csv)以上 **0.010 MeV**。高密度 `dense_pi`、`dense_K`、`ward_dense_pi`、`ward_positive_K` 与同口径 [π/K 阈值根](../../../../data/outputs/results/relaxtime/transport/ward_moller/ward_moller_sphere_20261121_v1/dense_mott_roots.csv) 的 ξ 距离分别为 0.0000793、0.000569、0.0000978、0.000909。除末端量外，主面板 [204 个通道率](channel_comparison.csv)逐一与参考比较，最坏为 0.011031%（低质量共存支的 ū s̄→ū s̄）。

**混合道压力点。** 另选 full-RS、T=138.309600 MeV、μB=900 MeV、ξ=+0.43。已有[双向极点跟踪](../threshold_cache_upgrade_20261021_analysis/mott_local_bumps_20261028.md#αt11ξ043-的混合介子窗口)将 η 的反向 Mott 跨越定位在 (0.42, 0.43)；后一个点的 η 质量仅比轻味阈值低约 0.040 MeV。该点独立普通/加密参考的九项最大差为 **0.00001241%**。新算法的最坏 τ 误差为 **0.0113503%**（τs），η/s 为 **0.0022330%**，ζ/s 为 **0.0022755%**，σ/T 为 **0.0014178%**；17 道率最坏为 **0.0121954%**。这个压力点单列，不改动前面各阶段的 12 点集合。[重跑脚本](../../../../benchmark/relaxtime/bench_transport_mixed_threshold.jl)及[逐量结果](mixed_threshold.csv)。结论限于实测点；接近 ξ=−1 或出现新尖峰的扫描仍应按该点加密。

- [12 点坐标和 108 项加密真值](../../../../tests/validation/data/targets/relaxtime/reference/invariant_mass_transport_v1.csv)；[补充混合道的加密真值](../../../../tests/validation/data/targets/relaxtime/reference/invariant_mass_mixed_threshold_v1.csv)
- [各阶段、各点、各量实际误差](phase_errors.csv)；[参考加密与 p128 对照](reference_refinement.csv)
- [自动验证](../../../../tests/validation/relaxtime/test_invariant_mass_transport_panel.jl)和[参考值提取规则](../../../../tests/validation/data/provenance/relaxtime/evidence/invariant_mass_transport_v1.md)

补充点的同机单线程稳态时间为 **68.884 → 2.121 秒（32.48×）**，累计分配为 23.497 GB → 91.72 MB。新旧调用的编译时间均为零，使用与主面板相同的基准脚本、原版和候选数值源码。

## 生产入口、并行与冷调用

以 phase-guided CLI 在 `dense_pi` 不传 `--sampling-profile`，以及在 `ward_negative_K` 显式选 `ward_moller_sphere_invariant_v1`，各运行一个实际点。两次均产出 1 行成功结果、17 行收敛率、0 个失败点；CSV 中的全部率和九项输出与单线程点基准完全一致。各自的配置契约覆盖 336 个源码和配置文件，逐项核对了 SHA-256。`dense_pi` 的 CSV 保留原有的 `tau_u_ubar_ratio_high` 质量提示。

可选通道并行以同一台发布机的正常 CPU 亲和性单独测量，两组均固定 BLAS=1、GC=1。下表中每次都是无 JIT 的完整单点重算；3 个点共 51 道率和 27 项最终量在一线程和四线程下完全一致。每个工作线程需要自己的圈表和暂存区，分配随之增加。

| 点 | 单线程 s | 四线程 s | 额外加速 | 累计分配：单 / 四线程 MB |
| --- | ---: | ---: | ---: | ---: |
| iso_crossover | 0.909 | 0.670 | 1.36× | 61.3 / 105.2 |
| negative | 5.140 | 3.276 | 1.57× | 101.3 / 160.4 |
| dense_pi | 6.249 | 4.238 | 1.47× | 114.8 / 185.9 |

发布机的新进程载入模块后，首次计算 `iso_crossover` 从原版 **56.70 s** 降至 **20.71 s**（2.74×）；Julia 报告的编译时间分别是 20.62 和 20.30 s。首次调用仍以编译为主。上述单线程 22.65–87.50× 均来自随后的完整稳态重算。

另在本地 Skylake 的同一核心，用两个全新 Julia 进程直接运行 phase-guided CLI，不传 profile、不加载预建 sysimage，各算一个 `iso_crossover`，均输出 17 道及完整 CSV。**从进程启动到退出：529.39 → 315.51 s，1.68×**。这包括模块加载、编译、配置及参考输入、计算和写盘；每版只测一次，未清操作系统文件缓存。此处无法单独归因加载或 JIT 所占的时间。重复扫描优先在一次 Julia 调用内提交整批点。

测试按改动选取。最终数值源码的 unit **332/332**（模型、积分、profile、连续热测度和圈核），integration **30/30**（ForwardDiff 和隐式导数），regression **243/243**（能隙、相支、截面、固定点输运），validation **209/209**（主面板及已有参考）。加入混合道压力点后，重新通过覆盖全部 13 点的 **175/175** 项自动断言。扫描入口另跑过 integration **84/84**、scripts **91/91** 和冻结 p48 的 mode-B 回归 **27/27**。不同批次有重叠，计数不相加。运行选择器、日志哈希、CLI 身份与四线程原始数值见 [verification.json](verification.json)。

## 复算

从仓库根目录启动；每次使用新输出目录。验证既有真值不需要 QuadGK：

```powershell
$env:JULIA_NUM_THREADS='1'
$env:OPENBLAS_NUM_THREADS='1'
$env:VALIDATION_FILES='relaxtime/test_invariant_mass_transport_panel.jl'
julia -t1 --startup-file=no --project=. tests/validation/runtests.jl
```

若需要重新生成数值证据，用当前树运行 `final`、`oracle`、`oracle_dense`；后两项需先实例化 `benchmark/` 环境。将本次的 `benchmark/relaxtime/transport_e2e_panel.jl` 复制到基底提交 `2abec0197a06441f16b1c7da1f2c9abcf1993af1` 的独立源码副本中的同一路径，用原版运行 `stock`（原版物理、原版缓存生命周期）和 `reference`。在同一机器/核心串行运行原版及候选。原版计时须在基底提交 `2abec0197a06441f16b1c7da1f2c9abcf1993af1` 的独立源码副本运行；在验收后的清理步骤中，现行源码树已彻底下线旧 5D `thermal_weighted` 模块与 p48 profile，并保留全部历史冻结基线（`v1..v4`、`v2..v3`）与新晋升的 `baseline_invariant_mass_transport_v1` / `baseline_kappa_lambda_invariant_mass_v1`。

```powershell
$w='data/outputs/working/transport_e2e_20261209'
julia -t1 --gcthreads=1 --startup-file=no --project=. benchmark/relaxtime/transport_e2e_panel.jl "$w/final_repeat" final
python benchmark/relaxtime/compare_transport_panel.py $w --final final_repeat --control paired_stock1 steady_stock_1211 --out "$w/audit_repeat"
```

以上计时示例须在保存配对对照的同一机器上运行。若只想复核已保存的数据，将 `--final final_repeat` 改为 `--final steady_final_1211d` 即可从任意机器执行比较器。标签 `reference` 输出放到 `reference_v2/`，`oracle` 放到 `oracle/`，`oracle_dense` 放到 `oracle_dense1/`；`stock/run.json` 给出主面板列表。要从新目录重建门禁，用原版源码运行两次 `stock`（开发基线及配对对照），当前源码生成 `final` 和两档 oracle，再运行比较器。它会拒绝物理处方、坐标、分支、线程或计时主机不匹配的数据。

完整输出位于 `data/outputs/working/transport_e2e_20261209/`，包括开发快照和高质量分支报错的中间候选 `candidate_b/high_mass_warmup_failed.json`。每次实际运行的 profile/源码/面板哈希及逐点输入文件哈希见 [run_identity.json](run_identity.json)。旧开发机记录没有源码树哈希的项目留空；正式门禁的源码哈希均已核对。
