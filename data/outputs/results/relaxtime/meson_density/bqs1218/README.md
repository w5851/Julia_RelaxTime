# BQS 介子谱、固定比值与热力学平面

2026-12-18。基线 b6d23138f35f7abe10db4a46625a2025a2626aef，680382d4 的新增脚本在 scripts/analysis/relaxtime。两机使用同一 git archive 的 src、config、scripts、Project.toml、Manifest.toml。W 为 w，Julia 1.12.5。node2 为 n，Julia 1.12.6。远端均在 D:/bqs1218。原始回传包在各自目录的 pilot.tgz、final.tgz、dense.tgz，校验值见 hashes.json。中间取回的 early、mid、stage3 不是最终输入。

## 复算

仅在新的输出目录执行。使用项目根环境，Julia --startup-file=no --compiled-modules=existing --project=.，BLAS 单线程。以下脚本路径相对于 scripts/analysis/relaxtime，结果按机器分目录放置。两机归档中的 bqs_plane.jl 是实际 survey 入口，bqs_check2.jl 是加密入口，仓内 bqs_plane.jl 合并两者。共用 run_q0_bqs_branch_pair.jl 中调用的求解与积分实现。pilot 选点相同，12 个有效背景的有限密度跨机相同，两个低温背景未通过。phase 文件横轴为 λ，单位 MeV。

- 两机 -t10 bqs_plane.jl pilot p2
- W -t12 bqs_plane.jl survey survey 1 2 fine，node2 -t12 bqs_plane.jl survey survey 2 2 fine。温度行 1–101 从 20 到 220 MeV，步长 2，每行从 0 到 900 MeV，步长 5。102–107 为 0、1、2、2.5、3、4 的固定比值线，温度倒序，步长 1。每条路径独立初始化，内部沿用上点种子。失败点独立记录，未填补。汇总以逐行 CSV 和 fail 文件为准，多线程 stdout 行可能交错。
- W -t3 bqs_plane.jl verify dense 1 1 1e-6，node2 同命令末项 1e-4。每档 100 点覆盖 140–153.75 和 186–196.75 MeV。check.json 比较两机下限及网格的复合变化，非全平面收敛证明。
- W 的 Python + SciPy 运行 bqs_hrg.py list.dat hrg.csv。输入为 https://raw.githubusercontent.com/vlvovch/Thermal-FIST/c506f065817fed38eb35746d31a43588833b6bdd/input/list/PDG2020/list.dat ，哈希固定在脚本。独立计算理想 HRG，补入反粒子，守恒方程忽略全中性项。1206 点全部通过，32/64 阶差异最大 6.59e-9 以内，归一化守恒残差低于 1e-13。
- 在仓库内运行 python scripts/analysis/relaxtime/bqs_audit.py，随后 plot_bqs_plane.py 分别传 phase、rays、plane。默认导出要求全新目标目录，作者允许原位替换时增加 replace 参数，预览可附加 preview。plane overlay 生成内部核查版 internal_overlay.pdf。两种核查图（overlay、mott）均写入 data/outputs/figures/relaxtime/meson_density/bqs1218/。正文图件在 data/outputs/figures/relaxtime/meson_density/bqs_*_20261218_v1。

## 结果边界

plane.csv 有效 16638/18281，背景未接受 1571，均位于 T≤44 MeV。T≥50 MeV 仅 72 个高温高密点不满足两道 pion 的积分条件，零动量的正频束缚根计数均为零。此处是参考映射适用边界，未求凝聚相。rays.csv 有效 1108/1206。91 个背景失败，另有 7 个 x=4 的高温点未通过，图 2 展示 45–220 MeV 的四条代表路径。所有重合有效点共 258，两个比值的最大相对差均不超过 2.05e-7。仅取当前有限窗，不外推成直接有限动量结果。正文图 3 不叠加轨迹，图 6 才作 G、F 分解。

## Mott 附近的局部核查

W 上运行 julia --project=. --startup-file=no --compiled-modules=existing -t6 scripts/analysis/relaxtime/bqs_mott_probe.jl verify mottprobe 1 1 1e-6。输入基线同上，使用独立初值，512 个相移网格节点，128 个割线和尾部节点，192 个频率积分节点，48 个动量节点。w/mottprobe.tgz 为结果回执，w/mottprobe/ 为展开的数据。bqs_audit.py 核对总密度与分项、相移和比值，并导出 mott_changes_pct.csv。该表每行按终点除以起点减一再乘 100，区间为所选采样窗，不是解析极值。

- 171 点、684 通道的密度分项闭合绝对误差小于 2e-16 fm^-3。与原结果比较，两比值最大相对变化低于 4e-5。图 1 三个物种的相移逐 MeV 比较，最大绝对差低于 1.2e-4 π。高频真空截断和低频散射需分开解释。200、500 MeV 点的 K+ 在 λ=101 MeV 处相移约为 −0.008π，λ=1500 MeV 处约为 −0.043π。后者处于真空截断以上，不用作物理反常模证据。
- plot_bqs_plane.py plane mott 输出 mott_overlay.pdf 和 PNG。每个固定 μB 上按正频孤立根从 1 变为 0 标出 2 MeV 的采样区间。线为区间中点，带为上下界。四个通道在 181 列各出现一次这种变化。未求解精确阈值方程或复极点。
- x=4 的 161 到 168 MeV 区间，K+ 束缚项从 0.04629 增到 0.04994 fm^-3，配对连续谱从 −0.00289 降到 −0.00722 fm^-3，净密度下降 1.57%。π+ 净密度上升 3.24%，比值下降 4.65%。此段两个束缚根都存在。x=2.5 的 189 到 194 MeV，正负比值分别变化 −7.48% 和 +6.68%。这些结果界定给定处方下的变化幅度，不是关闭 Mott 效应的因果对照。
