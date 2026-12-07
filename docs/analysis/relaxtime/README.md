# Relaxation-Time Analysis Index

本目录保存弛豫时间、散射率、传播子机制和历史比较相关的诊断分析。正式 production CSV/figure root 仍在 `data/outputs`；这里的分析包默认是 diagnostic 或 historical evidence。

## Transport Mechanism Line

### Threshold cache and B₀ endpoint algorithms

[阈值缓存与 B₀ 端点算法对照](threshold_cache_upgrade_20261021_analysis/README.md)
保存 ξ≈0.37 的节点/扣除四格消融、自适应 σ 与 xσ、独立主值端点核验，
以及同误差目标下的性能结果，初轮批次按历史口径保留。
后续[采样验收](threshold_cache_upgrade_20261021_analysis/production_sampling_20261022.md)与
[生产接入及外部对齐](threshold_cache_upgrade_20261021_analysis/production_integration_20261023.md)
记录新默认、相界核验、Julia–Fortran 比较和当前生产复算。

### Phase-guided transport

| 阶段 | 当前路径 | 作用 |
| --- | --- | --- |
| v1 tau-first analysis | `phase_guided_transport/phase_guided_transport_p128_xi001_analysis/` | 识别 tau/channel-rate 突变、下游输运响应和 denominator-chain 候选 |
| v2 pole-sensitive rendering | `phase_guided_transport/phase_guided_transport_v2_pole_sensitive_rendering/` | 在 v2 on-shell-kernel production 上迁移机制证据，加入 v2 定点诊断、pole mask 和一阶分支保护 |

v2 的 `tables/window_classification.csv` 明确引用 v1 的 `mechanism_window_summary.csv`，所以两者属于同一逻辑线的连续阶段；v2 不应覆盖或重写 v1。

该逻辑线的物理分组入口见 [`phase_guided_transport/`](phase_guided_transport/README.md)。目录迁移只改变 namespace；包内生成时 manifest、图 manifest、旧路径快照和 provenance 保持原样。

### T200 tau-u spike package

以下文件共同属于 `transport/t200_tauu_spikes/` T200 双窗口机制包：

- `transport/t200_tauu_spikes/t200-dual-window-tauu-spikes-analysis.md`：主分析和证据链。
- `transport/t200_tauu_spikes/t200-denominator-chain-for-readers.md`：读者导览和最小复现入口。
- `transport/t200_tauu_spikes/tauu_pos_*.png`：通道、传播子分母、`s/t` 敏感性和零交叉图。

该目录的物理迁移已完成；历史 figure registry 仍作为迁移前快照保留，不作为当前路径索引。

## Chemical freezeout and meson ratios

[化学冻结线研究链](meson_freezeout_defaults_20261017_analysis/README.md) 收纳默认参数比较、
近期文献筛选、多项式族和 Andronic 族的有限参数探索、加密核验及 PNG 审阅。
固定九点 fine RMSE 为多项式 0.069104、Andronic 0.104031、Andronic 2018 默认 0.154025；
阶段结论仅适用于已采样候选和当前有限积分窗口，图像作者审阅待定。
[证据恢复说明](../../../data/outputs/results/relaxtime/meson_density/freezeout_review_20261022/README.md)
定位压缩保存的原始逐点记录与源码快照。后续研究由组会讨论后独立确定。

## Historical Evidence

| 逻辑类别 | 当前路径 | 语义 |
| --- | --- | --- |
| literature comparison | `historical/literature_comparison/` | 文献 target 对照和历史插值比较，不是 strict validation gate |
| meson-density plot review | `historical/meson_density/freezeout_kminus_piminus_mu_pi_100_analysis/` | freeze-out workflow 与 digitized target 的人工 plot review |
| Julia/Fortran validation history | `historical/validation/` | 历史 swap-validated 对照图，不是当前 regression truth |

这些目录有保存价值，但应在总索引中标为 `historical`，不应和当前 phase-guided transport 机制包混合。

## Charged RPA/GBU phase audit

`charged_phase_analysis_archive_20260909/` 记录当前 PR #311 审查所需的有限-q/q=0 对照和历史冻结线叠加。原始 CSV/PNG 仍保留在 `data/outputs/results/relaxtime/analysis/charged_rpa_phase_backend/`，但保持 diagnostic-only、未跟踪状态；该 index 只保存逐文件哈希、目录级清单和 `D:/w/jrt-ord` 的一致性证据。`freezeout_20260907_v2` 的 accepted smoke-production result 仍以 `data/outputs/results/relaxtime/meson_density/` 为正式 result-side 路径。

[μB 灵敏度历史诊断留存](charged_gbu_mub_sensitivity_20260912_analysis/README.md)
保存九批原始结果、q0/有限 q 同背景对照、失败和现存源码快照，明确早期脚本的来源缺口。
联合 T–μB 建议已由化学冻结线主线承接；等高图 PR #325 已合并，M4 作者审阅独立保留。

[正式 K⁺/π⁺ 生产链溯源审计](charged_gbu_kpi_provenance_20261207_analysis/README.md)
锁定 `freezeout_20260907_v2` 的 finite-q 生产链（逐 q 重算极化、频率积分自 ω=0 起、从属 gap 极点求和），
记录 419 个 source 快照文件的哈希复算、10 能量 × {K⁺, π⁺} 共 20 个通道点的逐位复现、
分量分解（`landau` ≤0.0078%、`bound`/`pair` 抵消因子 1.02→1.50）与低频指数测量（p=1.0000）。
该 run 记 `production_default=false`、产出 commit 在本 clone 不可达，图件已定为内部展示用、不作正文结果。

[论文 K⁺/π⁺ 冻结线数据溯源（Phase 1）](charged_gbu_kpi_paper_provenance_20261207_analysis/README.md)
把论文 Fig.1 与 Table 1 追到计算侧：曲线来自 `freezeout_defaults_20261017_fine/freezeout_ratios.csv`（q0 参考路线，`production_authorized=false`），
7.7 GeV 复算得 0.4154 / 0.3899；同一背景下的有限 q 结果为 0.5437，相差 30.9%，两条路线不可互换。
Table 1 追到冻结 shell 归档 + 重建脚本（最大密度差 2.8e-17）。并记录该图在计算侧登记为 `audit`、`manuscript_eligible=false`。

## Package Contract

新的 transport 分析包优先采用：

```text
<case>_analysis/
├── README.md
├── manifest.json
├── figures/
└── tables/
```

其中 README 负责范围和结论边界，manifest 负责输入/输出 hash 和生成 provenance，tables 负责可审计数值证据。图像不能单独承载机制结论。
