# PNJL Analysis Index

本目录是 PNJL 诊断证据集合，包含 Issue #130 phase-reference 证据线和独立的 Mott/复极点分析线。各 case 的 `manifest.json`、`decision.json` 和 `AUDIT.md` 是本 case 的边界；本索引只建立研究线和时间线，不把 diagnostic candidate 自动晋升为 production/reference。Issue #130 的 versioned import candidate 仍需独立 runtime compatibility audit。

## 查找和恢复旧版相图数据

[文件索引](artifact_aliases.tsv) 按本目录相对路径列出旧文件、保留副本和 SHA-256。V6、V7 和 Issue #130 分层脚本可直接读取共用输入。需要按旧清单逐项复核时，在仓库根目录运行下面的命令。目标目录必须尚未创建。

```powershell
python scripts/analysis/pnjl/phase_artifacts.py data/outputs/working/pnjl_replay
```

恢复后可从 `pnjl_replay` 读取原有文件布局。需要逐字复核历史报告和脚本时使用提交 `e70fa3b5`。

## Independent Mott evidence line

| 逻辑角色 | 当前路径 | 说明 |
| --- | --- | --- |
| Mott / complex-pole analysis | [`mott/`](mott/README.md) | `xi` 依赖、Mott 温度、介子谱、复极点机制和文献定位；独立于 Issue #130 phase-reference promotion |

该目录只是把已有的 PNJL/Mott namespace 收入 PNJL 域，不合并其分析结论、图像或输入到 C1/C2/CEP/Maxwell evidence package。

## Issue #130 Logical Groups

### C1 surface views

| 逻辑角色 | 当前路径 | 说明 |
| --- | --- | --- |
| `mu_xi_T` view | [`c1_surface_views/pnjl_c1_mu_xi_T_phase_surfaces_diagnostic_v2/`](c1_surface_views/pnjl_c1_mu_xi_T_phase_surfaces_diagnostic_v2/) | C1 诊断相面，包含 CEP temperature bracket view |
| `xi_T_mu` view | [`c1_surface_views/pnjl_c1_xi_t_mu_phase_surfaces_diagnostic_v1/`](c1_surface_views/pnjl_c1_xi_t_mu_phase_surfaces_diagnostic_v1/) | 同一 source run 的替代坐标投影 |

两者共享 C1 source run 和部分 summary/claim 表，但坐标语义和图 manifest 不同；当前保留为两个独立 view 以维护各自的 provenance。

### C2 phase surfaces and audits

`phase_surface_series/` 是本系列的统一只读 namespace 索引，包含 `analysis/v1` 到 `analysis/v7`、独立的 `analysis/v4_display16`，以及 `figure_layer/phase_surface_render_v1` 到 `v3`。原始 `c2_surface_views/` 和 `phase_reference/issue130_phase_reference_layers_v1/` 保持原位，作为稳定 source package；迁移映射、文件数、字节数和 inventory SHA-256 见 [`phase_surface_series/series_manifest.json`](phase_surface_series/series_manifest.json)。

| 逻辑子线 | 当前路径 | 状态/用途 |
| --- | --- | --- |
| surface versions | `c2_surface_views/c2_phase_surfaces_diagnostic_v1/` 到 `c2_surface_views/c2_phase_surfaces_diagnostic_v7_crossover_derived/` | 同一 C2 surface 线的版本化诊断；v5 是原生 support 基线，v6 在 v5 后处理结果上叠加 crossover endpoint expansion，v7 在 v6 上生成带 provenance 的 crossover 派生层 |
| visual variant | `c2_surface_views/c2_phase_surfaces_diagnostic_v4_visual_closed/`、`c2_surface_views/c2_phase_surfaces_diagnostic_v4_visual_closed_display16/` | v4 的视觉闭合和 display16 变体；不是 reference promotion |
| convergence/blocking | `c2_audits/c2_convergence_audit_v1/`、`c2_audits/c2_blocking_audit_v2/` | C0/C1/C2 比较、阻塞原因和 unresolved 状态审计 |
| review/follow-up | `c2_followups/c2_targeted_manual_review_v1/`、`c2_followups/c2_limited_feasibility_v1/`、`c2_followups/c2_cep_xi05_high_side_extension_v1/`、`c2_followups/c2_manual_bisection_v1/` | 人工复核、输入合同和后续补点，不是同一 surface case 的重复结果 |

### CEP and Maxwell evidence

| 逻辑阶段 | 当前路径 |
| --- | --- |
| local CEP pilot | `cep_maxwell/narrow_pilot/cep_narrow_pilot_v1/`、`cep_maxwell/narrow_pilot/cep_narrow_pilot_v2/` |
| Stage-C feasibility/replay | `cep_maxwell/stagec/cep_hybrid_stagec_offline_feasibility_v1/`、`cep_maxwell/stagec/cep_hybrid_stagec_certificate_feasibility_v2/`、`cep_maxwell/stagec/cep_hybrid_stagec_extrema_guard_feasibility_v1/`、`cep_maxwell/stagec/cep_hybrid_stagec_tolerance_replay_v1/` |
| cascade/shadow | `cep_maxwell/cascade_shadow/cep_cascade_production_shadow_v1/`、`cep_maxwell/cascade_shadow/cep_maxwell_endpoint_local_production_shadow_v4_full_31352083775/` |
| endpoint-local contract/shadow | `cep_maxwell/endpoint_local/pnjl_cep_endpoint_local_contract_feasibility_v2/`、`cep_maxwell/endpoint_local/pnjl_cep_endpoint_local_production_shadow_v4/`、`cep_maxwell/endpoint_local/pnjl_cep_endpoint_local_production_shadow_v4_20260813/` |
| Maxwell contracts | `cep_maxwell/maxwell_contracts/pnjl_maxwell_endpoint_candidate_feasibility_v1/`、`cep_maxwell/maxwell_contracts/pnjl_maxwell_endpoint_limit_contract_v1/`、`cep_maxwell/maxwell_contracts/pnjl_maxwell_tolerance_contract_feasibility_v1/` |
| algorithmic feasibility | [`algorithmic_feasibility/`](algorithmic_feasibility/README.md)；当前 case：`algorithmic_feasibility/criticality_feasibility_v1/` |

这些目录应按阶段串联，而不是把不同 run、不同 contract 和不同 verdict 的 CSV 合并到一个大目录。

### Phase-reference decision layer

| 层级 | 当前路径 | 作用 |
| --- | --- | --- |
| current freeze | [`phase_reference/phase_reference_current_state_freeze_v1/`](phase_reference/phase_reference_current_state_freeze_v1/) | 汇总当前 C1/C2/endpoint evidence 的状态冻结 |
| limited evidence | [`phase_reference/phase_reference_limited_evidence_audit_v1/`](phase_reference/phase_reference_limited_evidence_audit_v1/) | raw-curve coverage 和 shape audit |
| manual overlay | [`phase_reference/phase_reference_manual_overlay_promotion_audit_v1/`](phase_reference/phase_reference_manual_overlay_promotion_audit_v1/) | manual CEP/curve overlay 的晋升阻塞审计 |
| raw archive pointer | `raw_curve_archive_v1/` | 完整 raw curve 外部归档的 provenance 入口 |
| Issue #130 derived layers | [`phase_reference/issue130_phase_reference_layers_v1/`](phase_reference/issue130_phase_reference_layers_v1/) | `strict_reference_v1`、`derived_reference_v1`；精修前公开图为语义 v8，当前 display alias 为 v9；Figure 4 v2/v3/v4/v5 style candidates 位于 `data/outputs/figures/pnjl/phase_reference/issue130_phase_reference_v2/` 至 `..._v5/`，其 README/decision provenance 位于 [`phase_reference/issue130_display_candidates_v1/`](phase_reference/issue130_display_candidates_v1/)，v5 为作者接受的暂定最终 display-only 版本，Maxwell 低温 continuation 仅存在于 v9 render 层 |
| Issue #130 promotion gate | [`phase_reference/issue130_phase_reference_promotion_gate_v1/`](phase_reference/issue130_phase_reference_promotion_gate_v1/) | solver-free 作者审核与 promotion gate；`promotion_candidate` 不等于 reference write |

`phase_reference_*` 是汇总/决策层。它们可以引用下游 case，但不能取代下游 manifest、hash、失败点或 unresolved 语义。冻结包记录生成时的路径和 hash；本次 namespace 整理不重写这些历史快照。

详细入口见 [`phase_reference/README.md`](phase_reference/README.md)。

## Reading Order

1. 先读对应 case 的 `README.md` 和 `manifest.json`。
2. 再读 `AUDIT.md`、`decision.json` 和 `tables/claim_ledger.csv`。
3. 最后查看 figures 和派生表；不要把图面闭合、CEP midpoint 或 `s_shape_present` 自动解释为 physical promotion。
