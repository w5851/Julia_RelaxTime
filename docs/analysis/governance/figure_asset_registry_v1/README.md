# Figure Asset Registry v1

本轮工作已由 PR #220/#222 完成。任务记录见
[历史归档](../../../dev/archived/2026-08-16_历史绘图资产清理与退役任务单.md)；下文为当时的盘点与执行说明。

`asset_registry.json` 与同目录清理记录为冻结历史，不再随论文选图更新。
论文图的采用由论文仓 `My_Paper/figures_provenance.tsv` 维护；需要再盘点时写入新的临时目录。

这是历史 PNG/PDF/SVG 退役流程的 PR A dry-run 报告。它只盘点 Git 已跟踪的 `data/outputs/figures` 资产；当前工作树中的未跟踪 C1/C2/pilot 文件被排除且未修改。

## 文件

- `asset_registry.json`：逐文件 hash、格式元数据、manifest/provenance 关联、仓库内文本引用和 review group。
- `cleanup_candidates.csv`：按 case/variant 聚合的人工审核项。
- [`relocation_execution_v1.json`](relocation_execution_v1.json)：P1 Mott 正式图件的迁移前后路径及 SHA-256。
- `cleanup_preflight_v1.json` 和 `retirement_execution_v1.json` 的历史清理快照可从 Git 恢复。

## Namespace follow-up

P1 Mott/isentropic production case 的正式图像已从
`data/outputs/figures/relaxtime/paper_p1_mott_phase_isentropic/production_20260531/`
迁移到
`data/outputs/figures/relaxtime/mott_phase/paper_p1_mott_phase_isentropic/production_20260531/`。
这是图像 namespace 整理，不是数值迁移：`data/outputs/results/relaxtime/paper_p1_mott_phase_isentropic/production_20260531/`
和 `data/reference/pnjl/paper_p1_mott_phase_isentropic_20260531/` 保持原路径和内容不变。

`asset_registry.json`、`cleanup_candidates.csv` 和 `author_review_decisions.md` 保留库存、来源与人工审查信息。
当前图件路径见目标目录下的 `plot_manifest.json`，迁移前后字节一致的记录见 `relocation_execution_v1.json`。

## 语义

- `contract_case`：已有 `plot_manifest_v1` 的新合同 case，默认保留。
- `legacy_manifest`：有历史 manifest 但不符合新 schema，默认保留为 `legacy`。
- `legacy_unregistered`：没有可识别的新 manifest，必须先确认论文/报告引用。
- `owner_review_only`：只表示需要作者判断，不表示允许删除或移动。

仓库内引用由脚本扫描 Git tracked 文本文件得到；论文、supplement、报告和幻灯片等仓库外引用仍为未知。registry 明确记录 `delete_performed=false`、`move_performed=false`，本报告不提供删除接口。

需要进行新的清理审查时，先用 `scripts/plotting/build_figure_cleanup_preflight.py` 重新生成 preflight，再用 `scripts/plotting/build_figure_retirement_manifest.py` 校验执行记录；两者都不执行文件操作。

## 重建

在仓库根目录运行：

```powershell
python scripts/plotting/inventory_figure_assets.py `
  --root data/outputs/figures `
  --registry docs/analysis/governance/figure_asset_registry_v1/asset_registry.json `
  --candidates docs/analysis/governance/figure_asset_registry_v1/cleanup_candidates.csv `
  --overwrite
```

如需仅在本机检查未跟踪 pilot，显式加入 `--include-untracked`，但不得把该结果直接作为 PR B 的删除清单。
