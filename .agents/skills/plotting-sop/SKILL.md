---
name: plotting-sop
description: 用 Julia_RelaxTime 的共享样式和数值来源生成或审阅论文图，单步交付 600 dpi PNG、矢量 PDF 和轻量 plot_meta.json。
---

# 项目绘图 SOP

按[绘图 SOP](../../../docs/guides/sop/workflows/figure_production.md)核对直接数据、处方、失败点和显示变换。草图可在工作区快速迭代。

1. 复用对应图族和[公共样式 API](../../../docs/api/plotting/PlotStyle.md)。新入稿图用 `deliver_figure` 在单图目录一次导出 `fig.png`、`fig.pdf` 与 `plot_meta.json`，自动核对尺寸、字形、线宽、刻度、重叠、对比度和 PDF 实际内容。直接输入保存 CSV/JSON 与 SHA-256，物理选择写进图注。
2. 看实际 PNG 核对图意与可读性；需要重验时运行 `validate_plot_artifact.py <plot_meta.json>`。变化仅涉及一张图时重做该图，由论文仓用 `sync_figures.py` 更新全部共用位置。
3. 历史图包只读，按旧 `plot_manifest.json` 或 `--snapshot --code-ref <full-sha>` 复核。论文定稿资格看实际证据和作者决定；图件技术质检通过只证明交付质量。
