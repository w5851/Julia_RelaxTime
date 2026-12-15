# 介子稿 BQS 背景修正：2026-12-15

稿件使用的有限窗口 q0 参考计算，非完整有限动量生产结果。历史精细、标准文件只提供两套能量网格；冻结线参数、BQS 均匀夸克背景、正负电荷通道重新计算，未插值或跳过失败点。

- `freezeout_ratios.csv`、`points/`：100 对，失败 0。每行可追到 `fine/points/` 的背景和两条正通道，再比对四通道动量壳。K⁺ 零频端点 62 点/195 壳示警，不能据此声称零频极限成立。
- `fine/`、`standard/`：直接调用冻结线入口的 100、96 个正通道结果及源码快照。版本、命令、源文件摘要和工作区证据见 `run_manifest.json`。保留旧版和失败实验。
- [数值和图件验收](../../../../../../docs/analysis/relaxtime/q0_bqs_branch_20261215_v1_analysis/REPORT.md) 包含同输入核对、分支证据、完整对照和局限。绘图命令：`python scripts/analysis/relaxtime/plot_q0_bqs_branch.py`，已有目录不覆盖。

