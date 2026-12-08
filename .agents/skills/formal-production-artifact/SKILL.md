---
name: formal-production-artifact
description: 验收 Julia_RelaxTime 的正式数值产物，判断现有收敛证据能否复用，并在稿件定稿时归档实际使用的数值与证据。
---

# 正式数值产物

从 [SOP 索引](../../../docs/guides/sop/README.md) 选择专题；一般规则见[公共生命周期](../../../docs/guides/sop/common_scientific_run.md)。

- 探索扫描默认进 `working`。保留有效配置、代码版本、处方、失败点；在 `docs/analysis/` 只留结论和轻表。
- 先复核与本批相同的物理口径、实现、参数域和观测量。已有数据与证据符合要求时直接验证，不为生产标签重算；对发生变化的部分补收敛比较和失败审计。正式数值用显式结果目录，以专题 regression/validation 和本批输出定资格。
- 如需入稿，使用 `plotting-sop` 导出单图，由论文仓同步。继续引用有效证据，无需为每次同步新建生产记录。
- 投稿、送审或返修定稿时，复核稿件实际使用的数据、收敛与失败边界；按[归档入口](../../../releases/README.md)打包该稿并登记轻索引。冻结和作者确认沿用当前授权。

交付时说明产物、已验证范围及实际剩余缺口。
