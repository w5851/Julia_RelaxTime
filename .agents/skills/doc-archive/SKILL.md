---
name: doc-archive
description: 使用 scripts/dev/archive_docs.jl，将已完成、明确取消或被替代且已有终止依据的活动任务文档归档，保留正文并核对元数据与引用。
---

# 活动文档归档

先核对 [任务记录](../../../docs/dev/README.md)、终态和有效引用。完成的任务用默认状态 `completed`。取消或被替代时给前两条命令同时加上 `--status cancelled` 或 `--status superseded`，并提供 `--reason <原因>`。未完成的事项留在活动区。

```powershell
julia --project=. scripts/dev/archive_docs.jl --dry-run <filename.md>
julia --project=. scripts/dev/archive_docs.jl <filename.md>
julia --project=. scripts/dev/archive_docs.jl --check <archived-filename.md>
```

按需指定 `--date YYYY-MM-DD`。遇到已有目标先核对任务归属，保留原文件。确认正文移入 `docs/dev/archived/`，原活动路径已移除，且 `title`、`archived`、`original`、`archived_date` 齐全。更新仍有效的链接和台账，报告归档路径与检查结果。
