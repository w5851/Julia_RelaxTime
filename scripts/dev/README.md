生成项目依赖图（简要说明）

目的：自动化生成 `src/` 内的模块/文件依赖图，并输出为 Mermaid Markdown，放在 `docs/architecture/dependencies.md`。

快速使用：

```powershell
# 在项目根执行（Windows）
julia --project=. scripts/dev/gen_deps.jl
```

生成依赖审计报告：

```powershell
julia --project=. scripts/dev/analyze_deps.jl
```

文档一致性检查：

```powershell
julia --project=. scripts/dev/check_docs_consistency.jl
```

科学计算 SOP 权威映射与结构检查：

```powershell
julia --project=. scripts/dev/check_sop_governance.jl
```

该门禁以 `config/governance/docs_authority_map.toml` 为机读单一来源，检查 active SOP 的路径、唯一权威范围、稳定入口白名单、必需章节、旧入口模式和复核周期。首期只约束 `docs/guides/sop/`，不一次性阻断全部历史文档。

## 生成 API 导出索引

`src/models/exports_public.jl` 是 `Models` 导出的唯一来源。下面的命令更新总索引。

```powershell
julia --project=. scripts/dev/generate_api_export_index.jl --module-file src/models/exports_public.jl --output docs/api/generated/models/ModelsExportIndex.md --title "Models Export API Index"
```

更新主题索引时，使用其页首的 **Source module files**、**Generated page** 和 **Topic filter**。每个源文件传一个 `--module-file`，每个主题符号传一个 `--include-symbol`。用 `--output` 和 `--title` 指定输出路径与页面标题。

索引统计导出声明在 `docs/api/` 正文中的提及情况。接口语义和示例以主题文档为准。

归档元信息补齐（历史文档一次性修复）：

```powershell
julia --project=. scripts/dev/backfill_archived_frontmatter.jl
```

Benchmark 阈值检查：

```powershell
julia --project=. scripts/dev/check_benchmark_thresholds.jl
```

散射截面热点基准（legacy vs fast_path）：

```powershell
julia --project=. scripts/dev/benchmark_total_cross_section_hotpath.jl
```

总截面固定点 baseline 导出：

```powershell
julia --project=. scripts/dev/export_total_cross_section_fixedpoint_baseline.jl
```

PNJL 扫描固定点 baseline 导出：

```powershell
julia --project=. scripts/dev/export_pnjl_scan_fixedpoint_baseline.jl
```

unit skip/deprecated 门禁检查：

```powershell
julia --project=. scripts/dev/check_unit_skip_policy.jl
```

active 文档治理检查（命名 + 归档触发）：

```powershell
julia --project=. scripts/dev/check_active_docs_governance.jl
```

根依赖与 agent 指令治理检查：

```powershell
julia --project=. scripts/dev/check_dependency_policy.jl
julia --project=. scripts/dev/check_agent_instructions.jl
```

- `check_dependency_policy.jl` 强制可选数值 oracle 与根 runtime/test 环境隔离。
- `check_agent_instructions.jl` 检查共享指令来源与命令指南链接；篇幅建议仅用于维护提示。

数据与图像输出路径门禁：

```powershell
julia --project=. scripts/dev/check_data_output_path_guard.jl
julia --project=. scripts/dev/check_data_output_path_guard.jl --base origin/main --head HEAD
```

该门禁禁止新增默认输出回流到根目录 `outputs/results`，禁止新增 tracked PNG/SVG/PDF 正式图像资产写入 `data/outputs/results/`，并禁止新增非图像/非 `plot_manifest.json` 资产写入 `data/outputs/figures/`；正式图像应写入对应的 `data/outputs/figures/`，CSV/JSON/README/audit/logs 应留在 `data/outputs/results/`。唯一例外是结果治理中登记的 immutable charged GBU `freezeout_20260907_v2` 哈希绑定历史包；它不得复制为新 case，新的 smoke 运行仍使用 figure-side 输出。

过程跟踪使用对话或已有 issue/PR。仅在需要共享设计或用户要求时维护任务文档。

可复现安装（推荐）：

```powershell
npm install
```

手动渲染 SVG（可选）：

```powershell
npm run deps:render
```

输出文件：`docs/architecture/dependencies.md`（脚本覆盖）
辅助文件：`docs/architecture/dependencies.mmd`、`docs/architecture/dependencies.svg`

注意：当前脚本为 MVP：
- 只解析 `include("...")` 和 `using .Module` / `import .Module`（带点号的内部模块引用）
- 忽略第三方包依赖（通过 `Pkg.dependencies()` 可单独导出）
- 在发现循环依赖时会在输出中列出强连通分量

后续增强建议：
- 将 `web/js` 的 ES module import 解析加入图
- 在 CI 中加入自动检查并阻止新增循环依赖
- 使用 `docs/architecture/dependency_rules.md` 维护目录级依赖矩阵

---

## 归档开发文档

将已完成或明确取消/被替代的 `docs/dev/active` 直接 Markdown 子文件迁移到 `docs/dev/archived`，添加元信息并保留原文字节。状态与引用责任见[开发文档治理](../../docs/dev/README.md)。

### 交互式归档

```powershell
julia --project=. scripts/dev/archive_docs.jl -i
```

### 批量归档指定文件

```powershell
julia --project=. scripts/dev/archive_docs.jl file1.md file2.md
```

### 使用自定义日期归档

```powershell
julia --project=. scripts/dev/archive_docs.jl -d 2026-01-15 file1.md
```

### 验证已归档文件格式

```powershell
julia --project=. scripts/dev/archive_docs.jl --check 2026-01-15_file1.md
```

### 预览归档操作（不实际执行）

```powershell
julia --project=. scripts/dev/archive_docs.jl --dry-run file1.md
```

默认 `--status completed`；取消或被替代须指定 `--status cancelled` / `--status superseded` 和 `--reason "终止原因"`，预览与执行参数保持一致。

- 帮助、预览和检查不创建目录或文件；路径以脚本所在仓库为准。
- 预览和执行都拒绝已有目标、范围外路径及链接重定向；批量先检查所有计划，执行失败不回滚已完成项。
- 写入临时文件并验证后，通过硬链接发布目标，再核对源文件未变后删除源文件；文件系统不支持硬链接时安全失败。
- `--check <文件...>` 检查本批元数据；省略文件名检查全目录。只解析平面标量 frontmatter，核对字段类型、日期和终止原因，错误返回非零退出码。
- 迁移后由调用者更新有效引用和 ledger 路径；脚本不自动修复历史文档。

## 输运固定点基线候选

[export_transport_fixedpoint_baseline.jl](export_transport_fixedpoint_baseline.jl) 为[输运固定点回归](../../tests/regression/relaxtime/test_transport_fixedpoint_regression.jl)生成候选 CSV。已接受的数据位于 [baseline_transport_fixedpoints_v1.csv](../../tests/baselines/relaxtime/baseline_transport_fixedpoints_v1.csv)；候选的比较与接受遵循[基线管理指南](../../docs/guides/BASELINE_VERSION_MANAGEMENT.md)。

### 计算与输出契约

- 计算脚本预设的 13 个 `(T, mu, xi)` 点，固定各味 `tau=1`、`compute_tau=false`，求得平衡态后计算剪切黏度、电导率和体黏度。这组固定弛豫时间结果用于内部回归，不承担完整弛豫时间计算或正式数值生产。
- CSV 列为 `T,mu,xi,eta,sigma,zeta`。T/mu 使用内部自然单位 fm^-1，xi 无量纲；输运量含义见[输运 API](../../docs/api/relaxtime/transport/README.md)。点位、求解器及积分设置以脚本为准。
- 必须传 `--output <new-candidate.csv>`；既有文件、目录或链接均被拒绝，没有覆盖选项。
- `--backend` 仅支持 `models`。缺失参数、已有目标和 `--help` 在加载数值模型前处理。
- 导出器保留显式 `HADRON_SEED_5` 初值；当前固定点回归使用 `seed_state=nothing`。两者的初值策略并不相同，回归通过不能证明候选一定可以导出。求解失败会报告具体点位；调整初值策略属于数值语义变更，需单独验证。
- 先生成同目录临时文件，检查每点收敛、有限性以及完整列/点位顺序，再通过硬链接发布完整新文件。目标文件系统需支持硬链接；不支持时返回失败，不改用可能覆盖目标的退路。
- 计算或校验失败不会留下目标候选 CSV。临时文件会清理；并发出现同名目标时保留对方文件并失败退出。生成成功仍只是候选，不修改基线消费者。
- 这些文件保护属于本导出器；其他历史导出器的参数、覆盖行为和失败处理需分别核对。

### 生成与验证

生成一次新的临时候选：

```powershell
$candidatePath = Join-Path $env:TEMP ('transport_candidate_' + [guid]::NewGuid().ToString('N') + '.csv')
julia --project=. scripts/dev/export_transport_fixedpoint_baseline.jl --output $candidatePath
```

旧基线的针对性回归：

```powershell
julia --project=. -e 'ENV["REGRESSION_FILES"]="relaxtime/test_transport_fixedpoint_regression.jl"; include("tests/regression/runtests.jl")'
```

文件操作与失败处理的轻量检查：

```powershell
julia --project=. tests/scripts/config/test_transport_baseline_export.jl
```

夹具检查不加载物理模型；修改计算参数或真实调用路径时还应运行实际候选导出与对应回归，保持既有数值基线不变。
