# Julia_RelaxTime 协作指南

默认用中文沟通。项目以 `include` 组织 Julia 模块，根环境为 `Project.toml`，兼容 Julia 1.10，CI 使用 1.12.5。

## 从任务出发

| 要做的事 | 从哪里开始 |
| --- | --- |
| 配置环境、跑测试或基准 | [命令速查](docs/dev/agent_command_reference.md) · [测试分层](docs/dev/testing_governance.md) |
| 找到计算入口和调用关系 | [架构概览](docs/architecture/agent_overview.md) · [Models 入口](src/models/entrypoints.jl) |
| 运行扫描或生产脚本 | [稳定脚本与 sysimage](docs/guides/scripts/README.md) |
| 保存研究结果和论文证据 | [科研运行流程](docs/guides/sop/common_scientific_run.md) · [证据留存](docs/analysis/governance/research_evidence.md) |

1. 先看 Git 状态，保留无关修改和未跟踪文件。多人协作时，每个文件或逻辑块由一人写入。
2. 目标明确就直接推进。收到“继续”时，从对话、已有 issue 或 PR 和实际产物恢复进度。只有共享设计或明确要求才另建任务文档。
3. 修改 `src/models/`、`src/relaxtime/` 或 `src/simulation/` 前，沿入口看调用方与对应测试。先跑最相关的检查，再针对剩余风险扩大范围。
4. 交付时说明实际变化、验证结果和未确认的部分。已有授权覆盖的步骤连续完成，范围或外部影响发生实质变化时再确认。

## 计算与验证

- 统一使用 `Models` 入口。保持混合介子选支规则和非 `FixedMu` 模式的联合求解语义，除非任务明确涉及这些规则。
- 内部用自然单位。名称标明单位，如 `T_inv_fm`、`T_MeV`、`sigma_fm4`。公共输入复用 `src/utils/ValidationUtils.jl` 检查有限性、正值和网格兼容性。参数错误给出清楚的 `ArgumentError`，保留可恢复警告。
- 沿用模块顶部显式导入、相对导入和 include 守卫。类型与模块用 PascalCase，函数用 snake_case。稳定输入用具体类型，保留现有 NamedTuple 调用。热点优先减少分配和动态派发。
- 新行为用公式、单位、极限、异常或数值漂移验证。求解器、扫描、截面与输运改动按影响选取单元、集成、回归和外部验证。smoke 要快速、确定、离线。改入口或配置时检查实际生效值。
- 保持原基线和容差。确需调整时给出误差来源、原基线差异及新判据的依据。性能改动用 profiling 或基准支持，包括 `@inline`、`@inbounds` 等优化。QuadGK 对照仅在 [benchmark 环境](docs/decisions/0006-isolate-optional-numerical-oracles.md)启用。

## 文档和数据放在哪里

| 内容 | 位置 |
| --- | --- |
| API、CLI、HTTP 或数据契约 | `docs/api/`，使用步骤放 `docs/guides/`。接口变更同步说明单位、值域、顺序、失败和缺失值。HTTP 以实际路由为准 |
| 模块边界、长期决策、物理公式与方法 | 分别放 `docs/architecture/`、`docs/decisions/`、`docs/reference/` |
| 研究结论与小型汇总 | `docs/analysis/<domain>/<case>_analysis/`。区分实测、推导条件和机制假设，保留配置、代码、输入及失败点 |
| 工程设计与进度 | `docs/dev/` 的 active、backlog、archived。当前摘要原位更新，`docs/notes/` 和 `docs/superpowers/` 保持只读 |
| 探索数据与正式结果 | 临时网格和日志放 `data/outputs/working/` 或 `JRT_WORKING_ROOT`。保留结果和图分别放 `data/outputs/results/`、`data/outputs/figures/` |

稿件图保存 PNG、PDF 和 `plot_meta.json`。论文仓的 `My_Paper/figures_provenance.tsv` 选择图件，由 `sync_figures.py` 拉取。定稿时归档引用数据，`releases/` 保留索引。保留历史发布包及验收记录。文献代理仅在明确要求时依[协作协议](docs/analysis/governance/literature_to_implementation_protocol.md)使用，BibTeX 由论文仓维护。

## 维护约定

- 测试文件用 `test_*.jl`，基准用 `bench_*.jl` 或 `benchmark_*.jl`。清理旧实现前查清消费者，连同失去用途的专属测试一起评估。
- 共享规则写在本页，专项步骤写入 `.agents/skills/`。修改技能后运行 `julia --project=. scripts/dev/sync_claude_skills.jl` 生成 Claude 适配文件。
- 提交标题用一行概括暂存内容，前缀沿用仓库惯例。
