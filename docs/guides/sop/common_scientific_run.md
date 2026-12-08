# 公共科学计算生命周期 SOP

## 1. 目的与适用范围

适用于相结构、输运、介子热力学和介子数密度。日常工作按用途推进：

| 状态 | 要做的事 |
| --- | --- |
| `working` | 在热数据区探索，记录实际配置、口径和失败点。 |
| `manuscript-in-use` | 用确认过来源的数据导出单图，经论文仓同步到正文；每次只刷新受影响的图。 |
| `release-frozen` | 投稿、送审或返修定稿时，复核本稿的完整证据，再一次打包归档。 |

正式数值计算仍需专题 SOP 的收敛、失败点审计及适用的 regression/validation；目录名和图件导出都不能代替科学验收。

## 2. 非适用范围

- 不定义具体物理公式或替代公式文档。
- 不决定某个专题的积分节点、网格步长或容差。
- 不把探索性脚本自动变成稳定入口。
- 不授权改变 solver、mixed-meson 或 non-fixedmu joint-solve 语义。

## 3. 权威入口

- SOP 索引：`docs/guides/sop/README.md`
- 稳定脚本白名单：`docs/guides/scripts/README.md`
- 测试分层：`docs/dev/testing_governance.md`
- baseline 治理：`docs/guides/BASELINE_VERSION_MANAGEMENT.md`
- 输出路径治理：`scripts/dev/check_data_output_path_guard.jl`

具体计算必须使用专题 SOP 登记的稳定 CLI 或 `Models` 统一入口。

## 4. 物理口径、单位与参数约束

执行前必须写清：

- 温度、化学势、质量等外部输入是 MeV 还是 `fm^-1`；
- 使用 `mu_q`、`mu_B` 还是 flavor-resolved chemical potentials；
- `xi`、Polyakov loop 等无量纲量的定义；
- 模型配置来源和共享物理常数来源；
- 本次计算允许改变和必须保持不变的语义。

CLI 面向用户的 MeV 参数应显式命名；内部量遵循仓库自然单位约定。非法物理输入不得静默修正。

## 5. 输入配置及优先级

通用原则：

1. 先确定仓库内默认配置或命名 profile；
2. 再加载专题配置文件；
3. 最后应用显式 CLI 覆盖；
4. 运行产物必须保存最终有效配置，而不能只保存原始模板。

当工作流实际优先级不同，以专题 SOP 和代码实现为准。正式运行不应依赖未记录的 shell 历史或本地临时修改。

## 6. 环境与版本冻结

至少记录：

```powershell
julia --version
git rev-parse HEAD
git status --short
```

要求：

- 从仓库根目录使用 `--project=.`；
- CI 当前固定 Julia `1.12.5`，根项目兼容下限为 Julia `1.10`；
- 稳定 CLI 优先使用 `scripts/dev/run_with_sysimage.ps1` 或 `.sh`；
- sysimage 通过 wrapper 的 Julia/平台与实际构建输入校验；git commit 记录代码来源，纯文档提交不使缓存失效；
- 正式结果必须能定位到 git commit、argv、有效配置和输入数据版本。

工作树不干净不必自动阻断探索运行，但正式产物必须记录差异，并避免把未提交代码生成的结果误认为可长期复现基线。

## 7. Smoke 预检

Smoke 只验证：

- 环境能加载；
- CLI 参数能解析；
- 主链能运行最小输入；
- 约定产物和 manifest 能生成；
- 错误能够被显式报告。

Smoke 不验证：

- 网格或积分收敛；
- 全参数区间稳定性；
- 与文献或正式 baseline 一致；
- 论文结论可成立。

优先执行专题 SOP 登记的 smoke 命令，并保存输出到独立目录，禁止覆盖正式结果。

## 8. 收敛性验证

正式计算前必须识别所有可能改变数值结果的离散参数，例如：

- 动量、角度与频率积分节点；
- 截断、积分上限和奇点处理策略；
- T、化学势、密度或 `xi` 网格步长；
- solver 迭代上限、seed/continuation 策略；
- 插值、缓存或 threshold-subtraction 策略。

收敛证据至少应包含两个逐级加密配置对核心观测量、失败率和分支连续性的比较；具体配置与判据由专题 SOP 决定。分析结论与关键指标保留在 Markdown 或轻表，逐点对照放热数据区或正式产物目录。

已有证据可以复用：核对其数值实现及依赖、物理口径、有效配置、输入版本、参数域和观测量仍适用于本次任务，在本批说明或 manifest 中链接原始证据并说明适用范围。存在差异时说明其为何不影响适用性，或补充受影响部分的比较；不因一次新调用或纯文档提交而重做全部收敛测试。

不得仅为让测试通过而放宽容差。若调整容差，必须说明误差来源、物理意义和验证证据。

## 9. 正式计算命令

已有候选结果满足有效配置、完整性及 provenance 合同时，可直接进入第 13 节的本批产物验收，无需仅为取得 production 名称而重复运行。若需要的新配置或参数域没有对应结果，再执行正式计算。

正式命令必须满足：

- 使用专题稳定入口和 wrapper；
- 使用由收敛性证据支持的参数；
- 输出到新的 case 目录；
- 记录失败点和 provenance sidecar；
- 默认不覆盖已有正式 case；
- 运行期间的诊断开关不得静默变成正式口径。

正式运行前应保存最终命令或配置；运行后以 manifest 中的 effective config 为准核对实际生效参数。

## 10. 输出目录与产物合同

- 探索和大网格默认写到 Git 忽略的 `data/outputs/working/`。可设 `JRT_WORKING_ROOT`（如 `D:/DevData/Julia_RelaxTime/runs`）统一外置；已接入的 CLI 在未指定输出时新建独立目录。对其他脚本传入该目录下的显式输出路径。
- 默认工作目录里的 `run_meta.json` 保存代码提交与 dirty 状态、argv、处方和有效配置、失败数及原始失败记录的位置。未计算或无法统计时记 `null`，背景扫描的计数不得当作全流程失败数。数据可重跑；清理前确认没有在用图件或待归档证据引用它。
- 要保留的正式数值与配置沿用显式的 `data/outputs/results/` case；入稿图件用 `data/outputs/figures/` 的单图目录。历史冻结包原样保留。
- `docs/analysis/` 只新增 Markdown 结论和轻表；路径检查限制新增 CSV/TSV/JSON 为 1 MiB 以内。原始数据、PNG 和中间日志留在工作区。

正式数值 case 至少应包含：

- 主结果 CSV/JSON；
- `effective_config.json` 或 manifest 内等价快照；
- `run_manifest.json`；
- 失败点或失败计数；
- README/summary，说明用途、状态和已完成验证；
- 入稿图的 `plot_meta.json`；历史图保留自己的 `plot_manifest.json`。

## 11. Regression / Validation 验收

- Unit：公式局部关系、参数校验和纯函数行为。
- Integration：跨模块主链、CLI 和产物合同。
- Regression：当前代码与仓库内部 baseline 的数值漂移。
- Validation：当前代码与外部实现、文献或独立参考数据的一致性。
- Benchmark：性能变化，不承担正确性验收。

专题 SOP 必须指明最小适用层。若数值结果可能漂移而未运行 regression，必须明确原因和风险。

## 12. 失败点、断点续算与重跑

- 保留失败点坐标、异常类型和必要 solver diagnostics；
- resume 前核对现有输出 header 与有效配置是否兼容；
- 参数或口径改变时创建新 case，不在旧 CSV 上追加；
- `overwrite` 只用于明确的重建，不用于掩盖失败；
- 部分成功产物默认保持 diagnostic-only，直到失败点处置和完整审计完成。

## 13. Diagnostic 与 Formal Production 的边界

以下任一情况存在时，产物只能标为 diagnostic-only：

- 使用 smoke/低精度参数；
- 尚无收敛性证据；
- 非默认 solver、propagator、cache 或插值策略仍在诊断；
- 存在未解释失败点、分支跳变或非有限值；
- provenance 不完整；
- 对应 regression/validation 未执行或失败。

参数精度通过验证只说明配置得到支持；本批实际产物仍需完成以下验收。既有候选产物晋升时，在未冻结的说明或状态索引中记录证据和结论，保留已冻结文件及其 hash。

升格 formal production 至少需要：

1. 收敛性证据；
2. 完整 provenance；
3. 失败点审计；
4. 对应 regression，必要时 validation；
5. 人工确认物理口径和图像/表格含义。

## 14. 后处理与作图

探索可用工作区数据画草图。准备入稿时，按[绘图 SOP](workflows/figure_production.md)确认处方与输入，单步生成 PNG、PDF 与 `plot_meta.json`；论文仓负责选择和同步。发现异常时重跑受影响的 case 并刷新对应图件。

定稿时复核覆盖稿件主张的收敛性和失败点，编译并审阅 PDF。对准备冻结的稿件执行 [归档命令](../../../releases/README.md)，由它核对论文溯源、复制当稿实际使用的图和直接数据，并保存指定证据。需另行备份归档，Git 只保存轻索引。正式数值资格、作者决定及投稿状态以实际证据为准。

## 15. 关联公式、API 和测试

- [测试组织与入口规范](../../dev/testing_governance.md)
- [Baseline Version Management](../BASELINE_VERSION_MANAGEMENT.md)
- [脚本入口清单](../scripts/README.md)
- [API 文档总入口](../../api/README.md)
- `scripts/dev/check_docs_consistency.jl`
- `scripts/dev/check_data_output_path_guard.jl`

## 16. 最后验证记录

- 验证日期：2026-07-10
- 验证范围：目录职责、公共门禁和当前稳定入口规则
- 执行命令：`julia --project=. scripts/dev/check_sop_governance.jl`
- 状态：通过；authority map、必需章节、权威唯一性和复核周期检查为绿色
- 备注：公共 SOP 不替代专题数值 smoke 或 convergence evidence
