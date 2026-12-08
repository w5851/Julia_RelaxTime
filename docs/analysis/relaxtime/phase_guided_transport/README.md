# Phase-guided transport

## 当前接口

输运稿的实际选图及源路径维护于论文仓 `My_Paper/figures_provenance.tsv`。2026-12-03 的居中 Mott 机制与 π/K 谱已接入稿件，选图应与实际 TeX 一致。

[publication_clean_current.json](publication_clean_current.json) 和
[Ward/Møller promotion.json](../../../../data/outputs/results/relaxtime/transport/ward_moller/ward_moller_sphere_20261121_v1/formal_promotion_v1/promotion.json)
是冻结的历史选择和晋升记录，不随图件迭代维护；旧清单按原路径追溯。
数值源说明见 [Ward/Møller 1867 点](../../../../data/outputs/results/relaxtime/transport/ward_moller/ward_moller_sphere_20261121_v1/README.md)，
附录窄窗见 [阈值复算](../../../../data/outputs/results/relaxtime/transport/mott_threshold/ward_moller_manuscript_20261121_v1/README.md)。

## 旧流程记录（迁移前视角）

以下为当时用词和恢复线索；当前论文选图以本页开头为准。


2026-11-21 的输运稿审阅已改用
[Ward/Møller 新结果](../../../../data/outputs/results/relaxtime/transport/ward_moller/ward_moller_sphere_20261121_v1/README.md)：
原 1867 个背景点逐值保留，重新计算全部过程率，并重绘谱、输运及高密机制图。
该数值包附带的审阅图为 `png_review`，配套正文状态为 `agent_review`；其数值、图件和来源由该目录的
`numerical_manifest.json` 与五图 bundle 绑定。当前论文 Fig. 2–6 的矢量交付是独立阶段，具体文件由
[2026-11-25 矢量图包 manifest](../../../../data/outputs/figures/relaxtime/transport/phase_guided/ward_moller_manuscript_20261125_vector/plot_manifest.json)
记录，并由下方 current selector 选择；不要将初始审阅 PNG 与当前矢量交付混为同一交付阶段。

附录图 7 单独复算了 π、K、σ 的阈值窄窗和孤立混合标量热积分。入口见
[冻结数值与复算说明](../../../../data/outputs/results/relaxtime/transport/mott_threshold/ward_moller_manuscript_20261121_v1/README.md)
及[图件清单](../../../../data/outputs/figures/relaxtime/transport/mott_threshold/ward_moller_manuscript_20261121_v1/plot_manifest.json)。

当前正式层为 **Møller 口径全网格 + 论文矢量交付**（两级制）。唯一选择入口是
[current](publication_clean_current.json)。
独立的 `publication-clean` 图层概念已于 2026-11-25 废止：它只在早期数值精度不足时成立，
而 `ward_moller_sphere_20261121_v1` 已提供精度达标的 1867 点全网格。
旧 `publication_clean_v15`（cm 口径）与 `publication_clean_v14` 已随该废止令退役，
历史可由 commit `f4b9aa0b` 追溯。该接受记录保留为历史；当前稿件审阅采用上面的 Ward/Møller 候选。
正文的科学解释与审阅状态由论文的 `writing_package/00_status.md` 管理。

2026-12-03 生成的 stage3/stage4 PNG 与矢量包属于新处方的计算样本审阅：其 manifest 标记为
`semantic_status = new_prescription_computed_samples`、`publication_scope = internal_review`，
且未被 current selector 选中。当前入口仍选择上述已接受的 2026-11-25 论文矢量交付。

2026-12-03 的 Fig. 5 居中 Mott 窗口一度覆盖了 11-21 正式数值层的六个 CSV 和 physics_audit.json。
这七份文件已按原 numerical_manifest 恢复；原图件验收哈希与数值晋升记录均有效。
要复核 12-03 的 Fig. 5 和 Fig. 2，请在临时 checkout 检出 a7fbe4bdbcd9e52fc447191b4c1076dc51bafa75
（Fig. 5 输入来自 9b6ca626ee6a91ce5870d123c778464a548e27c7），按各自的 plot_manifest.json 校验。
两个审阅包及原始清单继续保留，旧路径指向当时 checkout 的字节。
后续机制审阅应写入新目录。重跑后处理脚本
analyze_ward_moller_manuscript.py 时，用 --results 指向数据源、用 --out 指向独立的输出目录；
默认 --window frozen 复核正式网格上的窗口。只有输入含 12-03 的加密点时才使用 --window centered。

历史 CM 图层的数值源为[η 加密正式网格](../../../../data/outputs/results/relaxtime/transport/threshold_cache_upgrade_20261021/full_rs_eta_augmented_20261029_v1/README.md)：
1867 点，1810 个前驱原值、9 个原坐标重算值和 48 个新增 ξ 点。
图中使用实际计算值，不平滑、不插值。精度结论覆盖已经执行的分层、联合代表点、
完整网格有效性和局部积分检查，不等于所有点的统一误差上界。

- 图件与复现规则：[绘图合同](plotting_case_contract.md)。
- 计算、验收与研究边界：[统一状态](../threshold_cache_upgrade_20261021_analysis/production_plan_20261023.md)。
- π、K、η、σ 的局部结构：[Mott 分析](../threshold_cache_upgrade_20261021_analysis/mott_local_bumps_20261028.md)。

## 诊断图入口（2026-11-25 退役）

`figures/` 与 `results/` 下的 `relaxtime/transport/diagnostics` 整目录（约 59.9 MB：eta_refinement、
mott_slopes、sigma_spectrum、sigma_checks、sigma_curvature、sigma_asymptotics、sampling_anomalies）
已随 publication-clean 层废止一并退役。需要考古时按 commit `f4b9aa0b` 取回：

```bash
git checkout f4b9aa0b -- data/outputs/figures/relaxtime/transport/diagnostics
git checkout f4b9aa0b -- data/outputs/results/relaxtime/transport/diagnostics
```

2026-11-06 退役 8 组已被完整参考或新布局替代的中间图：η 初轮 fine、other-Mott 的
pilot/pilot_precision/main_grid、σ 谱 v1、σ 渐近 v1–v3。共移除 251 个图件及配套文件（约 45 MiB），
不复制新的备份；数值计算包继续保留。最终 v4 审阅依赖的一份 v3 图形审阅单独保留。
恢复这些中间图使用提交 `703c23d234bfebd107a9f1acc7179a8290bd1640`。

保留图像、manifest、冻结源码与审阅记录未重绘或改写。
[路径映射](../../../../config/plotting/artifact_locations.toml) 使旧记录可解析到新位置，核验仍要求原始 bytes/hash；
现行说明使用新链接，冻结记录中的旧路径只表示生成时位置。

## 旧资产退役

2026-11-06 按作者意见，让被取代的完整旧包退出当前分支：v1–v13 的图像、
显示点表、孤立 manifest、重复源码 ZIP、旧 raw/收敛表及只服务这些版本的生成器和测试一并退役。
只证明旧版本自身仍完整的交叉引用不构成保留理由；退役不新增全量备份或逐文件清单。
v14 和最初 full-RS 试排的重复图件及审阅副本也已退役。

**v14 是已验收的 1819 点前驱，不能称为未收敛结果。**
以下 v15/v14 资产仅作为历史证据保留，不属于当前 Ward/Møller 计算或论文图件入口：

- v15 的数值包、晋升与验收依据、PNG/PDF、冻结源码和实际字体定位记录，均用于追溯旧 cm 口径图层。
- v15 使用的 v14/raw 绘图模块，以及 1819 点前驱和独立收敛资格，属于旧图层的生成与验收链。
- v14 的版式 manifest 曾由 v15 PNG 生成器读取，v15 自身也保存了冻结副本；复核旧图时需从 Git 恢复对应版本。
- v15 先前指针绑定的历史元数据，以及旧图层相关的 Mott 结果和回归基线。

当前 Ward/Møller 数值和图件的来源分别由上文链接的 `numerical_manifest.json` 与 current selector 指定；不要将旧 v15/v14 绘图依赖视为当前生产依赖。

旧 v1–v13 数值不用于当前物理预言。需要调查旧算法误差时，从 Git 恢复对应版本，
在独立 checkout 中复现；当前基线中的小规模受控比较已记录旧 κ/λ 漂移的收敛原因。

本次退役前的完整版本为
`6a3d08663c845587ae457fbe1c90173e0e5dcc25`；例如可用
`git show 6a3d08663c845587ae457fbe1c90173e0e5dcc25:<repository-relative-path>`
查阅某份旧记录，或在独立 checkout 恢复整套历史入口。
更早已退役的 557 张 PNG 见提交 `bad5f98ce99ffd81a9ff0f60336a6c3c32a3d44a`。
Git 历史保留原始证据，不承诺当前分支仍可运行每个历史生成器。
