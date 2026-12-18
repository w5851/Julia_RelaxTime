# 论文级绘图 SOP

状态：`active` · 新图合同：`plot_meta_v3`

## 1. 适用范围与入口

探索趋势可直接画草图。准备进正文的图，一次生成 600 dpi PNG、单页矢量 PDF 和轻元数据；论文仓通过溯源表选择和同步。绘图只读取已保存的数值，不隐式启动求解器。

| 职责 | 入口 |
| --- | --- |
| APS 样式与曲线身份 | `config/plotting/candidate_aps_v2.toml`、`strict_aps_v2.toml`；[公共 API](../../../api/plotting/PlotStyle.md) |
| 导出、实测和轻元数据 | `scripts/plotting/plot_meta.py`、`plot_quality.py`、`plot_accessibility.py` |
| 重验实际字节和导出质量 | `scripts/plotting/validate_plot_artifact.py` |
| 图族内容选择 | 对应生成器；见[脚本索引](../../scripts/README.md) |

## 2. 数据与显示规则

- 对入稿输入核对处方、单位、网格、重复键、支撑域和失败状态。保留原有断点和可披露的估计，不手补失败点、不隐式平滑或外推。
- `strict` 使用已确认、有限且支撑合格的原始物理分支，不插值或补 connector；`audit` 允许说明失败、mask 或研究用参考。估计的 CEP midpoint 仍只作为内部或补充材料，并声明 bracket；经验共存支密度均值须声明 `coexistence_pair_not_cep_bracket`，不当作新数值点。
- 图注说明量、单位、参数、分支、筛选与显示变换。局部窗口保留源顶点和缺口，曲线离开视口不等于物理终止；源 `mu_q` 与显示 `mu_B` 显式换算。
- 用 `direct_input_records` 记录实际读取的 CSV/JSON；索引只负责定位时不列入。若 JSON 本身提供被绘制的物理值或实际筛选条件，它是直接输入。Git 提交记录代码；不为每张图复制工具或 SOP 快照。

## 3. 排版与最终尺寸门槛

按最终插入尺寸直接绘制，使用固定画布；不以 `bbox_inches="tight"` 改变宽度，
不把缩小后的 PNG 拼接或包进 PDF 冒充矢量曲线。修改论文中的缩放后重新测量。

| 检查项 | 执行规则 |
| --- | --- |
| 画布 | 项目基线：单栏 `3.375 × 2.5 in`，双栏 `6.75 × 4.6 in`；宽度上限 `7 in`。按内容调整高度时记录 `size_override_reason`，实际版心以论文模板为准。 |
| 字体 | 基准 13 pt；测量实际大写／数字字形，包括数学上下标，最终高度至少 **2 mm**。名义字号不能代替字形高度。 |
| 曲线与标记 | 最终线宽至少 **0.5 pt**，landmark 的实际形状宽高至少 **1 mm**。参数须有颜色之外的区分方式，可用形状、直接标签或线型；相态已占用线型时，参数采用独立形状／文字。普通 support marker 按图族需求选择，默认 line-first／landmark-only。 |
| 刻度 | 四侧内向主／小刻度；线性轴默认每对主刻度间一个小刻度，log 轴用相应 locator。更密刻度须说明；数字必须代表真实刻度值，显示精度不代表数值误差。 |
| 标签 | 数学变量、正体单位、圆括号单位；保留反粒子横杠、上下标和数值／单位间距。`mu_q` 与 `mu_B` 不混用，转换须声明。 |
| 相与分支 | 区分 first-order、crossover、spinodal、confirmed CEP、bracket、unresolved 和 nonconverged；不只靠颜色表达。一阶标签同时交代转变和分支含义。 |
| 多面板 | 共用信息只出现一次：列参数、行量纲、底行 x 标签；独立范围在图注说明。网格、log 轴和统一 y 范围按科学目标选择。 |
| 缩放区间 | 用 `placement_limits` 计算字形／线宽／marker 的缩小下限及 PNG 像素／profile 的放大上限。无可用区间时改布局；双栏单图不得直接视为合格单栏图。 |

2 mm 字形、0.5 pt 曲线、1 mm 数据标记和圆括号单位依据
[APS Style Basics](https://journals.aps.org/authors/style-basics)；13 pt、四侧刻度、画布、
7 in 上限、600 dpi PNG 和 PDF 主交付是项目选择。目标期刊要求另行核对。

### 颜色与参数辨识

[PRD 作者指南](https://journals.aps.org/prd/authors) 要求文字或符号提供含义并引用
WCAG。本项目按 [WCAG 2.2 1.4.11](https://www.w3.org/TR/WCAG22/#non-text-contrast)
检查理解内容所需的曲线相对邻近背景至少 3∶1；这是对引用标准的执行口径，
不是 PRD 页面另列的数值条款。颜色不能是唯一参数编码。

用 `plot_accessibility.py` 检查曲线标识和对比度，透明填色使用合成后的邻近背景。轻元数据只保存对比度最小值。作者目视核对颜色以外的标识、图例与实际曲线。仅历史内部 PNG 审阅有 1.5 mm 紧凑字形例外。

### 解析与几何基线的使用

基线用于回答具体物理问题，是项目分析建议。先确认基线与图中量的定义相容，再决定叠图、单列比值或用正文表格比较。

1. 对 RS 扫描，说明固定的温度、化学势、质量、Polyakov 背景和物种弛豫时间，以及熵是否包含势项。无质量、固定背景和固定弛豫时间下的标量核可以给出几何参考；完整 PNJL 量通常不同时满足这些假设。
2. 叠图时以不同线型和图例标明 `massless RS reference`，写清归一化点。相对零点的偏离与扫描两端的净变化分别定义。偏离参考的部分包括质量、统计背景、弛豫和归一化等变化，不能统称“纯动力学贡献”。
3. $T_{\rm eff}=T\mathcal R(\xi)^{1/4}$ 是无质量气体的能量密度匹配；领先阶为 $T(1-\xi/6)$。它不等同于 PNJL 中任意特征温度的精确重标。讨论二阶曲率时须使用同阶展开；$\mathcal R^{-1/4}=1+\xi/6-29\xi^2/360+\cdots$ 本身已含负曲率。
4. 图件若要区分某个机制，应优先比较同背景分项或控制计算。仅凭曲线外观或扣除解析参考，不为动力学效应分配百分比。额外坐标轴只有在映射明确、可读且不误导时使用。

### 图例

先在子图空白处布置图例，跨面板共享的物种、模型和参数可分置于不同子图。默认不用整图顶部图例。试过调整面板分组、纵轴留白和图注后仍放不下时，再说明外置理由。图例与面板号都应避开数据，检查最终 PDF。

- 同一物理量、相同自变量的模型比较优先同轴叠画。线型编码模型，颜色和标记编码参数，避免为每个模型拆一排。强弱信号可按参数组拆行，图注明示独立量程。
- 禁止仅用两个裸数字表示温度和化学势。图内可写变量及单位，或以 (a)–(d) 对应图注中的明确条件。共享纵轴须对所有面板都成立，首次出现的权重、下标和归一化要解释。
- 热力学等高图标出扫描上下限，按需采用浅色填充、细等值线和少量数值，或带刻度色条。无效网格保留遮罩，不为去锯齿越界填值。区分积分失效、求解失败与已证实相边界。
- 用同一约束和同一谱定义核对拐点。先比较网格、积分下限及分物种贡献，再解释物理机制。根数变化仅给出候选区间，不能据位置重合断言因果。机制诊断叠图可独立交付。

检查全部可见图例：遮挡曲线或端点、相互覆盖、图内图例越出宿主轴、文字重叠或裁切均失败。相邻主刻度拥挤时减少主刻度并保留次刻度；纵轴独立时在图注说明，核对相对变化与量程，避免视觉放大微小斜率。

## 4. 单步交付

1. 复用图族和共享样式。在最终插入尺寸下用 `deliver_figure` 输出单图目录的 `fig.png`、`fig.pdf`、`plot_meta.json`。论文在用图的源路径放在计算 checkout 内，可在 `data/outputs/figures/<domain>/<figure>/<version>/` 保留版本。未提交草图在作者要求下可原位替换，先在临时目录完成三件套及质检。已提交或冻结的图件按既有版本规则保留。
2. 导出时验证字形、线宽、刻度、重叠、对比度和 PDF 实际页数、嵌入字体及光栅内容。PDF 检查需要 `pdfinfo`、`pdffonts`、`pdfimages`。`plot_meta.json` 小于 10 KB，记录图 ID、代码提交和 dirty 状态、物理处方、直接输入和输出 SHA-256、质检结果及最值。临时调试信息可放热数据区。
3. 看实际 PNG，核对图意、最终字号、低值幅度和图例。发现问题时只重做该图，并同步同源的新版本；图件通过质量检查不能代替收敛证据或作者决定。

~~~powershell
python scripts/plotting/validate_plot_artifact.py path/to/plot_meta.json
~~~

## 5. 论文同步与定稿

计算仓负责图本身和直接来源；当前正文选图只在论文仓 `My_Paper/figures_provenance.tsv` 维护。各稿用相对字面路径引用图件。按图名或表中的路径同步：

~~~powershell
# 在论文仓根目录运行
python My_Paper/scripts/sync_figures.py pion_kaon_spectra.pdf --source data/outputs/figures/spectra/v3/fig.pdf
python My_Paper/scripts/check_figures_provenance.py --strict-release --manuscript pnjl_aniso_transport
~~~

同一 `observable_group` 的正文图与相关数值表应使用同一处方；若为有意比较，在表中说明作者已确认的理由。图件同步会检查实际引用与跨图处方。投稿、送审或返修定稿时再按[归档命令](../../../../releases/README.md)集中保全数据和收敛证据。

## 6. 历史图包

历史 `plot_manifest.json`、bundle、PNG 接受记录、`publication_clean_current.json`、`promotion.json` 和 `asset_registry.json` 保留原字节。复核历史图时仍可使用旧验证路径；精确快照用 `--snapshot --code-ref <full-sha>`。当前核验把非数据索引和渲染辅助源码漂移作审计说明；直接数值和图件继续严格校验。旧内部审阅图要定稿时先换成合格交付，或记录明确的作者例外。

共享工具改动验证对应公共测试，图族改动验证受影响图族。普通出图无需求解器回归或全仓盘点。

图族规则：[输运](../../../analysis/relaxtime/phase_guided_transport/plotting_case_contract.md)、[PNJL 三维相图](../../../analysis/pnjl/phase_surface_series/plotting_case_contract.md)。
