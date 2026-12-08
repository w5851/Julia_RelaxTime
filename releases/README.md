# 投稿证据归档

定稿时按目标稿件复核实际采用的处方、收敛范围、失败点说明以及论文 PDF。先在论文仓运行：

```powershell
python My_Paper/scripts/check_figures_provenance.py --strict-release --manuscript pnjl_meson_mott_xi
```

核对稿件与溯源表已提交后，从计算仓根目录执行（Windows 使用 NTFS；Linux/macOS 使用支持硬链接的本地文件系统）：

```powershell
python scripts/dev/pack_manuscript_release.py pnjl_meson_mott_xi `
  --archive-dir D:/DevData/Julia_RelaxTime/releases `
  --release-id 20261208-r1 `
  --evidence docs/analysis/relaxtime/meson_freezeout_defaults_20261017_analysis/README.md
```

按本次核对结果重复传入 `--evidence`，覆盖该稿全部关键数值主张；可附 `run_meta.json`、收敛比较和失败点表。脚本检查文件及其字节，证据能否支持主张仍需人工判断。不同 checkout 可用 `--paper-root <paper/My_Paper>` 指定论文目录。日常预演加 `--preview`：可以用当前工作树生成测试 ZIP，报告图件定稿缺口，不写正式索引。

ZIP 只收目标稿正文实际引用的图、对应 sidecar 和数据、筛选后的 TSV，以及指定证据。v3 图按 `direct_inputs` 收集，旧包按匹配该 PDF 的原 manifest 收集其固定 CSV/JSON 输入。包内 `release_manifest.json` 记录代码和数据路径映射；`SHA256SUMS.txt` 逐件校验。明确批准的本地图例外只归档现有图和例外说明。

脚本复读校验后才发布 ZIP，正式归档标为只读，拒绝覆盖同名文件。计算仓只保留 `releases/<paper_id>_release.json`（归档位置、SHA-256、大小、两仓提交）；另行备份 ZIP。版本标签、提交索引和投稿按作者确认执行。
