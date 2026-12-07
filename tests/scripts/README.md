# 脚本与研究测试

此目录验证 CLI、研究诊断、仓库工具和产物契约。物理公式、数值原语和库接口在 `tests/unit/` 验证。需要复跑已完成研究时，可查阅 [研究脚本归档](../../scripts/research_archive/README.md)。

从仓库根目录运行 Julia 测试，使用 Julia 1.12.5，并先按[命令参考](../../docs/dev/agent_command_reference.md)准备根环境和 `test/` 环境。绘图相关用例使用 `scripts/plotting/`。

```sh
julia --project=. --threads=1 tests/scripts/runtests.jl
```

`SCRIPT_PROFILE=full` 为默认档。`SCRIPT_PROFILE=pr` 运行 CI 所需的稳定脚本和公式契约。`SCRIPT_PROFILE=core` 还涵盖原有代表性诊断和两项比较 oracle。`SCRIPT_FILES` 接收相对于本目录的测试路径，用逗号或分号分隔。性能用例可用 `SCRIPT_INCLUDE_PERF=1` 启用。
计时器契约要求一个 Julia 计算线程。

```sh
python -m pip install -r requirements.txt pytest PyYAML
python -m pytest tests/scripts/python
```

PDF 交付测试需要 Poppler 的 `pdfinfo` 和 `pdftotext`。工作流和平台适用条件见 [Python artifact contracts](../../.github/workflows/python-artifact-contracts.yml)。
