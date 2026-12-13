---
name: api-doc-authoring
description: 编写或重组 Julia_RelaxTime 计算 API、稳定脚本及前后端数据契约文档，说明计算路线、字段与单位、实际错误语义和完整示例，并维护相关导出索引。
---

# 让读者从输入得到结果

1. 先写清读者要算什么、需要什么输入、推荐哪个入口。对照 `src/models/Models.jl`、`src/models/entrypoints.jl` 或稳定脚本、调用方与测试确认行为。修订单个参数时聚焦它的直接影响。
2. 给出最小可执行示例。构造输入或链接准备步骤，展示一次计算和结果读取。新增或修改的示例实际运行一次。
3. 接口参考写完整签名、位置与关键字参数、类型、默认值、单位和值域。解释改变使用方式的多重派发、返回字段和顺序、数组与坐标对应、缺失值、失败状态及可见副作用。
4. 让读者能决定何时改用辅助函数。说明上下游、适用条件和稳定性。公式和物理判据链接到原文，迁移与兼容说明放在用法之后。

## 按变化核对

- Julia 导出变化时核对目标模块和聚合模块，在根目录运行 `julia --project=. scripts/dev/generate_api_export_index.jl`，检查符号是否关联到人工说明。
- HTTP 与前端按实际路由检查[请求和响应](references/frontend-contract.md)。脚本按参数解析和落盘结果检查。
- 主题重组参考 [Models 分类](references/models-taxonomy.md)和 [API 导航](../../../docs/api/README.md)，检查上下游链接。
- 最后运行 `julia --project=. scripts/dev/check_docs_consistency.jl`。发现接口设计问题时单列建议，文档仍描述实际行为。
