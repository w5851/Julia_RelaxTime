# Models 工作流主题 API

本目录是 `Models` 统一入口下工作流能力的主题主目录，说明输运、介子和相图计算的稳定调用路径。

## 阅读顺序

- 用户入口：见 [Overview.md](Overview.md)
- 职责核心：见 [CoreConcepts.md](CoreConcepts.md)
- 导出 API 全集：见 [generated/Exports.md](generated/Exports.md)

## 覆盖范围

本主题覆盖以下公开入口：

- `Models.solve_gap_and_transport`
- `Models.solve_transport_from_equilibrium`
- `Models.solve_gap_and_meson_point`
- `Models.solve_meson_point_from_equilibrium`
- `Models.solve_meson_density_from_meson_point`
- `Models.solve_gap_and_meson_density_point`
- `Models.solve_charged_meson_density_point`
- `Models.run_charged_gbu_freezeout_scan`
- `Models.solve_meson_thermo_from_meson_point`
- `Models.solve_gap_and_meson_thermo_point`
- `Models.run_scan_pipeline`
- `Models.run_phase_pipeline`
- `Models.run_production_phase_pipeline`

## 目录职责

- [Overview.md](Overview.md)：给首次使用者的统一入口页
- [CoreConcepts.md](CoreConcepts.md)：解释 workflow 输入分层、职责边界与 provider 桥接
- [generated/Exports.md](generated/Exports.md)：自动生成的公开导出索引

## 旧领域文档的关系

- [docs/api/relaxtime/workflow/TransportWorkflow.md](../../relaxtime/workflow/TransportWorkflow.md) 保留为 transport 领域细节页
- [docs/api/pnjl/MesonMassWorkflow.md](../../pnjl/MesonMassWorkflow.md) 保留为 meson 领域细节页
- [docs/api/relaxtime/workflow/MesonDensityWorkflow.md](../../relaxtime/workflow/MesonDensityWorkflow.md) 保留为介子数密度 workflow 领域细节页
- [MesonThermoWorkflow.md](MesonThermoWorkflow.md) 说明介子热力学 workflow 与 CSV 合同
- [带电 RPA、BU 与 GBU](../../relaxtime/meson_density/ChargedGBUResearchWorkflow.md) 说明 PNJL BQS 背景上的单点和冻结线产额

本目录不替代这些领域文档，而是从 `Models` 稳定入口视角组织它们。workflow 子模块和参数适配器属于实现细节。
