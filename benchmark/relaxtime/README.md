# benchmark/relaxtime

本目录用于 relaxtime、散射、传播子和介子热力学性能/数值 oracle 探针。

当前推荐入口：

- `transport_e2e_panel.jl`：12 点端到端单线程输运面板（`invariant_mass_v1` 与 `ward_moller_sphere_invariant_v1`），支持 `final`、`threaded`、`oracle`、`oracle_dense`、`refined` 等标签。
- `transport_e2e_oracle.jl`：隔离 QuadGK 独立热积分对照，需显式叠加 `benchmark/` 环境。
- `compare_transport_panel.py`：端到端面板与历史对照/独立 oracle 的配对校验器。
- `bench_transport_components.jl`：A/耦合、17 道率→τ、锁定分支体黏滞导数与末端输运积分的分项重放计时。
- `bench_transport_amplitude_allocations.jl`：预建表后 17 道振幅核的堆分配测量。
- `bench_transport_mixed_threshold.jl`：中性混合 η 轻对阈值压力点基准。
- `benchmark_transport_production_entrypoint.jl`：当前默认扫描入口（`invariant_mass_v1`）的重复性与完整计时。
- `transport_runner_timing.jl`：原样调用 phase-guided CLI，记录加载/扫描的 wall、GC、JIT 与累计分配；`TRANSPORT_RUNNER_TIMING_PATH` 指定新的 TOML 输出。
- `benchmark_transport_phase_branches.jl`：局部分支续接与通用多种子池的同点对照。
- `benchmark_quadgk_oracle_smoke.jl`：用隔离 QuadGK 对照当前固定 hybrid B0 实部，并报告 oracle error estimate 与相对差；不设 correctness gate。
- `benchmark_total_cross_section_hotspot.jl`：总截面热点路径；`BENCH_PROFILE=0` 仅运行 benchmark，省略长循环 profiling。
- `bench_differential_cross_section.jl`：微分截面、阈值、积分边界与振幅组合计时；`BENCH_SAMPLES` 控制采样数。
- `benchmark_bulk_viscosity_derivatives.jl`：体黏滞导数路径。
- `bench_bu_double_integral_phase_e3.jl`：BU 双积分点计算。
- `bench_meson_density_ad_diagnostic_chain.jl`：介子数密度 AD 诊断链。

历史 `benchmark_adaptive_nodes*.jl`、`benchmark_with_roots.jl` 和 `comprehensive_benchmark.jl` 保留为旧策略演化记录，不是稳定入口；它们的旧 strategy keyword 不代表当前 API。

旧 5 维 `thermal_weighted` / `GroupedThermalProjection` / `StreamedThermalValidation` 基准脚本已随旧实现退役；已验收的新旧对比、独立 oracle 验收和复算命令见
[不变量质量输运分析](../../docs/analysis/relaxtime/invariant_mass_transport_analysis/README.md)与
[输运采样指南](../../docs/guides/scripts/transport_sampling_qualification.md)。

环境初始化和显式叠加命令见上级 [benchmark README](../README.md)。
