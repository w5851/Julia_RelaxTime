# MesonThermoWorkflow

## 定位

`MesonThermoWorkflow` 是 `Models` 统一入口下的介子热力学 workflow。

当前第一版目标很窄：

- 复用 `Models.solve_gap_and_meson_point` 的平衡态与介子质量主链
- 在双通道 meson set 上补齐 mesonic pressure；当前已验证 `π/K` 与 `π/sigma_pi`
- 给出用户可消费的最小 EOS 合同：
  - `P_meson`
  - `P_meson_qp`
  - `P_meson_ld`
  - `P_quark_meanfield`
  - `P_total`
  - `entropy`
  - `epsilon`
  - `trace_anomaly`

当前派生热力学量有两种实现状态：

- `stable` / `strict BW`：已切到 `Omega_total -> Models.model_thermo -> ForwardDiff`
- `phase-shift`：已接入同一总线入口，当前默认直接走 `omega_total_ad`

当前 workflow 还支持局部的 pressure reference 治理：

- `pressure_reference_mode = :raw_absolute`：保持当前原始绝对压强口径
- `pressure_reference_mode = :vacuum_subtracted_mu0`：对 `P_quark_meanfield / P_total` 扣除预先给定的近零温 `μ=0` mean-field 参考压强
- `pressure_reference_value`：当启用 `:vacuum_subtracted_mu0` 时传入的常数基线，单位 `fm^-4`

该 reference 只平移 mean-field / total pressure 零点，不改变 `P_meson` 本身；总派生量仍通过 `Omega_total -> Models.model_thermo -> ForwardDiff` 统一给出。

对 phase-shift meson thermo，`LD cutoff` 的默认治理也已调整为：

- `ld_cutoff_mode = :match_model_lambda`
- 即默认取 `\Lambda_{LD} = \Lambda_{PNJL}`

其中 `:match_qmax` 仍保留为 legacy 对照口径，适合做 cutoff sensitivity 或回看旧结果时显式启用。

## 公开入口

- `Models.solve_meson_thermo_from_meson_point`
- `Models.solve_gap_and_meson_thermo_point`
- `Models.build_meson_thermo_contract_row`

后处理签名：

`Models.solve_meson_thermo_from_meson_point(meson_point; formulation::Symbol=:stable, kwargs...)`

完整 workflow 签名：

`Models.solve_gap_and_meson_thermo_point(T_fm::Real, mu_fm::Real; formulation::Symbol=:stable, kwargs...)`

两个入口均支持 `formulation=:stable`、`:strict_bw`、`:phase_shift`，默认 `:stable`。
`T_fm`、`mu_fm` 使用 `fm^-1`；压力及 EOS 字段使用自然单位 `fm^-4`。
后处理入口将 `kwargs` 传给所选 pressure kernel。完整入口把 `thermo_kwargs`
传给 pressure kernel，把其余参数传给 `Models.solve_gap_and_meson_point`；
`derive_thermo=false` 时仍返回所选介子压力结果，但将总热力学派生字段标记为未计算。

完整入口按 formulation 只追加一个字段：

- `:stable` -> `meson_thermo`
- `:strict_bw` -> `strict_bw_meson_thermo`
- `:phase_shift` -> `phase_shift_meson_thermo`

不支持的 `formulation` 会抛出 `ArgumentError`。

迁移期间，`Models.solve_strict_bw_meson_thermo_from_meson_point`、
`Models.solve_gap_and_strict_bw_meson_thermo_point` 及对应的
`solve_phase_shift_*_meson_thermo*` 限定名仍可调用；它们只转发到统一入口并选择
对应口径，不作为单独导出的入口。

## 口径

当前实现支持三类 pressure 口径：

1. `stable_meson_pressure`
2. `strict_bw_stage1_reduced_pressure`
3. `phase_shift_current` / `phase_shift_gbu_reference`

其中：

- `stable` 与 `strict BW` 直接消费 `meson_results[:pi/:K].mass/gamma`
- `phase-shift` 复用现有 propagator / polarization / weighted-phase 链
- workflow 已验证 `π/K` 与 `π/sigma_pi` 两套双通道组合；当前仍不主动扩到 full nonet

## 返回结构

完整 workflow 返回值保留原 `meson_point` 字段，并按所选 formulation 追加上文对应的单个字段。

核心字段：

- `T_fm`
- `workflow`
- `channel_set`
- `primary_channel`
- `secondary_channel`
- `P_meson`
- `P_meson_qp`
- `P_meson_ld`
- `P_quark_meanfield`
- `P_total`
- `delta_P_vs_no_meson`
- `P_meson_over_P_total`
- `P_pi_qp`
- `P_pi_ld`
- `P_K_qp`
- `P_K_ld`
- `P_primary`
- `P_secondary`
- `P_primary_qp`
- `P_primary_ld`
- `P_secondary_qp`
- `P_secondary_ld`
- `entropy`
- `epsilon`
- `trace_anomaly`
- `equilibrium_converged`
- `phase_structure`
- `phase_shift_variant`
- `ld_cutoff`
- `ld_cutoff_mode`
- `ld_threshold_mode`
- `pressure_reference_mode`
- `pressure_reference_value`
- `thermo_derivation_mode`

## CSV 合同

`Models.build_meson_thermo_contract_row` 会输出第一版最小平铺字段：

- `T_MeV`
- `muB_MeV`
- `workflow`
- `channel_set`
- `primary_channel`
- `secondary_channel`
- `P_meson`
- `P_meson_qp`
- `P_meson_ld`
- `P_total`
- `P_quark_meanfield`
- `epsilon`
- `entropy`
- `trace_anomaly`
- `P_meson_over_P_total`
- `delta_P_vs_no_meson`
- `P_pi_qp`
- `P_pi_ld`
- `P_K_qp`
- `P_K_ld`
- `P_primary`
- `P_secondary`
- `P_primary_qp`
- `P_primary_ld`
- `P_secondary_qp`
- `P_secondary_ld`
- `equilibrium_converged`
- `phase_structure`
- `phase_shift_variant`
- `ld_cutoff`
- `ld_cutoff_mode`
- `ld_threshold_mode`
- `pressure_reference_mode`
- `pressure_reference_value`
- `thermo_derivation_mode`

## Canonical Scan

仓库内现已提供首个 canonical `mu_B = 0` 扫描脚本：

- `scripts/relaxtime/run_phase_shift_meson_thermo_scan.jl`

当前脚本约定：

- 默认 case：`phase_shift_current + pi/sigma_pi + mu_B=0 + xi=0`
- 输出目录内至少包含：
  - `scan.csv`
  - `README.md`
  - `effective_config.json`
  - `run_manifest.json`
- `scan.csv` 的核心平铺字段来自 `Models.build_meson_thermo_contract_row`
- 为避免 CSV 歧义，脚本落盘时会把 `channel_set` 编码为无逗号形式；解释双通道结果时仍优先使用 `primary_channel / secondary_channel`
- 正式文献比较可在脚本侧启用 `--pressure-reference vacuum-subtracted-mu0 --reference-t-mev <T_ref>`；脚本会先求一次近零温参考态，再把基线通过 workflow 统一并入 `Omega_total`

## 当前边界

- `phase_structure` 当前固定写为 `unknown`，尚未与 phase pipeline 做正式联动
- `QP / LD` 目前只在 phase-shift pressure 口径下显式输出；stable / strict BW 仍为空值
- 兼容字段 `P_pi/P_K` 仍保留，但当第二通道切到 `sigma_pi` 时，更应使用 `primary/secondary` 字段解读合同
- 当前三类 meson thermo workflow 的总热力学派生量都应标记为 `omega_total_ad`
- canonical `mu_B = 0` 脚本与最小结果目录已落地，但图资产仍未在脚本内自动生成
- 已沉淀 point-level fixedpoint、canonical path 与 plot-review regression baseline
- 尚未建立 external literature validation gate
- 尚未做 channel 扩张决策
