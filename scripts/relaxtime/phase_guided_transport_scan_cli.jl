module PhaseGuidedTransportScanCLI

include(joinpath(@__DIR__, "..", "utils", "working_runs.jl"))
using .WorkingRuns: new_working_dir

if !isdefined(Main, :TransportSamplingScanConfig)
    Base.include(Main, joinpath(@__DIR__, "transport_sampling_scan_config.jl"))
end

struct PhaseGuidedScanOptions
    mode::Symbol
    outdir::String
    case_name::String
    xi_values::Vector{Float64}
    muB_values::Vector{Float64}
    alpha_T_values::Vector{Float64}
    T_values::Vector{Float64}
    propagator_xi_policy::Symbol
    sigma_cache_policy::Symbol
    tau_p_nodes::Union{Nothing,Int}
    tau_angle_nodes::Union{Nothing,Int}
    tau_phi_nodes::Union{Nothing,Int}
    tau_n_sigma_points::Union{Nothing,Int}
    channel_diagnostics::Bool
    compute_bulk::Bool
    dry_run::Bool
    overwrite::Bool
    resume::Bool
    p_num::Int
    t_num::Int
    phase_anchor_policy::Symbol
    phase_reference_root::Union{Nothing,String}
    phase_reference_layer::Symbol
    phase_reference_mode::Symbol
    sampling_profile::Union{Nothing,String}
    channel_workers::Int
end

function print_usage(io::IO=stdout)
    println(io, "Usage: julia --project=. scripts/relaxtime/run_phase_guided_transport_scan.jl [options]\n")
    println(io, "Options:")
    println(io, "  --sampling-profile <name|path>  背景、A、热平均及末端积分（默认 $(Main.TransportSamplingScanConfig.DEFAULT_SCAN_PROFILE)）")
    println(io, "  --channel-workers <n>  invariant_mass 各散射道并发数（默认 1）")
    println(io, "  --mode <a|b|fixed-muB-phase-scaled|fixed-T-sparse-muB>  扫描模式（推荐使用描述性模式名）")
    println(io, "  --outdir <dir>               输出目录（默认在工作区新建 case）")
    println(io, "  --case-name <name>           输出记录中的 case 名称（default manual_case）")
    println(io, "  --xi-list v1,v2,...          连续 xi 采样列表（required）")
    println(io, "  --muB-list v1,v2,...         mode a/b 使用的离散 muB 列表（required）")
    println(io, "  --alphaT-list v1,v2,...      mode a 的 T/T_phase 倍率列表（default 1.0,1.1,1.2)")
    println(io, "  --T-list v1,v2,...           mode b 的固定温度列表（required for mode b）")
    println(io, "  --propagator-xi-policy <match_thermo|isotropic>  σ(s)/propagator 的 ξ 口径 (default match_thermo)")
    println(io, "  --sigma-cache-policy <invariant_mass>    唯一支持的连续不变质量缓存策略")
    println(io, "  --tau-p-nodes <int>          透传到底层 τ 平均散射率动量节点")
    println(io, "  --tau-angle-nodes <int>      透传到底层 τ 平均散射率 cosθ 节点")
    println(io, "  --tau-phi-nodes <int>        透传到底层 τ 平均散射率 φ 节点")
    println(io, "  --tau-n-sigma <int>          透传到底层 σ(s) 的 t 积分点数（仅指定 48 时沿用 invariant_mass_v1）")
    println(io, "  --p-num <int>                主平衡态与 bulk 的热力学动量节点 (default profile p96)")
    println(io, "  --t-num <int>                主平衡态与 bulk 的热力学角节点 (default profile cos24)")
    println(io, "  --phase-anchor-policy <direct_coexistence|reference_interpolation>  mode a 一阶相变温度锚点 (default direct_coexistence)")
    println(io, "  --phase-reference-root <dir>  Issue #130 candidate root（默认使用仓库内 candidate）")
    println(io, "  --phase-reference-layer <accepted|strict|render>  candidate layer (default accepted)")
    println(io, "  --phase-reference-mode <runtime|strict|diagnostic>  accepted runtime (default), explicit strict, or diagnostic view")
    println(io, "  --channel-diagnostics        输出每点每通道的 τ^-1 贡献明细 CSV")
    println(io, "  --compute-bulk               显式开启体粘滞 ζ 计算（默认开启）")
    println(io, "  --no-compute-bulk            显式关闭体粘滞 ζ 计算")
    println(io, "  --dry-run                    仅生成 sampling plan/README/provenance，不执行计算")
    println(io, "  --resume                     若 result CSV 已存在则跳过已有点")
    println(io, "  --overwrite                  覆盖已有输出")
    println(io, "  -h, --help                   显示帮助")
end

function _parse_float_list(raw::AbstractString)
    vals = Float64[]
    for item in split(String(raw), ',')
        s = strip(item)
        isempty(s) && continue
        push!(vals, parse(Float64, s))
    end
    return unique(sort(vals))
end

function parse_args(args::Vector{String}; report_working::Bool=false)
    Main.TransportSamplingScanConfig.reject_retired_sampling_flags(args)
    opts = Dict{Symbol,Any}(
        :mode => nothing,
        :outdir => nothing,
        :case_name => "manual_case",
        :xi_values => nothing,
        :muB_values => nothing,
        :alpha_T_values => Float64[1.0, 1.1, 1.2],
        :T_values => Float64[],
        :propagator_xi_policy => :match_thermo,
        :sigma_cache_policy => :invariant_mass,
        :sampling_profile => Main.TransportSamplingScanConfig.DEFAULT_SCAN_PROFILE,
        :channel_workers => 1,
        :tau_p_nodes => nothing,
        :tau_angle_nodes => nothing,
        :tau_phi_nodes => nothing,
        :tau_n_sigma_points => nothing,
        :p_num => 12,
        :t_num => 6,
        :phase_anchor_policy => :direct_coexistence,
        :phase_reference_root => nothing,
        :phase_reference_layer => :accepted,
        :phase_reference_mode => :runtime,
        :channel_diagnostics => false,
        :compute_bulk => true,
        :dry_run => false,
        :overwrite => false,
        :resume => false,
    )

    i = 1
    while i <= length(args)
        arg = args[i]
        function require_value()
            i == length(args) && error("missing value for $(arg)")
            i += 1
            return args[i]
        end

        if arg == "--mode"
            mode_raw = lowercase(strip(require_value()))
            if mode_raw in ("a", "fixed-mub-phase-scaled", "fixed_mub_phase_scaled")
                opts[:mode] = :mode_a_fixed_muB_phase_scaled
            elseif mode_raw in ("b", "fixed-t-sparse-mub", "fixed_t_sparse_mub")
                opts[:mode] = :mode_b_fixed_T_sparse_muB
            else
                error("unsupported mode: $(mode_raw)")
            end
        elseif arg == "--outdir"
            opts[:outdir] = require_value()
        elseif arg == "--case-name"
            opts[:case_name] = strip(require_value())
        elseif arg == "--xi-list"
            opts[:xi_values] = _parse_float_list(require_value())
        elseif arg == "--muB-list"
            opts[:muB_values] = _parse_float_list(require_value())
        elseif arg == "--alphaT-list"
            opts[:alpha_T_values] = _parse_float_list(require_value())
        elseif arg == "--T-list"
            opts[:T_values] = _parse_float_list(require_value())
        elseif arg == "--propagator-xi-policy"
            policy = Symbol(strip(require_value()))
            policy in (:match_thermo, :isotropic) || error("unknown propagator xi policy: $(policy) (expected: match_thermo|isotropic)")
            opts[:propagator_xi_policy] = policy
        elseif arg == "--sampling-profile"
            opts[:sampling_profile] = require_value()
        elseif arg == "--channel-workers"
            opts[:channel_workers] = parse(Int,require_value())
        elseif arg == "--sigma-cache-policy"
            policy = Symbol(strip(require_value()))
            policy === :invariant_mass || throw(ArgumentError("only invariant_mass sampling is supported"))
            opts[:sigma_cache_policy] = policy
        elseif arg == "--tau-p-nodes"
            opts[:tau_p_nodes] = parse(Int, require_value())
        elseif arg == "--tau-angle-nodes"
            opts[:tau_angle_nodes] = parse(Int, require_value())
        elseif arg == "--tau-phi-nodes"
            opts[:tau_phi_nodes] = parse(Int, require_value())
        elseif arg == "--tau-n-sigma"
            opts[:tau_n_sigma_points] = parse(Int, require_value())
        elseif arg == "--p-num"
            opts[:p_num] = parse(Int, require_value())
        elseif arg == "--t-num"
            opts[:t_num] = parse(Int, require_value())
        elseif arg == "--phase-anchor-policy"
            policy = Symbol(strip(require_value()))
            policy in (:direct_coexistence, :reference_interpolation) ||
                error("unknown phase anchor policy: $(policy) (expected: direct_coexistence|reference_interpolation)")
            opts[:phase_anchor_policy] = policy
        elseif arg == "--phase-reference-root"
            opts[:phase_reference_root] = require_value()
        elseif arg == "--phase-reference-layer"
            layer = Symbol(strip(require_value()))
            layer in (:accepted, :strict, :render) || error("unknown phase reference layer: $(layer)")
            opts[:phase_reference_layer] = layer
        elseif arg == "--phase-reference-mode"
            mode = Symbol(strip(require_value()))
            mode in (:runtime, :strict, :diagnostic) || error("unknown phase reference mode: $(mode)")
            opts[:phase_reference_mode] = mode
        elseif arg == "--channel-diagnostics"
            opts[:channel_diagnostics] = true
        elseif arg == "--compute-bulk"
            opts[:compute_bulk] = true
        elseif arg == "--no-compute-bulk"
            opts[:compute_bulk] = false
        elseif arg == "--dry-run"
            opts[:dry_run] = true
        elseif arg == "--overwrite"
            opts[:overwrite] = true
        elseif arg == "--resume"
            opts[:resume] = true
        elseif arg in ("-h", "--help")
            print_usage()
            exit(0)
        else
            error("unknown option: $(arg)")
        end
        i += 1
    end

    isnothing(opts[:mode]) && error("--mode is required")
    isnothing(opts[:xi_values]) && error("--xi-list is required")
    isnothing(opts[:muB_values]) && error("--muB-list is required")

    Main.TransportSamplingScanConfig.configure_profile!(opts,args;phase_guided=true)

    mode = opts[:mode]
    Int(opts[:p_num]) > 0 || error("--p-num must be positive")
    Int(opts[:t_num]) > 0 || error("--t-num must be positive")
    if mode == :mode_a_fixed_muB_phase_scaled
        isempty(opts[:alpha_T_values]) && error("mode a requires non-empty --alphaT-list")
    elseif mode == :mode_b_fixed_T_sparse_muB
        isempty(opts[:T_values]) && error("mode b requires non-empty --T-list")
    end

    mode_dir = mode == :mode_a_fixed_muB_phase_scaled ? "mode_a_fixed_muB_phase_scaled" : "mode_b_fixed_T_sparse_muB"
    case_name = isempty(strip(String(opts[:case_name]))) ? "manual_case" : String(opts[:case_name])
    working = isnothing(opts[:outdir])
    root = normpath(joinpath(@__DIR__, "..", ".."))
    outdir = working ? new_working_dir(root, "relaxtime", "phase_guided", mode_dir) : String(opts[:outdir])

    parsed = PhaseGuidedScanOptions(
        mode,
        outdir,
        case_name,
        Float64.(opts[:xi_values]),
        Float64.(opts[:muB_values]),
        Float64.(opts[:alpha_T_values]),
        Float64.(opts[:T_values]),
        Symbol(opts[:propagator_xi_policy]),
        Symbol(opts[:sigma_cache_policy]),
        opts[:tau_p_nodes] === nothing ? nothing : Int(opts[:tau_p_nodes]),
        opts[:tau_angle_nodes] === nothing ? nothing : Int(opts[:tau_angle_nodes]),
        opts[:tau_phi_nodes] === nothing ? nothing : Int(opts[:tau_phi_nodes]),
        opts[:tau_n_sigma_points] === nothing ? nothing : Int(opts[:tau_n_sigma_points]),
        Bool(opts[:channel_diagnostics]),
        Bool(opts[:compute_bulk]),
        Bool(opts[:dry_run]),
        Bool(opts[:overwrite]),
        Bool(opts[:resume]),
        Int(opts[:p_num]),
        Int(opts[:t_num]),
        Symbol(opts[:phase_anchor_policy]),
        isnothing(opts[:phase_reference_root]) ? nothing : String(opts[:phase_reference_root]),
        Symbol(opts[:phase_reference_layer]),
        Symbol(opts[:phase_reference_mode]),
        opts[:sampling_profile],
        opts[:channel_workers],
    )
    return report_working ? (parsed, working) : parsed
end

export PhaseGuidedScanOptions
export parse_args
export print_usage

end # module PhaseGuidedTransportScanCLI
