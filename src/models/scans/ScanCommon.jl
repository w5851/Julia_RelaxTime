module ScanCommon

using Printf

using ..Models: ConstraintMode, SolverResult
using ..Models: classify_attempt_error, normalize_error_message
using ..Models: execute_attempt_pool, normalize_governance_candidate
using ..Models: evaluate_candidate_success, select_pressure_max_candidate
using ..SeedStrategies: SeedStrategy
import ..SeedStrategies: get_seed

# Avoid mixing finite-sphere C2 rows and legacy tensor rows on resume.
# Unmarked files predate C2. Read those only through the original path;
# never infer the policy from rounded xi values in the result CSV.
function finite_rule_record(path, model_kind, policy, p_num, t_num; overwrite)
    tag = path * ".finite_rule"
    # Record the request even if the first batch contains zero xi only.
    guard = model_kind === :PNJL && policy === :rs_finite_c2
    guard || isfile(tag) || return nothing
    key = join(("pnjl-grid-v1", model_kind, policy, p_num, t_num), ":")
    occupied = isfile(path) && filesize(path) > 0
    if occupied && !overwrite
        isfile(tag) && strip(read(tag, String)) == key || throw(ArgumentError(
            "finite thermal grid identity missing or changed; use a fresh output or the original :tensor_gauss policy"))
        return nothing
    end
    # Publish only after opening/truncating the matching output, before its first row.
    return (; tag, key)
end

export fmt
export clean_message
export quote_csv
export join_messages
export format_candidate_failure
export attempt_with_candidates
export FixedSeedStrategy
export key3
export key2
export load_completed_keys3
export SUPPORTED_SCAN_MODEL_KINDS
export PARAMETERIZED_MODEL_KIND_ALIASES

const SUPPORTED_SCAN_MODEL_KINDS = (:PNJL, :NJL, :RPNJL, :PNJLMagnetic, :Rotation, :GasLiquid)
const PARAMETERIZED_MODEL_KIND_ALIASES = (:pnjl_aniso, :PNJL_ANISO)

const CONVERGENCE_COLUMNS = ("solver_converged", "solver_residual_ok", "physical_valid",
    "solver_residual_norm_max", "convergence_source", "scan_accepted", "acceptance_reason")
const UNKNOWN_CONVERGENCE_COLUMNS = ("unknown", "unknown", "unknown", "unknown",
    "not_recorded", "unknown", "not_recorded")

"""Append diagnostic columns to a legacy scan before resuming it.

Existing rows are copied verbatim; unavailable evidence stays unknown. The
temporary file is replaced only after a complete write in the same directory.
"""
function ensure_convergence_header!(path::AbstractString, legacy_header::AbstractString,
    current_header::AbstractString)
    isfile(path) || return nothing
    old_header = open(readline, path)
    old_header == current_header && return nothing
    old_header == legacy_header || throw(ArgumentError("incompatible scan CSV header: $path"))
    temporary, output = mktemp(dirname(abspath(path)))
    try
        println(output, current_header)
        open(path) do input
            readline(input)
            for line in eachline(input)
                isempty(strip(line)) && (println(output, line); continue)
                println(output, line, ',', join(UNKNOWN_CONVERGENCE_COLUMNS, ','))
            end
        end
        close(output)
        # Same-directory rename replaces the file without a delete/copy fallback.
        Base.Filesystem.rename(temporary, path)
    finally
        isopen(output) && close(output)
        isfile(temporary) && rm(temporary)
    end
    return nothing
end

function convergence_csv_values(diagnostics)
    return map(CONVERGENCE_COLUMNS) do column
        value = getproperty(diagnostics, Symbol(column))
        value === nothing ? "unknown" : string(value)
    end
end

fmt(x::Float64) = @sprintf("%.6f", x)
fmt(x::Real) = fmt(Float64(x))
fmt(x) = string(x)
# A rounded nonzero xi must never masquerade as the tensor-only zero row.
fmt_xi(x, exact) = exact && Float64(x) != round(Float64(x); digits=6) ? repr(Float64(x)) : fmt(x)

function clean_message(msg::AbstractString)
    stripped = replace(strip(msg), '\n' => ' ')
    return replace(stripped, '"' => '\'')
end

quote_csv(msg::AbstractString) = isempty(msg) ? "" : string('"', msg, '"')
quote_csv(::Nothing) = ""

@inline function _normalized_fallback_reason(msg::AbstractString)
    if occursin("weighted-block fallback rescued", msg)
        return "weighted_block_rescued"
    elseif occursin("seed[", msg) && occursin(" failed", msg)
        return "seed_failed"
    end
    return ""
end

@inline function _message_rank(msg::AbstractString)
    if startswith(msg, "governance.selection=")
        return 1
    elseif startswith(msg, "fallback.reason=")
        return 2
    end
    return 3
end

function join_messages(messages)
    filtered = filter(!isempty, String.(messages))
    isempty(filtered) && return ""

    normalized = String[]
    for msg in filtered
        if startswith(msg, "governance.selection=")
            push!(normalized, msg)
            continue
        end
        fallback_reason = _normalized_fallback_reason(msg)
        if !isempty(fallback_reason)
            push!(normalized, "fallback.reason=$(fallback_reason)")
            continue
        end
        push!(normalized, msg)
    end

    sort!(normalized; by=m -> (_message_rank(m), m))
    unique_msgs = unique(normalized)
    return join(unique_msgs, " | ")
end

function format_candidate_failure(label, message, result)
    base = "seed[$label] failed"
    if result !== nothing
        base = string(
            base,
            " (iterations=",
            result.iterations,
            ", residual=",
            fmt(result.residual_norm),
            ", converged=",
            string(result.converged),
            ")",
        )
    end
    if isempty(message)
        return base
    end
    return string(base, ": ", message)
end

"""key3(a, b, c; digits=6) -> NTuple{3,Float64}

Scan 用的三元 key（用于 completed set）。
"""
function key3(a, b, c; digits::Integer=6, exact_xi::Bool=false)
    return (
        round(Float64(a); digits=digits),
        round(Float64(b); digits=digits),
        exact_xi ? Float64(c) : round(Float64(c); digits=digits),
    )
end

"""key2(a, b; digits=6) -> Tuple{Float64,Float64}

Scan 用的二元 key（例如连续性 seed cache）。
"""
function key2(a, b; digits::Integer=6)
    return (
        round(Float64(a); digits=digits),
        round(Float64(b); digits=digits),
    )
end

"""load_completed_keys3(path; digits=6) -> Set{NTuple{3,Float64}}

从 scan CSV（默认 header + 前三列为 key）加载已完成点，供 resume 使用。
约定：前三列为 (T, x, xi)，其中 x 可为 mu 或 rho。
"""
function load_completed_keys3(path::AbstractString; digits::Integer=6, exact_xi::Bool=false)
    completed = Set{NTuple{3, Float64}}()
    open(path, "r") do io
        first_line = true
        for line in eachline(io)
            if first_line
                first_line = false
                continue
            end
            isempty(strip(line)) && continue
            cols = split(line, ',')
            length(cols) < 3 && continue
            a, b, c = (tryparse(Float64, strip(cols[i])) for i in 1:3)
            any(isnothing, (a, b, c)) && continue
            push!(completed, key3(a, b, c; digits=digits, exact_xi=exact_xi))
        end
    end
    return completed
end

"""attempt_with_candidates(candidates; solve_point, refine, promote, is_success) -> (result, message)

通用 scan glue：依次尝试候选 seed。
- `solve_point(seed_state)` -> `(result, msg)`
- `refine(result)` -> `(result, msg)`
- `promote(result)` -> `(result, msg)`
- `is_success(result)` -> `Bool`

要求 candidates 元素包含字段 `label` 与 `state`（如 NamedTuple）。
"""
function attempt_with_candidates(candidates;
    solve_point::Function,
    refine::Function,
    promote::Function,
    is_success::Function,
    stop_on_first_success::Bool=true,
    evaluate_all_attempts::Bool=false,
)
    messages = String[]
    governance_candidates = NamedTuple{(:pressure, :residual_norm, :hard_constraint_ok, :failed_constraints, :converged), Tuple{Float64, Float64, Bool, Vector{Symbol}, Bool}}[]
    point_results = Union{Nothing, SolverResult}[]
    candidate_labels = String[]
    governance_residual_norm_max = 1e-6

    scanned = execute_attempt_pool(candidates;
        stop_on_first_success=stop_on_first_success,
        evaluate_all_attempts=evaluate_all_attempts,
        evaluate_attempt=(candidate, _) -> begin
            result, msg = solve_point(candidate.state)
            refine_msg = ""
            promote_msg = ""

            if is_success(result)
                result, refine_msg = refine(result)
                result, promote_msg = promote(result)
            end

            success = is_success(result)
            if success
                !isempty(msg) && push!(messages, msg)
                !isempty(refine_msg) && push!(messages, refine_msg)
                !isempty(promote_msg) && push!(messages, promote_msg)
            else
                push!(messages, format_candidate_failure(candidate.label, msg, result))
            end

            scanned_candidate = (
                label=String(candidate.label),
                result=result,
                governance=(
                    pressure=(result === nothing ? -Inf : result.pressure),
                    residual_norm=(result === nothing ? Inf : result.residual_norm),
                    hard_constraint_ok=success,
                    failed_constraints=(success ? Symbol[] : Symbol[:scan_candidate_failed]),
                    converged=success,
                ),
            )
            normalized = normalize_governance_candidate(scanned_candidate.governance;
                seed_index=1,
            )
            governance = (
                pressure=normalized.pressure,
                residual_norm=normalized.residual_norm,
                hard_constraint_ok=normalized.hard_constraint_ok,
                failed_constraints=normalized.failed_constraints,
                converged=normalized.converged,
            )
            merged = (; scanned_candidate..., governance=governance)
            return merged, evaluate_candidate_success(governance; residual_norm_max=governance_residual_norm_max)
        end,
        on_error=(candidate, _, err) -> begin
            err_kind = classify_attempt_error(err)
            err_msg = clean_message(normalize_error_message(err))
            push!(messages, format_candidate_failure(candidate.label, "", nothing))
            push!(messages, "error.kind=$(err_kind);error.msg=$(err_msg)")
            scanned_candidate = (
                label=String(candidate.label),
                result=nothing,
                governance=(
                    pressure=-Inf,
                    residual_norm=Inf,
                    hard_constraint_ok=false,
                    failed_constraints=Symbol[:scan_candidate_failed],
                    converged=false,
                ),
            )
            normalized = normalize_governance_candidate(scanned_candidate.governance;
                seed_index=1,
            )
            governance = (
                pressure=normalized.pressure,
                residual_norm=normalized.residual_norm,
                hard_constraint_ok=normalized.hard_constraint_ok,
                failed_constraints=normalized.failed_constraints,
                converged=normalized.converged,
            )
            merged = (; scanned_candidate..., governance=governance)
            return merged, evaluate_candidate_success(governance; residual_norm_max=governance_residual_norm_max)
        end,
    )

    for scanned_candidate in scanned
        push!(candidate_labels, scanned_candidate.label)
        push!(point_results, scanned_candidate.result)
        push!(governance_candidates, scanned_candidate.governance)
    end

    isempty(governance_candidates) && return nothing, join_messages(messages)

    has_success = any(c -> evaluate_candidate_success(c; residual_norm_max=governance_residual_norm_max), governance_candidates)
    selected = select_pressure_max_candidate(governance_candidates, nothing, nothing)
    selected_idx = Int(selected.selected_index)
    selection_note = "governance.selection=$(selected.selection_reason);seed=$(candidate_labels[selected_idx])"
    push!(messages, selection_note)

    selected_result = has_success ? point_results[selected_idx] : nothing
    return selected_result, join_messages(messages)
end

"""FixedSeedStrategy(seed)

Scan 内部 glue：固定返回指定 seed（复制），用于把某个向量当作一次求解的初值。
"""
struct FixedSeedStrategy <: SeedStrategy
    seed::Vector{Float64}
end

FixedSeedStrategy(seed::AbstractVector) = FixedSeedStrategy(Float64.(seed))

function get_seed(s::FixedSeedStrategy, θ::AbstractVector, mode::ConstraintMode)
    return copy(s.seed)
end

end # module ScanCommon
