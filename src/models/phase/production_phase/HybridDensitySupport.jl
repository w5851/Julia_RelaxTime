function _hybrid_curve_points(curve)
    curve === nothing && return NamedTuple[]
    length(curve) == 2 || return NamedTuple[]
    mu_values, rho_values = curve
    n = min(length(mu_values), length(rho_values))
    points = NamedTuple[]
    for index in 1:n
        mu = Float64(mu_values[index])
        rho = Float64(rho_values[index])
        isfinite(mu) && isfinite(rho) && push!(points, (rho=rho, mu=mu))
    end
    sort!(points; by=point -> point.rho)
    points
end

function _hybrid_segments(points)
    signs = Int[]
    indices = Int[]
    for index in 1:(length(points) - 1)
        drho = points[index + 1].rho - points[index].rho
        abs(drho) <= eps(Float64) && continue
        slope = (points[index + 1].mu - points[index].mu) / drho
        sign = slope > 0 ? 1 : slope < 0 ? -1 : 0
        sign == 0 && continue
        if isempty(signs) || sign != last(signs)
            push!(signs, sign)
            push!(indices, index)
        end
    end
    return signs, indices
end

function _hybrid_candidates(points; level::Symbol=:stage_b)
    signs, indices = _hybrid_segments(points)
    candidates = NamedTuple[]
    length(signs) < 3 && return signs, candidates
    for run in 2:(length(signs) - 1)
        signs[run] == -1 && signs[run - 1] == 1 && signs[run + 1] == 1 || continue
        first_index = indices[run]
        last_index = indices[run + 1] - 1
        last_index + 1 <= length(points) || continue
        low = points[first_index].rho
        high = points[last_index + 1].rho
        drop = points[first_index].mu - points[last_index + 1].mu
        drop > 0.0 && high > low && push!(candidates, (
            rho_low=low, rho_high=high, drop_mu=drop,
            width=high - low, level=level,
        ))
    end
    return signs, candidates
end

function _hybrid_extrema_guard(stage_b, comparison_epsilon::Float64)
    points = _hybrid_curve_points(get(stage_b, :curve, nothing))
    length(points) >= 6 || return (status=:ambiguous_near_critical, reason="missing_stage_b_curve")
    sres = get(stage_b, :sres, SShapeResult())
    sres.has_s_shape || return (status=:ambiguous_near_critical, reason="no_unique_s_shape")
    signs, candidates = _hybrid_candidates(points)
    signs == [1, -1, 1] && length(candidates) == 1 ||
        return (status=:ambiguous_near_critical, reason="unstable_or_multiple_s_topology")
    rho_spinodal = sort(Float64[
        something(sres.rho_spinodal_hadron, NaN),
        something(sres.rho_spinodal_quark, NaN),
    ])
    mu_spinodal = Float64[
        something(sres.mu_spinodal_hadron, NaN),
        something(sres.mu_spinodal_quark, NaN),
    ]
    all(isfinite, rho_spinodal) && all(isfinite, mu_spinodal) ||
        return (status=:ambiguous_near_critical, reason="missing_spinodal_extrema")
    mu_low, mu_high = extrema(mu_spinodal)
    left = sort([point for point in points if point.rho < rho_spinodal[1] &&
        point.mu < mu_low - comparison_epsilon]; by=point -> point.rho)
    right = sort([point for point in points if point.rho > rho_spinodal[2] &&
        point.mu > mu_high + comparison_epsilon]; by=point -> point.rho)
    isempty(left) && return (status=:ambiguous_near_critical, reason="missing_left_strict_outer_sample",
        mu_low=mu_low, mu_high=mu_high, rho_spinodal_low=rho_spinodal[1],
        rho_spinodal_high=rho_spinodal[2])
    isempty(right) && return (status=:ambiguous_near_critical, reason="missing_right_strict_outer_sample",
        mu_low=mu_low, mu_high=mu_high, rho_spinodal_low=rho_spinodal[1],
        rho_spinodal_high=rho_spinodal[2])
    low_point, high_point = last(left), first(right)
    low_point.rho < high_point.rho ||
        return (status=:ambiguous_near_critical, reason="invalid_guard_order")
    (
        status=:ok, reason="first_strict_outer_samples",
        guard_low=low_point.rho, guard_high=high_point.rho,
        guard_low_mu=low_point.mu, guard_high_mu=high_point.mu,
        mu_low=mu_low, mu_high=mu_high,
        rho_spinodal_low=rho_spinodal[1], rho_spinodal_high=rho_spinodal[2],
        low_strict_margin=mu_low - low_point.mu,
        high_strict_margin=high_point.mu - mu_high,
    )
end

function _hybrid_feature_targets(points, stage_b, guard)
    targets = Float64[]
    guard.status == :ok || return targets
    push!(targets, guard.rho_spinodal_low, guard.rho_spinodal_high)
    for value in (get(stage_b, :rho_hadron, nothing), get(stage_b, :rho_quark, nothing))
        value === nothing || push!(targets, Float64(value))
    end
    mu_transition = get(stage_b, :mu_transition, nothing)
    if mu_transition !== nothing
        for index in 1:(length(points) - 1)
            left, right = points[index], points[index + 1]
            (left.mu - mu_transition) * (right.mu - mu_transition) <= 0 &&
                push!(targets, 0.5 * (left.rho + right.rho))
        end
    end
    curvature = NamedTuple[]
    for index in 2:(length(points) - 1)
        left, middle, right = points[index - 1], points[index], points[index + 1]
        hleft, hright = middle.rho - left.rho, right.rho - middle.rho
        hleft > 0 && hright > 0 || continue
        slope_left = (middle.mu - left.mu) / hleft
        slope_right = (right.mu - middle.mu) / hright
        value = abs(slope_right - slope_left) / max(0.5 * (hleft + hright), eps(Float64))
        area = mu_transition === nothing ? 0.0 :
            abs((middle.mu - Float64(mu_transition)) * 0.5 * (hleft + hright))
        push!(curvature, (rho=middle.rho, curvature=value, area=area))
    end
    sort!(curvature; by=item -> (-item.curvature, -item.area, item.rho))
    append!(targets, item.rho for item in Iterators.take(curvature, min(12, length(curvature))))
    sort!(unique(filter(value -> guard.guard_low <= value <= guard.guard_high, targets)))
end

function _hybrid_select_points(base_rho_grid, stage_b, guard, verification)
    guard.status == :ok || return Float64[]
    local_step = verification.local_step
    ratio = first(diff(base_rho_grid)) / local_step
    isapprox(ratio, round(ratio); atol=1e-9, rtol=0.0) && ratio >= 2 ||
        throw(ArgumentError("rho_hybrid local step must divide the coarse rho interval"))
    local_level = round(Int, log2(ratio))
    isapprox(2.0^local_level, ratio; atol=1e-9, rtol=0.0) ||
        throw(ArgumentError("rho_hybrid local step must be a nested binary refinement"))
    local_grid = _refine_rho_grid(base_rho_grid, local_level)
    stage_b_grid = Set(_refine_rho_grid(base_rho_grid, local_level - 1))
    candidates = [value for value in local_grid if
        guard.guard_low <= value <= guard.guard_high && !(value in stage_b_grid)]
    isempty(candidates) && return Float64[]
    points = _hybrid_curve_points(get(stage_b, :curve, nothing))
    targets = _hybrid_feature_targets(points, stage_b, guard)
    isempty(targets) && return Float64[]
    sort!(candidates; by=value -> (minimum(abs(value - target) for target in targets), value))
    candidates[1:min(verification.targeted_cap, length(candidates))]
end

"""Attach deterministic provenance to the selected Stage-C density points.

The selected policy is intentionally still the existing
``stage_b_features_v1`` ordering.  This wrapper only makes the ordering
observable in production diagnostics; it must not choose a different point
set or consume oracle labels.
"""
function _hybrid_selected_points(base_rho_grid, stage_b, guard, verification)
    values = _hybrid_select_points(base_rho_grid, stage_b, guard, verification)
    feature = String(verification.point_ranking_version)
    [(
        rho=Float64(rho),
        feature=feature,
        rank=index,
        batch=1,
    ) for (index, rho) in enumerate(values)]
end

function _hybrid_support_grid(
        base_rho_grid::Vector{Float64},
        _stage_a,
        stage_b;
        verification::RhoHybridVerificationConfig=RhoHybridVerificationConfig())
    verification.local_step > 0 || throw(ArgumentError("hybrid local rho step must be positive"))
    verification.targeted_cap > 0 || throw(ArgumentError("hybrid targeted cap must be positive"))
    verification.guard_rule === :extrema_outer_samples_v1 || throw(ArgumentError(
        "unsupported hybrid guard rule: $(verification.guard_rule)",
    ))
    guard = _hybrid_extrema_guard(stage_b, verification.comparison_epsilon)
    guard.status == :ok || return merge(guard, (
        low=nothing, high=nothing,
        grid=Float64[], local_step=verification.local_step,
        targeted_cap=verification.targeted_cap, guard_rule=verification.guard_rule,
        source=Symbol[], selected_points=NamedTuple[], actual_cap=0,
        stop_reason=guard.reason,
    ))
    selected_points = _hybrid_selected_points(base_rho_grid, stage_b, guard, verification)
    grid = Float64[item.rho for item in selected_points]
    isempty(grid) && return merge(guard, (
        status=:ambiguous_near_critical, reason="no_stage_c_points_in_guard",
        low=nothing, high=nothing,
        grid=Float64[], local_step=verification.local_step,
        targeted_cap=verification.targeted_cap, guard_rule=verification.guard_rule,
        source=Symbol[], selected_points=NamedTuple[], actual_cap=0,
        stop_reason="no_stage_c_points_in_guard",
    ))
    merge(guard, (
        low=guard.guard_low, high=guard.guard_high,
        grid=grid, local_step=verification.local_step,
        targeted_cap=verification.targeted_cap, guard_rule=verification.guard_rule,
        source=[:extrema_outer_samples_v1], selected_points=selected_points,
        actual_cap=length(selected_points),
        stop_reason=length(selected_points) >= verification.targeted_cap ?
            "selected_cap_reached" : "feature_pool_exhausted",
    ))
end

const _HYBRID_ENDPOINT_ANCHOR_RHO = 0.003125
