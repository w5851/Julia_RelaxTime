const _MODEL_CACHE = Dict{Symbol, AbstractQCDModel}()
const _MODEL_CACHE_LOCK = ReentrantLock()
# Constructors are fixed by the built-in model families. The lock below only
# protects the mutable cache used by scans.
const _BUILTIN_MODEL_TYPES = (
    NJL=NJLModel, NJL2=NJL2Model, PNJL=PNJLModel, PNJLMagnetic=PNJLMagneticModel,
    RPNJL=RPNJLModel, Rotation=RotationModel, GasLiquid=GasLiquidModel,
)
"""create_model(kind; kwargs...) -> model

示例：
- `create_model(:NJL; profile="default")`
"""
function create_model(kind::Symbol; kwargs...)
    haskey(_BUILTIN_MODEL_TYPES, kind) || throw(ArgumentError("unknown model kind: $kind"))
    return create_model(getproperty(_BUILTIN_MODEL_TYPES, kind); kwargs...)
end
"""create_model(::Type{T}; kwargs...) -> T

允许 `create_model(NJLModel; profile=...)` 这类调用。
"""
function create_model(::Type{T}; kwargs...) where {T<:AbstractQCDModel}
    return T(; kwargs...)
end

@inline function get_cached_model(kind::Symbol)
    lock(_MODEL_CACHE_LOCK)
    try
        return get!(_MODEL_CACHE, kind) do
            create_model(kind)
        end
    finally
        unlock(_MODEL_CACHE_LOCK)
    end
end

function clear_model_cache!(; kinds=nothing)
    lock(_MODEL_CACHE_LOCK)
    try
        if isnothing(kinds)
            empty!(_MODEL_CACHE)
            return nothing
        end
        for kind in kinds
            delete!(_MODEL_CACHE, kind)
        end
    finally
        unlock(_MODEL_CACHE_LOCK)
    end
    return nothing
end

registered_model_kinds() = sort!(collect(keys(_BUILTIN_MODEL_TYPES)))
