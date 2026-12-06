if !isdefined(@__MODULE__, :stack_tool_environment!)
    function stack_tool_environment!(parts...)
        environment = normpath(joinpath(@__DIR__, "..", "..", parts...))
        project = joinpath(environment, "Project.toml")
        Base.active_project() == project && return nothing
        environment in LOAD_PATH && return nothing
        # Keep the active project first and prefer repo tools over the user environment.
        insert!(LOAD_PATH, min(2, length(LOAD_PATH) + 1), environment)
        return nothing
    end
end
