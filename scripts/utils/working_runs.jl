module WorkingRuns

using Dates
using JSON3

export new_working_dir, git_identity, model_profiles, write_run_meta

function new_working_dir(project_root::AbstractString, parts::AbstractString...)
    configured = strip(get(ENV, "JRT_WORKING_ROOT", ""))
    root = isempty(configured) ? joinpath(project_root, "data", "outputs", "working") : abspath(configured)
    parent = mkpath(joinpath(root, parts...))
    prefix = Dates.format(now(UTC), "yyyymmddTHHMMSS") * "-"
    return mktempdir(parent; prefix, cleanup=false)
end

function git_identity(project_root::AbstractString)
    function read_git(cmd)
        try
            return readchomp(pipeline(cmd; stderr=devnull))
        catch err
            err isa InterruptException && rethrow()
            return nothing
        end
    end
    git_commit = read_git(`git -C $(project_root) rev-parse HEAD`)
    status = read_git(`git -C $(project_root) status --porcelain -- scripts src config Project.toml Manifest.toml`)
    return (; git_commit, git_dirty=isnothing(status) ? nothing : !isempty(status))
end

function model_profiles()
    return Dict(name => get(ENV, name, nothing) for name in
        ("PNJL_PARAM_PROFILE", "RPNJL_PARAM_PROFILE", "NJL_PARAM_PROFILE",
         "PNJL_MAGNETIC_PROFILE", "PHYSICS_PARAM_PROFILE"))
end

"""Record the resolved configuration and this invocation's failures, not prior resumed rows."""
function write_run_meta(path::AbstractString; identity, argv, prescription_id, effective_config,
                        failed_points_count, failed_points_source, failure_scope)
    payload = (; schema_version="working_run_v1", identity..., argv, prescription_id,
        effective_config, profile_environment=model_profiles(), failed_points_count,
        failed_points_source, failure_scope)
    open(path, "w") do io
        println(io, "{")
        for (i, (key, value)) in enumerate(pairs(payload))
            print(io, "  ", JSON3.write(key), ": ", JSON3.write(value))
            println(io, i < length(payload) ? "," : "")
        end
        println(io, "}")
    end
    return path
end

end
