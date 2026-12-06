module RunManifest

using Dates: UTC, now, format
using JSON3
using SHA: sha256

function config_hash(kind::Symbol, options)
    entries = [String(key) * "=" * sprint(show, options[key]) for key in sort!(collect(keys(options)); by=String)]
    return bytes2hex(sha256(join((String(kind), entries...), "|")))
end

function _git_commit()
    root = normpath(joinpath(@__DIR__, "..", ".."))
    try
        return readchomp(pipeline(Cmd(["git", "-C", root, "rev-parse", "HEAD"]); stderr=devnull))
    catch err
        err isa Union{Base.IOError, ProcessFailedException} || rethrow()
        return "unknown"
    end
end

function write_run_manifest(path; family, name, schema, model_kind, run_id, config_hash, artifacts, metadata=(;))
    files = Dict(String(key) => replace(String(value), '\\' => '/') for (key, value) in pairs(artifacts) if isfile(value))
    checksums = [key * "=" * open(io -> bytes2hex(sha256(io)), files[key]) for key in sort!(collect(keys(files)))]
    pipeline_meta = (;
        name, version="v1", pipeline_family=family, model_kind=String(model_kind), run_id,
        git_commit=_git_commit(), manifest_schema_version=schema,
        timestamp=format(now(UTC), "yyyy-mm-ddTHH:MM:SS.sss") * "Z",
        success=true, failed_stage=nothing, error_kind=nothing, error_msg="",
        config_hash, artifact_hash=bytes2hex(sha256(join(checksums, "|"))), metadata...,
    )
    mkpath(dirname(path))
    open(path, "w") do io
        JSON3.write(io, (; pipeline=pipeline_meta, artifact_paths=files))
    end
    return path
end

end # module