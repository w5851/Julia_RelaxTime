using JSON3

# Audits include these helpers after binding R to their charged GBU kernel.
function start_diagnostic_output(output)
    ispath(output) && error("refusing to overwrite $(output)")
    mkpath(output)
    paths = String[]
    for dir in (joinpath(R.ROOT, "src"), joinpath(R.ROOT, "config"))
        for (root, _, files) in walkdir(dir), file in files
            endswith(file, ".jl") || endswith(file, ".toml") || continue
            push!(paths, joinpath(root, file))
        end
    end
    for file in readdir(@__DIR__)
        startswith(file, "causal_gbu_") || startswith(file, "audit_causal_gbu_") || continue
        push!(paths, joinpath(@__DIR__, file))
    end
    hashes = Dict(relpath(path, R.ROOT) => R.hashfile(path) for path in paths)
    for path in paths
        target = joinpath(output, "source_snapshot", relpath(path, R.ROOT))
        mkpath(dirname(target))
        cp(path, target)
    end
    return hashes
end

function finish_diagnostic_output(output, hashes, record)
    all(R.hashfile(joinpath(R.ROOT, path)) == hash for (path, hash) in hashes) ||
        error("source changed during run")
    record["source_hashes"] = hashes
    record["method_sha256"] = R.hashfile(R.METHOD)
    record["git_head"] = readchomp(`git -C $(R.ROOT) rev-parse HEAD`)
    record["production_authorized"] = false
    record["output_hashes"] = Dict(file => R.hashfile(joinpath(output, file))
                                   for file in readdir(output) if isfile(joinpath(output, file)))
    open(joinpath(output, "manifest.json"), "w") do io
        JSON3.write(io, record)
    end
end
