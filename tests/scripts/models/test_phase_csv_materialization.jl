using Test

@testset "Phase scan appends CSV only after the evaluation closes" begin
    source = read(joinpath(@__DIR__, "..", "..", "..", "src", "models", "phase",
                           "production_phase", "TemperatureScans.jl"), String)
    cascade = findfirst("function _production_classify_temperature_cascade", source)
    memoized = findfirst("function _production_classify_temperature_memoized_uniform", source)
    session = findfirst("function _production_session_curve_for_grid", source)
    @test cascade !== nothing
    @test memoized !== nothing
    @test session !== nothing
    if cascade !== nothing && memoized !== nothing && session !== nothing
        for body in (source[first(cascade):prevind(source, first(memoized))],
                     source[first(memoized):prevind(source, first(session))])
            @test occursin("result = open(out_csv, io_mode) do io", body)
            @test occursin("_append_scan_csv!(aggregate_csv, out_csv)\n    return result", body)
        end
    end
end
