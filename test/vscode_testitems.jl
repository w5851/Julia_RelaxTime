using TestItems

@testmodule LayerSmokeRunner begin
    function run_layer(script; profile=nothing)
        root = normpath(joinpath(@__DIR__, ".."))
        entry = joinpath(root, "test", script)
        command = Cmd(`$(Base.julia_cmd()) --startup-file=no --project=$root $entry`; dir=root)
        profile === nothing || (command = addenv(command, profile))
        # These include-driven tests expect Main and use the project directory for child commands.
        return run(ignorestatus(command)).exitcode == 0
    end
end

@testitem "Unit Smoke" tags=[:unit, :smoke] default_imports=false setup=[LayerSmokeRunner] begin
    using Test
    @test LayerSmokeRunner.run_layer("unit.jl"; profile="UNIT_PROFILE" => "smoke")
end

@testitem "Integration Smoke" tags=[:integration, :smoke] default_imports=false setup=[LayerSmokeRunner] begin
    using Test
    @test LayerSmokeRunner.run_layer("integration.jl"; profile="INTEGRATION_PROFILE" => "smoke")
end

@testitem "Regression Smoke" tags=[:regression, :smoke] default_imports=false setup=[LayerSmokeRunner] begin
    using Test
    @test LayerSmokeRunner.run_layer("regression.jl"; profile="REGRESSION_PROFILE" => "smoke")
end

@testitem "Validation" tags=[:validation] default_imports=false setup=[LayerSmokeRunner] begin
    using Test
    @test LayerSmokeRunner.run_layer("validation.jl")
end
