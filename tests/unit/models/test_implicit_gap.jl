# implicit_gap.jl 单元测试
#
# 测试内容：
# 1. legacy create_*_implicit* factories and implicit builder are removed
# 2. residual problem builder forward solve
# 3. solve_pnjl_with_derivatives (PNJL wrapper)

using Test
using StaticArrays

const PROJECT_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))

if !isdefined(Main, :Models)
    include(joinpath(PROJECT_ROOT, "src", "models", "Models.jl"))
end

# ============================================================================

@testset "implicit_gap" begin
    @testset "legacy implicit factories and builder are removed" begin
        exported = names(Models)
        @test !(:create_implicit_gap_solver in exported)
        @test !(:create_pnjl_implicit_solver in exported)
        @test !isdefined(Models, :create_implicit_gap_solver)
        @test !isdefined(Models, :create_pnjl_implicit_solver)
        @test !isdefined(Models, :ImplicitSolverConfig)
        @test !isdefined(Models, :build_implicit_solver)
    end

    @testset "residual problem forward solve NJL2" begin
        m = Models.create_model(:NJL2)
        problem = Models.build_njl_problem(m; p_num=24, t_num=6)
        θ = [0.5, 0.0]  # [T, μ]
        x, meta = problem.forward_solve(θ)
        @test length(x) >= 2
        @test all(isfinite.(x))
        @test length(problem.conditions(θ, x, meta)) == 2
    end

    @testset "residual problem forward solve NJL" begin
        m = Models.create_model(:NJL)
        problem = Models.build_njl_problem(m; p_num=24, t_num=6)
        θ = [0.5, 0.0]  # [T, μ]
        x, meta = problem.forward_solve(θ)
        @test length(x) >= 3
        @test all(isfinite.(x))
        @test length(problem.conditions(θ, x, meta)) == 3
    end

    @testset "residual problem forward solve PNJL" begin
        m = Models.create_model(:PNJL)
        problem = Models.build_pnjl_fixedmu_problem(m; p_num=24, t_num=6)
        θ = [0.5, 0.0]  # [T, μ]
        x, meta = problem.forward_solve(θ)
        @test length(x) == 5
        @test all(isfinite.(x))
        @test length(problem.conditions(θ, x, meta)) == 5
    end

    # --- solve_pnjl_with_derivatives ---
    @testset "solve_pnjl_with_derivatives" begin
        @test isdefined(Models, :solve_pnjl_with_derivatives)
    end

end
