using Test, ForwardDiff
if !isdefined(Main, :Models)
    include(joinpath(@__DIR__, "..", "..", "..", "src", "models", "Models.jl"))
end

@testset "scalar PNJL finite RS: eligibility and independent moments" begin
    I = Models.PNJLIntegrals
    c2 = :rs_finite_c2
    @test Models.create_model(:PNJL).finite_rs_rule === :tensor_gauss
    @test Models.create_model(:PNJL; finite_rs_rule=c2).finite_rs_rule === c2
    @test Models.get_cached_model(:PNJL).finite_rs_rule === :tensor_gauss
    @test Models.create_model(:RPNJL).base.finite_rs_rule === :tensor_gauss
    @test_throws ArgumentError Models.PNJLModel(; finite_rs_rule=:unknown)
    for xi in (0.0, -0.0, -1.0, -1.1, nextfloat(2.0), NaN, Inf, 0.25f0,
               ForwardDiff.Dual(0.,1.), ForwardDiff.Dual(.4,1.))
        @test !I.use_finite_rs(c2, 96, 24, xi)
    end
    @test !I.use_finite_rs(c2, 31, 24, .4)
    @test !I.use_finite_rs(c2, 96, 0, .4)
    @test !I.use_finite_rs(:tensor_gauss, 96, 24, .4)
    @test !I.use_finite_rs(:rs_reduced_adaptive, 96, 24, .4)
    for xi in (-.999,-.3,-1e-12,1e-12,.4,2.), P in (5.,25.)
        @test I.use_finite_rs(c2, 96, 24, xi)
        q, c, w = I.finite_thermal_nodes(c2, 96, 24, xi, P)
        @test all(iszero,c) && all(>(0), w)
        for l in 0:4
            analytic = P^(2l+3)/(2π^2*(2l+3)) * sum(binomial(l,k)*xi^k/(2k+1) for k in 0:l)
            @test sum(w .* q.^(2l)) ≈ analytic rtol=1e-11
        end
    end
end

@testset "zero/AD anisotropy, explicit old model and external nodes" begin
    m = Models.create_model(:PNJL; finite_rs_rule=:rs_finite_c2)
    old = Models.PNJLModel(m.params)
    x = [-1.,-1.,-1.7,.4,.32]
    mu = [.42,.55,.3]
    f(model,xi;kw...) = Models.omega(model,x,.82,mu;xi,p_num=96,t_num=24,kw...)
    n(model,xi;kw...) = Models.number_densities(model,x,.82,mu;xi,p_num=96,t_num=24,kw...)
    for xi in (0., -0., 0.25f0, 2.01)
        @test isequal(f(m,xi), f(old,xi))
        @test isequal(n(m,xi), n(old,xi))
    end
    for xi in (0., -.3, .4)
        @test isequal(f(m,xi;thermo_quadrature_policy=:tensor_gauss), f(old,xi))
        d = ForwardDiff.derivative(z -> f(m,z),xi)
        @test isfinite(d) && !iszero(d)
        @test isequal(d, ForwardDiff.derivative(z -> f(old,z),xi))
        @test isequal(ForwardDiff.hessian(z -> f(m,z[1]),[xi]),
                      ForwardDiff.hessian(z -> f(old,z[1]),[xi]))
    end
    @test isequal(f(m,.4), f(old,.4;thermo_quadrature_policy=:rs_finite_c2))
    @test isequal(n(m,.4), n(old,.4;thermo_quadrature_policy=:rs_finite_c2))
    external = Models.PNJLIntegrals.cached_nodes(12, 6; p_max_inv_fm=3.)
    @test isequal(n(m,.4;thermal_nodes=external), n(old,.4;thermal_nodes=external))
    @test n(m,.4;thermal_nodes=external) != n(m,.4)
    @test isequal(f(m,.4;thermo_quadrature_policy=:rs_reduced_adaptive),
                  f(old,.4;thermo_quadrature_policy=:rs_reduced_adaptive))
    @test isequal(Models.number_densities(m,x,0.,mu;xi=.4),
                  Models.number_densities(old,x,0.,mu;xi=.4))
end

@testset "finite-grid scan checkpoint never silently changes rule" begin
    mktempdir() do dir
        path = joinpath(dir,"scan.csv")
        run(rule; overwrite=false) = Models.run_tmu_scan(T_values=[160.], mu_values=[90.],
            xi_values=[.4], p_num=96, t_num=24, output_path=path, resume=true,
            overwrite=overwrite, thermo_quadrature_policy=rule)
        @test run(:tensor_gauss).success == 1
        saved = read(path)
        @test_throws ArgumentError run(:rs_finite_c2)
        @test read(path) == saved
        @test run(:rs_finite_c2; overwrite=true).success == 1
        @test run(:rs_finite_c2).skipped == 1
        @test_throws ArgumentError run(:tensor_gauss)
        # Keep adjacent nonzero and zero xi distinct even below the legacy CSV resolution.
        for axis in (:Tmu,:Trho)
            target = joinpath(dir, string(axis)*".csv")
            function point(xi)
                kw = (; T_values=[160.], xi_values=[xi], p_num=64, t_num=16,
                      output_path=target, resume=true, thermo_quadrature_policy=:rs_finite_c2)
                return axis === :Tmu ? Models.run_tmu_scan(;mu_values=[90.],kw...) :
                    Models.run_trho_scan(;rho_values=[.5],kw...)
            end
            @test point(1e-12).success == 1
            @test point(0.).success == 1
            @test point(1e-12).skipped == 1
            @test parse.(Float64, [split(row,',')[3] for row in readlines(target)[2:end]]) == [1e-12,0.]
            target = joinpath(dir, string(axis)*"_reverse.csv")
            @test point(0.).success == 1
            @test point(-1e-12).success == 1
            @test point(0.).skipped == 1
        end
    end
end

@testset "rho session preserves the requested finite rule through path selection" begin
    M = Models
    scan = M.TrhoScan
    T, xi, values = 160., .4, [.55,.5,.45]
    setup = (; p_num=64, t_num=16, iterations=80, thermo_quadrature_policy=:rs_finite_c2)
    session = scan.new_rho_point_session(;setup...,continuation=:palc,reuse_temperature_anchor=false)
    scan.prepare_rho_path!(session,T,xi,values)
    model = M.create_model(:PNJL; finite_rs_rule=:rs_finite_c2)
    path = M.FixedRhoPath(T / Main.Constants_PNJL.ħc_MeV_fm, values;xi,p_num=64,t_num=16)
    solved = M.solve_path(model,path;iterations=80,anchor_strategy=nothing,
        continuation_strategy=M.PALCContinuation(),thermo_quadrature_policy=:rs_finite_c2)
    reference = M.selected_path_results(model,solved;iterations=80,thermo_quadrature_policy=:rs_finite_c2)
    for (rho,r) in zip(values,reference)
        got = session.prepared[(T,xi,rho)]
        @test got !== nothing && r !== nothing
        @test isequal(got.x_state,r.x_state)
        @test isequal(got.omega,r.omega)
    end
end
