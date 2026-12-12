using Test, ForwardDiff, StaticArrays
isdefined(Main, :Models) || Base.include(Main, joinpath(@__DIR__, "../../../src/models/Models.jl"))

@testset "PNJL thermal moments against independent differentiation of Omega" begin
    M = Main.Models
    original = M.create_model(:PNJL)
    for cutoff in (10.,25.), xi in (0.,-0.3,0.4)
        model = M.PNJLModel(merge(original.consts,(;thermal_p_max_inv_fm=cutoff)))
        @test model.params.thermal_p_max_inv_fm == cutoff
        P(y) = -M.omega(model,y[1:5],y[9],y[6:8];xi,p_num=64,t_num=12)
        function grad(y)
            m = M._pnjl_moments(model,y,y[6:8],y[9],xi,64,12,Val(true),(;))
            return SVector(m.gap...,m.rho...,m.entropy)
        end
        for y in ([-1.,-1.5,-2.,.32,.26,.5,-1.9,.2,.72],
                  [-1.5,-1.5,-2.,.38,.42,1.9,1.9,0.,.42])
            m = M._pnjl_moments(model,y,y[6:8],y[9],xi,64,12,Val(true),(;))
            @test m.pressure ≈ P(y) atol=2e-12 rtol=2e-13
            @test grad(y) ≈ ForwardDiff.gradient(P,y) atol=2e-12 rtol=2e-13
            @test ForwardDiff.jacobian(grad,y) ≈ ForwardDiff.hessian(P,y) atol=2e-11 rtol=2e-12
            residual! = M.Conditions.build_residual!(model,M.FixedMu(),y[9],y[6];xi,p_num=64,t_num=12)
            r = zeros(5)
            residual!(r,y[1:5])
            point = vcat(y[1:5],fill(y[6],3),y[9])
            @test r ≈ ForwardDiff.gradient(P,point)[1:5] atol=2e-12 rtol=2e-13
        end
    end
    @test M._trial_rule(original,.2,.4,96,24,:tensor_gauss) === nothing
    @test M._trial_rule(original,.8,-.3,96,24,:rs_reduced_adaptive) === nothing
    @test M._trial_rule(original,.8,-.99,96,24,:tensor_gauss) === nothing
end

@testset "Stationary curvatures and explicit Taylor directions on the same branch" begin
    M = Main.Models
    model = M.create_model(:PNJL)
    for xi in (0.,-.3,.4)
        T, mu = .82,.38
        solve_kw = (;xi,p_num=64,t_num=12)
        r = M.solve(model,M.FixedMu(),T,mu;solve_kw...,residual_norm_max=1e-10)
        @test r.converged && r.residual_norm <= 1e-10
        @test maximum(abs,M.gap_residual(model,r.x_state,T,r.mu_vec;solve_kw...)) <= 1e-10
        kw = (;solve_kw...,model,base_state=r.x_state,base_masses=r.masses,base_mu_vec=r.mu_vec)
        direct = M.bulk_viscosity_coefficients(T,mu;kw...)
        series = M.bulk_viscosity_coefficients(T,mu;kw...,derivative_backend=:taylordiff)
        for field in (:v_n_sq,:dM_dT,:dM_dμB,:ds_dT,:ds_dμB,:dn_dT,:dn_dμB)
            @test getproperty(direct,field) ≈ getproperty(series,field) rtol=1e-7 atol=1e-10
        end
    end
end
