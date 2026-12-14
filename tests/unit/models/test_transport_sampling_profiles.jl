using Test, TOML
if !isdefined(Main, :Models)
    include(joinpath(@__DIR__, "..", "..", "..", "src", "models", "Models.jl"))
end
const TSP = Models.TransportSamplingProfiles

@testset "invariant mass transport refuses an off-shell background before computing rates" begin
    runtime = TSP.build_runtime(TSP.load_profile("invariant_mass_v1"))
    eq = (x_state=[-0.1,-0.1,-0.2,0.4,0.3],mu_vec=[0.2,0.2,0.2],masses=[1.0,1.0,2.0])
    @test_throws ArgumentError Models.solve_transport_from_equilibrium(runtime.profile,eq,1.,0.2)
    @test_throws ArgumentError TSP.solve_profile_transport(runtime,merge(eq,(residual_norm=2e-9,)),1.,0.2)
    @test_throws ArgumentError TSP.solve_profile_transport(runtime,merge(eq,(residual_norm=0.,)),1.,0.2)
end

@testset "transport sampling profile effective numerical context" begin
    profile = TSP.load_profile("invariant_mass_v1")
    runtime = TSP.build_runtime(profile)
    baseline = Models.create_model(:PNJL)
    @test profile.algorithm === :invariant_mass
    @test runtime.model.params.thermal_p_max_inv_fm == 25.0
    @test all(k -> k === :thermal_p_max_inv_fm || isequal(getfield(runtime.model.params,k),
        getfield(baseline.params,k)), fieldnames(typeof(baseline.params)))
    @test runtime.workflow_cache.model_cache[:PNJL] === runtime.model
    @test length(runtime.p_grid) == 48
    @test length(runtime.cos_grid) == length(runtime.phi_grid) == 36
    @test sum(runtime.cos_w) ≈ 2.0
    @test sum(runtime.cos_w .* runtime.cos_grid.^2) ≈ 2/3
    @test sum(runtime.phi_w) ≈ 2pi
    @test runtime.tau_kwargs.n_sigma_points == 48
    @test runtime.tau_kwargs.sigma_cache_policy === :invariant_mass
    @test runtime.tau_kwargs.sampling_config.rtol == 6e-5
    @test runtime.tau_kwargs.sampling_config.relative_velocity === :cm
    @test TSP.effective_config(profile).sampling.relative_velocity === :cm
    @test TSP.effective_config(profile).a_polarization == "full_RS"
    @test TSP.effective_config(profile).a_coupling == "full_RS"
    @test TSP.effective_config(profile).internal_density.angular === :exact_RS_Jacobian
    p,w = TSP.AS._cached_semi_infinite_momentum_grid(profile.terminal_integral.p_nodes,
        profile.terminal_integral.scale_inv_fm)
    @test sum(w .* exp.(-p)) ≈ 1.0 rtol=1e-6
    @test sum(w .* p.^2 .* exp.(-p)) ≈ 2.0 rtol=1e-5

    ward = TSP.load_profile("ward_moller_sphere_invariant_v1")
    @test ward.algorithm === :invariant_mass
    @test ward.physics.a_method === :ward_matched
    @test ward.physics.b0_direction === :sphere_average
    @test ward.sampling.relative_velocity === :medium_moller
end

@testset "profile uses full-RS A and coupling conventions" begin
    profile = TSP.load_profile("invariant_mass_v1")
    eq = (x_state=[-0.1,-0.1,-0.2,0.4,0.3],mu_vec=[0.2,0.2,0.2],masses=[1.0,1.0,2.0])
    matched = TSP.point_state(profile,eq,1.0,0.2;xi=0.37)
    isotropic = TSP.point_state(profile,eq,1.0,0.2;xi=0.37,propagator_xi_policy=:isotropic)
    @test matched.thermo_params == isotropic.thermo_params
    @test matched.quark_params == isotropic.quark_params
    full_k = Main.RelaxTime.EffectiveCouplings.calculate_effective_couplings(
        Main.Constants_PNJL.G_fm2,Main.Constants_PNJL.K_fm5,
        Main.RelaxTime.EffectiveCouplings.calculate_G_from_A(matched.quark_params.A.u,eq.masses[1]),
        Main.RelaxTime.EffectiveCouplings.calculate_G_from_A(matched.quark_params.A.s,eq.masses[3]))
    isotropic_k = Main.RelaxTime.EffectiveCouplings.calculate_effective_couplings(
        Main.Constants_PNJL.G_fm2,Main.Constants_PNJL.K_fm5,
        Main.RelaxTime.EffectiveCouplings.calculate_G_from_A(isotropic.propagator_quark_params.A.u,eq.masses[1]),
        Main.RelaxTime.EffectiveCouplings.calculate_G_from_A(isotropic.propagator_quark_params.A.s,eq.masses[3]))
    @test matched.K_coeffs == full_k
    @test matched.K_coeffs != isotropic_k
    @test matched.propagator_quark_params.A != isotropic.propagator_quark_params.A
    zero_a = TSP.point_state(profile,eq,1.0,0.2;xi=0.0)
    zero_b = TSP.point_state(profile,eq,1.0,0.2;xi=0.0,propagator_xi_policy=:isotropic)
    @test all(isapprox(zero_a.propagator_quark_params.A[k],zero_b.propagator_quark_params.A[k];
        rtol=1e-12) for k in (:u,:d,:s))
    @test all(isapprox(zero_a.K_coeffs[k],zero_b.K_coeffs[k]; rtol=1e-12) for k in keys(zero_a.K_coeffs))
    @test_throws ArgumentError TSP.point_state(profile,merge(eq,(masses=[NaN,1.0,2.0],)),1.0,0.2)
end

@testset "invalid sampling profiles fail before a numerical run" begin
    source = TOML.parsefile(TSP.load_profile("invariant_mass_v1").source_path)
    mktempdir() do dir
        for (section,key,value) in (("tau_integral","p_nodes",0),("background","thermal_p_max_inv_fm",Inf),
            ("a_integral","ignored_knob",3),("sampling","max_evaluations",0),
            ("sampling","max_events",100),("sampling","weighted_window",0.1),
            ("sampling","transfer_map","typo"),("sampling","transfer_map",1),
            ("background","finite_rs_rule","typo"))
            data=deepcopy(source)
            data[section][key]=value
            path=joinpath(dir,"invalid.toml")
            open(path,"w") do io
                TOML.print(io,data)
            end
            @test_throws ArgumentError TSP.load_profile(path)
        end
        for legacy_alg in ("thermal_weighted", "thermal_weighted_static")
            data = deepcopy(source)
            data["algorithm"] = legacy_alg
            path = joinpath(dir, "legacy_$(legacy_alg).toml")
            open(path, "w") do io
                TOML.print(io, data)
            end
            @test_throws ArgumentError TSP.load_profile(path)
        end
    end
end

@testset "transport v2 is opt-in; v1 and raw APIs remain reproducible" begin
    @test TSP.build_runtime().profile.id == "invariant_mass_v1"
    @test TSP.AS.DEFAULT_INVARIANT_MASS_CONFIG.transfer_map === :affine
    @test TSP.AS.DEFAULT_INVARIANT_MASS_CONFIG.rtol == 6e-5
    for family in ("invariant_mass", "ward_moller_sphere_invariant")
        legacy = TSP.load_profile(family * "_v1")
        active = TSP.load_profile(family * "_v2")
        @test legacy.physics == active.physics
        @test legacy.sampling.relative_velocity == active.sampling.relative_velocity
        for (profile, rule, mapping, n, rtol, shape) in (
                (legacy, :tensor_gauss, :affine, 48, 6e-5, 1e-5),
                (active, :tensor_gauss, :cubic, 16, 6e-6, 1.2e-6))
            config = TSP.effective_config(profile)
            rt = TSP.build_runtime(profile)
            actual = hasproperty(rt.model, :finite_rs_rule) ? rt.model.finite_rs_rule : :tensor_gauss
            @test actual === config.background.finite_rs_rule === rule
            @test rt.tau_kwargs.sampling_config.transfer_map === config.sampling.transfer_map === mapping
            @test rt.tau_kwargs.n_sigma_points == config.tau_integral.t_nodes == n
            @test rt.tau_kwargs.sampling_config.rtol == config.sampling.rtol == rtol
            @test config.shape_tol ≈ shape
        end
    end
    mktempdir() do dir
        input = TOML.parsefile(TSP.load_profile("invariant_mass_v2").source_path)
        input["tau_integral"]["t_nodes"] = 29
        input["sampling"]["transfer_map"] = "affine"
        input["sampling"]["rtol"] = 4e-6
        path = joinpath(dir,"custom.toml")
        open(io->TOML.print(io,input),path,"w")
        config = TSP.effective_config(TSP.load_profile(path))
        @test config.tau_integral.t_nodes == 29
        @test config.sampling.transfer_map === :affine
        @test config.shape_tol ≈ 8e-7
    end
end
