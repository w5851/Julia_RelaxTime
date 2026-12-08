# TransportWorkflow.jl 单元测试
#
# 测试内容：
# 1. 模块加载
# 2. solve_gap_and_transport 接口存在
# 3. TransportIntegrationConfig 可用
# 4. build_equilibrium_params 接口存在

using Test

const PROJECT_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))

if !isdefined(Main, :Models)
    include(joinpath(PROJECT_ROOT, "src", "models", "Models.jl"))
end

const _TW = Models.TransportWorkflow

function _contains_mutable_container(x)
    if x isa Dict || x isa Vector
        return true
    elseif x isa NamedTuple
        for v in values(x)
            _contains_mutable_container(v) && return true
        end
    end
    return false
end

# ============================================================================

@testset "TransportWorkflow" begin

    @testset "solve_gap_and_transport 接口存在" begin
        @test isdefined(_TW, :solve_gap_and_transport)
        @test _TW.solve_gap_and_transport isa Function
    end

    @testset "build_equilibrium_params 接口存在" begin
        @test isdefined(_TW, :build_equilibrium_params)
        @test _TW.build_equilibrium_params isa Function
    end

    @testset "solve_transport_from_equilibrium 接口存在" begin
        @test isdefined(_TW, :solve_transport_from_equilibrium)
        @test _TW.solve_transport_from_equilibrium isa Function
    end

    @testset "reset_transport_workflow_config_cache! 接口存在" begin
        @test isdefined(_TW, :reset_transport_workflow_config_cache!)
        _TW.reset_transport_workflow_config_cache!()
        @test true  # 确保不抛异常
    end

    @testset "WorkflowCache 注入与定向 reset" begin
        @test isdefined(_TW, :WorkflowCache)

        cache = _TW.WorkflowCache()
        profile = get(ENV, "PHYSICS_PARAM_PROFILE", "default")

        @test isempty(cache.model_cache)
        @test isempty(cache.prefer_energy_aniso_cache)
        @test isempty(cache.a_builder_config_cache)
        @test isempty(cache.transport_workflow_defaults_cache)

        model = _TW._get_model(cache, :PNJL)
        prefer = _TW._default_prefer_energy_aniso_from_toml(cache)
        a_cfg = _TW._default_a_builder_config_from_toml(cache)

        @test model !== nothing
        @test haskey(cache.model_cache, :PNJL)
        @test haskey(cache.prefer_energy_aniso_cache, profile)
        @test haskey(cache.a_builder_config_cache, profile)
        @test haskey(cache.transport_workflow_defaults_cache, profile)
        @test prefer isa Bool
        @test a_cfg.p_nodes > 0
        @test a_cfg.a_method == :quadrature
        @test a_cfg.reduced_radial_nodes > 0
        @test a_cfg.reduced_scale > 0.0

        _TW.reset_transport_workflow_config_cache!(cache)

        @test haskey(cache.model_cache, :PNJL)
        @test isempty(cache.prefer_energy_aniso_cache)
        @test isempty(cache.a_builder_config_cache)
        @test isempty(cache.transport_workflow_defaults_cache)
    end

    @testset "fallback schema and local dict isolation" begin
        @test isdefined(_TW, :DEFAULT_PHYSICS_FALLBACK_NT)
        @test isdefined(_TW, :DEFAULT_A_BUILDER_FALLBACK)
        @test !_contains_mutable_container(getproperty(_TW, :DEFAULT_PHYSICS_FALLBACK_NT))
        @test !_contains_mutable_container(getproperty(_TW, :DEFAULT_A_BUILDER_FALLBACK))

        @test isdefined(_TW, :_default_physics_fallback_dict)
        d1 = _TW._default_physics_fallback_dict()
        d2 = _TW._default_physics_fallback_dict()
        d1["transport_workflow"]["prefer_energy_aniso"] = false
        @test d2["transport_workflow"]["prefer_energy_aniso"] == true
    end

    @testset "A builder method override is explicit and mergeable" begin
        base = _TW.DEFAULT_A_BUILDER_FALLBACK
        reduced = _TW._merge_a_builder_config(base, (
            a_method=:reduced,
            reduced_p_max=Inf,
            reduced_radial_nodes=32,
            reduced_scale=5.0,
        ))
        @test reduced.a_method == :reduced
        @test reduced.reduced_p_max == Inf
        @test reduced.reduced_radial_nodes == 32
        @test reduced.reduced_scale == 5.0
        @test reduced.p_nodes == base.p_nodes
        @test_throws ErrorException _TW._merge_a_builder_config(base, (unknown=true,))
    end

    @testset "workflow warning diagnostics payload shape" begin
        @test isdefined(_TW, :_workflow_warning_diagnostics)
        diag = _TW._workflow_warning_diagnostics(T_fm=0.15, mu_fm=0.02, xi=0.1, error_type="ArgumentError")
        @test hasproperty(diag, :job_id)
        @test hasproperty(diag, :profile)
        @test hasproperty(diag, :T_fm)
        @test hasproperty(diag, :mu_fm)
        @test hasproperty(diag, :xi)
        @test hasproperty(diag, :error_type)
        @test diag.T_fm == 0.15
        @test diag.mu_fm == 0.02
        @test diag.xi == 0.1
        @test diag.error_type == "ArgumentError"
    end

    @testset "transport kwargs materialize helpers" begin
        kwargs = (
            p_nodes=24,
            p_max=8.0,
            cos_nodes=6,
            prefer_energy_aniso=false,
            provider=:toy,
            extra_flag=true,
        )

        integration = _TW._extract_transport_integration_kwargs(kwargs)
        cleaned_keep_provider = _TW._finalize_transport_kwargs(kwargs, false)
        cleaned_drop_provider = _TW._finalize_transport_kwargs(kwargs, true)

        @test integration == (p_nodes=24, p_max=8.0, cos_nodes=6)
        @test cleaned_keep_provider == (provider=:toy, extra_flag=true)
        @test cleaned_drop_provider == (extra_flag=true,)
    end

    @testset "models entrypoints are wired directly, not through a facade" begin
        # TransportWorkflow used to hand out a `_models_api()` snapshot of the Models
        # surface.  It now imports the entrypoints it needs, so the contract worth
        # pinning is the binding itself, not a facade that no longer exists.
        @test !isdefined(_TW, :_models_api)
        @test _TW.create_model === Models.create_model
        @test _TW.number_densities === Models.number_densities
        @test _TW.model_thermo === Models.model_thermo
        @test _TW.transport_provider === Models.transport_provider
        @test _TW.prepare_transport_provider === Models.prepare_transport_provider
        @test _TW.TransportProvider === Models.TransportProvider
    end

    @testset "isotropic propagator thermo params normalize ThermoParams" begin
        thermo_params = _TW.ThermoParams((T=0.15, Φ=0.41, Φbar=0.38, ξ=0.32))
        propagator_thermo_params = _TW._isotropic_propagator_thermo_params(thermo_params)

        @test propagator_thermo_params isa _TW.ThermoParams
        @test propagator_thermo_params.T == thermo_params.T
        @test propagator_thermo_params.Φ == thermo_params.Φ
        @test propagator_thermo_params.Φbar == thermo_params.Φbar
        @test propagator_thermo_params.ξ == 0.0
    end

    @testset "workflow reproducibility metadata helper" begin
        @test isdefined(_TW, :_workflow_reproducibility_metadata)
        meta = _TW._workflow_reproducibility_metadata()
        profile = get(ENV, "PHYSICS_PARAM_PROFILE", "default")
        @test hasproperty(meta, :physics_profile)
        @test hasproperty(meta, :physics_config_path)
        @test meta.physics_profile == profile
        @test meta.physics_config_path isa String
        @test endswith(meta.physics_config_path, string(profile, ".toml"))
        reduced_meta = _TW._workflow_reproducibility_metadata(
            a_builder_config=(p_nodes=16, p_max=20.0, cos_nodes=4, use_aniso=true,
                a_method=:reduced, reduced_p_max=Inf, reduced_radial_nodes=32, reduced_scale=5.0))
        @test reduced_meta.a_builder_config.a_method == "reduced"
        @test reduced_meta.a_builder_config.reduced_radial_nodes == 32
    end

    @testset "workflow result includes reproducibility metadata" begin
        tau = (u=1.0, d=1.0, s=1.0, ubar=1.0, dbar=1.0, sbar=1.0)
        res = _TW.solve_gap_and_transport(
            0.15,
            0.0;
            xi=0.0,
            tau=tau,
            compute_tau=false,
            compute_bulk=false,
            p_num=6,
            t_num=4,
            solver_kwargs=(iterations=20,),
            transport_config=_TW.TransportCoefficients.TransportIntegrationConfig(p_nodes=6, p_max=3.0),
        )
        @test hasproperty(res, :reproducibility)
        @test hasproperty(res.reproducibility, :physics_profile)
        @test hasproperty(res.reproducibility, :physics_config_path)
    end

    @testset "workflow rejects non-finite tau from safe_inv semantics" begin
        tau_bad = (u=Inf, d=1.0, s=1.0, ubar=1.0, dbar=1.0, sbar=1.0)
        err = try
            _TW.solve_gap_and_transport(
                0.15,
                0.0;
                xi=0.0,
                tau=tau_bad,
                compute_tau=false,
                compute_bulk=false,
                p_num=6,
                t_num=4,
                solver_kwargs=(iterations=20,),
                transport_config=_TW.TransportCoefficients.TransportIntegrationConfig(p_nodes=6, p_max=3.0),
            )
            nothing
        catch e
            e
        end

        @test err isa ArgumentError
        @test occursin("safe_inv(0)=Inf", sprint(showerror, err))
    end
end
