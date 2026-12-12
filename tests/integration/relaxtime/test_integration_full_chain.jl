"""
Integration tests for full call chain with struct parameters.

Tests that struct parameters flow correctly through the entire RelaxationTime module chain:
RelaxationTime → AverageScatteringRate → TotalCrossSection → ScatteringAmplitude → DifferentialCrossSection

Validates Requirements 5.4, 8.3
"""

using Test

# Load test utilities
include("test_utils.jl")

# Load source modules
if !isdefined(Main, :ParameterTypes)
    isdefined(Main, :ParameterTypes) || Base.include(Main, joinpath(@__DIR__, "../../../src/ParameterTypes.jl"))
end

using Main.ParameterTypes: QuarkParams, ThermoParams, as_namedtuple

const _MODEL_ENTRY = joinpath(@__DIR__, "../../../src/models/Models.jl")
if !isdefined(Main, :Models)
    Base.include(Main, _MODEL_ENTRY)
end
using .Main: Models

# Load RelaxationTime module (which includes all dependencies)
if !isdefined(Main, :RelaxationTime)
    Base.include(Main, joinpath(@__DIR__, "../../../src/relaxtime/RelaxTime.jl"))
end

function _build_k_coeffs(q, t)
    nodes_p, weights_p = Main.RelaxTime.GaussLegendre.gauleg(0.0, 20.0, 64)
    A_u = Main.RelaxTime.OneLoopIntegrals.A(q.m.u, q.μ.u, t.T, t.Φ, t.Φbar, nodes_p, weights_p)
    A_s = Main.RelaxTime.OneLoopIntegrals.A(q.m.s, q.μ.s, t.T, t.Φ, t.Φbar, nodes_p, weights_p)
    G_u = Main.RelaxTime.EffectiveCouplings.calculate_G_from_A(A_u, q.m.u)
    G_s = Main.RelaxTime.EffectiveCouplings.calculate_G_from_A(A_s, q.m.s)
    return Main.RelaxTime.EffectiveCouplings.calculate_effective_couplings(
        Main.Constants_PNJL.G_fm2,
        Main.Constants_PNJL.K_fm5,
        G_u,
        G_s,
    )
end

# These tests protect parameter representation through the real call chain.
# Use an explicit small quadrature like the adjacent struct/edge tests; default
# production accuracy and convergence are covered by their own regression tests.
const FULL_CHAIN_QUADRATURE = (p_nodes=4, angle_nodes=3, phi_nodes=5, n_sigma_points=4)

@testset "Integration: Full Call Chain" begin
    
    @testset "Struct parameters flow through entire chain" begin
        # Create struct parameters
        q_struct = QuarkParams(
            (u=1.20, d=1.20, s=2.40),  # m
            (u=0.3, d=0.3, s=0.3)       # μ
        )
        t_struct = ThermoParams(1.0, 0.6, 0.6, 0.0)
        
        K_coeffs = _build_k_coeffs(q_struct, t_struct)
        
        # Create test densities
        densities = (
            u = 0.1,
            d = 0.1,
            s = 0.05,
            ubar = 0.1,
            dbar = 0.1,
            sbar = 0.05
        )
        
        # Call top-level function with struct parameters
        result = Main.RelaxTime.RelaxationTime.relaxation_times(
            q_struct, t_struct, K_coeffs;
            densities = densities,
            sigma_cutoff=5.0,
            FULL_CHAIN_QUADRATURE...
        )
        
        # Verify result structure
        @test haskey(result, :tau)
        @test haskey(result, :tau_inv)
        @test haskey(result, :rates)
        
        # Verify tau has expected flavors
        @test haskey(result.tau, :u)
        @test haskey(result.tau, :d)
        @test haskey(result.tau, :s)
        
        # Verify all relaxation times are finite and positive
        @test isfinite(result.tau.u)
        @test isfinite(result.tau.d)
        @test isfinite(result.tau.s)
        @test result.tau.u > 0
        @test result.tau.d > 0
        @test result.tau.s > 0
        
        # Verify inverse relaxation times
        @test isfinite(result.tau_inv.u)
        @test isfinite(result.tau_inv.d)
        @test isfinite(result.tau_inv.s)
        @test result.tau_inv.u > 0
        @test result.tau_inv.d > 0
        @test result.tau_inv.s > 0
        
        # Verify rates structure
        @test result.rates isa NamedTuple
        @test length(result.rates) > 0
    end
    
    @testset "Struct vs NamedTuple equivalence through full chain" begin
        # Create struct parameters
        q_struct = QuarkParams(
            (u=1.20, d=1.20, s=2.40),  # m
            (u=0.3, d=0.3, s=0.3)       # μ
        )
        t_struct = ThermoParams(1.0, 0.6, 0.6, 0.0)
        
        # Create equivalent NamedTuple parameters
        q_nt = as_namedtuple(q_struct)
        t_nt = as_namedtuple(t_struct)
        
        K_coeffs = _build_k_coeffs(q_struct, t_struct)
        
        densities = (
            u = 0.1,
            d = 0.1,
            s = 0.05,
            ubar = 0.1,
            dbar = 0.1,
            sbar = 0.05
        )
        
        # Call with struct parameters
        result_struct = Main.RelaxTime.RelaxationTime.relaxation_times(
            q_struct, t_struct, K_coeffs;
            densities = densities,
            sigma_cutoff=5.0,
            FULL_CHAIN_QUADRATURE...
        )
        
        # Call with NamedTuple parameters
        result_nt = Main.RelaxTime.RelaxationTime.relaxation_times(
            q_nt, t_nt, K_coeffs;
            densities = densities,
            sigma_cutoff=5.0,
            FULL_CHAIN_QUADRATURE...
        )
        
        # Verify equivalence of relaxation times
        @test approx_equal(result_struct.tau.u, result_nt.tau.u)
        @test approx_equal(result_struct.tau.d, result_nt.tau.d)
        @test approx_equal(result_struct.tau.s, result_nt.tau.s)
        
        # Verify equivalence of inverse relaxation times
        @test approx_equal(result_struct.tau_inv.u, result_nt.tau_inv.u)
        @test approx_equal(result_struct.tau_inv.d, result_nt.tau_inv.d)
        @test approx_equal(result_struct.tau_inv.s, result_nt.tau_inv.s)
        
        # Verify equivalence of rates
        @test keys(result_struct.rates) == keys(result_nt.rates)
        for process in keys(result_struct.rates)
            @test approx_equal(result_struct.rates[process], result_nt.rates[process])
        end
    end
    
    @testset "Different parameter combinations" begin
        densities = (
            u = 0.1,
            d = 0.1,
            s = 0.05,
            ubar = 0.1,
            dbar = 0.1,
            sbar = 0.05
        )
        
        # Test case 1: Lower temperature (non-tachyonic across pi, K, and sigma_K)
        q1 = QuarkParams((u=1.15, d=1.15, s=2.15), (u=0.2, d=0.2, s=0.2))
        t1 = ThermoParams(0.95, 0.55, 0.55, 0.0)
        K_coeffs1 = _build_k_coeffs(q1, t1)
        
        result1 = Main.RelaxTime.RelaxationTime.relaxation_times(
            q1, t1, K_coeffs1;
            densities = densities,
            sigma_cutoff=5.0,
            FULL_CHAIN_QUADRATURE...
        )
        
        @test haskey(result1, :tau)
        @test all(isfinite, values(result1.tau))
        @test all(>(0), values(result1.tau))
        
        # Test case 2: High temperature
        q2 = QuarkParams((u=1.0, d=1.0, s=2.2), (u=0.4, d=0.4, s=0.4))
        t2 = ThermoParams(1.2, 0.7, 0.7, 0.0)
        K_coeffs2 = _build_k_coeffs(q2, t2)
        
        result2 = Main.RelaxTime.RelaxationTime.relaxation_times(
            q2, t2, K_coeffs2;
            densities = densities,
            sigma_cutoff=5.0,
            FULL_CHAIN_QUADRATURE...
        )
        
        @test haskey(result2, :tau)
        @test all(isfinite, values(result2.tau))
        @test all(>(0), values(result2.tau))
        
        # Test case 3: Different quark masses (non-tachyonic across pi, K, and sigma_K)
        q3 = QuarkParams((u=1.1, d=1.1, s=2.3), (u=0.3, d=0.3, s=0.3))
        t3 = ThermoParams(1.15, 0.65, 0.65, 0.0)
        K_coeffs3 = _build_k_coeffs(q3, t3)
        
        result3 = Main.RelaxTime.RelaxationTime.relaxation_times(
            q3, t3, K_coeffs3;
            densities = densities,
            sigma_cutoff=5.0,
            FULL_CHAIN_QUADRATURE...
        )
        
        @test haskey(result3, :tau)
        @test all(isfinite, values(result3.tau))
        @test all(>(0), values(result3.tau))
    end
    
    @testset "Intermediate results consistency" begin
        # Test that intermediate functions in the chain work correctly with structs
        q_struct = QuarkParams(
            (u=1.20, d=1.20, s=2.40),  # m
            (u=0.3, d=0.3, s=0.3)       # μ
        )
        t_struct = ThermoParams(1.0, 0.6, 0.6, 0.0)
        
        K_coeffs = _build_k_coeffs(q_struct, t_struct)
        
        # Ensure quark_params has A field for propagator calculations
        q_with_A = Main.RelaxTime.RelaxationTime.ensure_quark_params_has_A(q_struct, t_struct)
        
        # Test AverageScatteringRate with struct parameters
        process = :us_to_us
        avg_rate = Main.RelaxTime.AverageScatteringRate.average_scattering_rate(
            process, q_with_A, t_struct, K_coeffs;
            sigma_cutoff=5.0,
            FULL_CHAIN_QUADRATURE...
        )
        
        @test isfinite(avg_rate)
        @test avg_rate >= 0
        
        # Test TotalCrossSection with struct parameters
        s = 30.0  # Mandelstam variable (above threshold)
        xs = Main.RelaxTime.TotalCrossSection.total_cross_section(
            process, s, q_with_A, t_struct, K_coeffs
        )
        
        @test isfinite(xs)
        @test xs >= 0
        
        # Test ScatteringAmplitude with struct parameters (needs A field)
        t_var = -1.0  # Mandelstam variable t
        amp_sq = Main.RelaxTime.ScatteringAmplitude.scattering_amplitude_squared(
            process, s, t_var, q_with_A, t_struct, K_coeffs
        )
        
        @test isfinite(amp_sq)
        @test amp_sq >= 0
        
        # Test DifferentialCrossSection core API with kinematic inputs
        m1, m2, m3, m4 = Main.RelaxTime.ParticleSymbols.get_quark_masses_for_process(process, q_with_A)
        u_var = m1^2 + m2^2 + m3^2 + m4^2 - s - t_var
        vars = Main.RelaxTime.ScatteringAmplitude.calculate_mandelstam_variables(s, t_var, u_var, m1, m2, m3, m4)
        M2 = Main.RelaxTime.ScatteringAmplitude.scattering_amplitude_squared(
            process, s, t_var, q_with_A, t_struct, K_coeffs
        )
        dxs = Main.RelaxTime.DifferentialCrossSection.differential_cross_section(
            vars.s_12_plus, vars.s_12_minus, M2
        )
        
        @test isfinite(dxs)
        @test dxs >= 0
    end
    
    @testset "Mixed struct/NamedTuple usage" begin
        # Test mixing struct and NamedTuple parameters
        q_struct = QuarkParams(
            (u=1.20, d=1.20, s=2.40),  # m
            (u=0.3, d=0.3, s=0.3)       # μ
        )
        t_nt = (T=1.0, Φ=0.6, Φbar=0.6, ξ=0.0)
        
        K_coeffs = _build_k_coeffs(q_struct, ThermoParams(t_nt))
        
        densities = (
            u = 0.1,
            d = 0.1,
            s = 0.05,
            ubar = 0.1,
            dbar = 0.1,
            sbar = 0.05
        )
        
        # Call with struct quark_params and NamedTuple thermo_params
        result1 = Main.RelaxTime.RelaxationTime.relaxation_times(
            q_struct, t_nt, K_coeffs;
            densities = densities,
            sigma_cutoff=5.0,
            FULL_CHAIN_QUADRATURE...
        )
        
        @test haskey(result1, :tau)
        @test all(isfinite, values(result1.tau))
        @test all(>(0), values(result1.tau))
        
        # Call with NamedTuple quark_params and struct thermo_params
        q_nt = as_namedtuple(q_struct)
        t_struct = ThermoParams(1.0, 0.6, 0.6, 0.0)
        
        result2 = Main.RelaxTime.RelaxationTime.relaxation_times(
            q_nt, t_struct, K_coeffs;
            densities = densities,
            sigma_cutoff=5.0,
            FULL_CHAIN_QUADRATURE...
        )
        
        @test haskey(result2, :tau)
        @test all(isfinite, values(result2.tau))
        @test all(>(0), values(result2.tau))
        
        # Verify both approaches give same results
        @test approx_equal(result1.tau.u, result2.tau.u)
        @test approx_equal(result1.tau.d, result2.tau.d)
        @test approx_equal(result1.tau.s, result2.tau.s)
    end
end
