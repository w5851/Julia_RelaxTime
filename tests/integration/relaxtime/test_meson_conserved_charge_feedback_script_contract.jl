module FeedbackScriptContract
using Test
include(joinpath(@__DIR__, "../../../scripts/analysis/relaxtime/scan_full_kmt_bu_freezeout.jl"))

@testset "Conserved-charge feedback and full KMT output" begin
    model = Models.create_model(:PNJL)
    settings = FeedbackSettings(q_nodes=4, omega_nodes=8)
    point = (sqrt_s_NN_GeV=19.6, T_MeV=170., muB_MeV=240.)
    T, mu = point.T_MeV / ħc_MeV_fm, point.muB_MeV / ħc_MeV_fm
    @test_throws ArgumentError solve_quark_only_bu_ab_point(model, T, mu, FeedbackSettings(q_nodes=0))
    result = solve_quark_only_bu_ab_point(model, T, mu, settings)
    @test result.converged
    row = _row(point, result, :default, 0.4, 0., 0.16, settings, 8, 4, 1e-5)
    @test row.production_candidate_status == "not_authorized"
    @test row.path_profile == "baseline_freezeout"
    @test row.status == "quark_only_full_kmt_bu_ok"
    @test row.gap_residual_norm <= row.quark_residual_norm_max
    @test row.target_Q_over_B == 0.4 && iszero(row.rho_S_target)
    @test (row.p_num, row.t_num, row.q_nodes, row.omega_nodes) == (8, 4, 4, 8)
    @test (row.qmax_fm_inv, row.omega_min_fm_inv, row.omega_max_fm_inv, row.eta_fm_inv) ==
        (settings.qmax, settings.omega_min, settings.omega_max, settings.eta)
    @test (row.scheme, row.phase_convention, row.real_axis_mode) ==
        ("current", "arg_propagator", "finite_eta")
    @test all(isfinite, (row.K12_P, row.K45_P, row.K03_P, row.K38_P,
        row.residual_norm_legacy, row.residual_norm_full))
    for route in (:legacy, :full)
        value(key) = getproperty(row, Symbol(key, "_", route))
        @test value(:Kplus_over_piplus) ≈ value(:n_K_plus) / value(:n_pi_plus)
        @test value(:Kminus_over_piminus) ≈ value(:n_K_minus) / value(:n_pi_minus)
    end
end
end
