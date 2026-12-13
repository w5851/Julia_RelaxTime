module ChargedFixedPointContract
using Test
include(joinpath(@__DIR__, "../../../scripts/analysis/relaxtime/compare_charged_rpa_ordered_fixedpoints.jl"))

@testset "Charged RPA fixed points at zero and finite baryon density" begin
    rows = withenv("CHARGED_RPA_COARSE_ENERGY_NODES" => "32",
                   "CHARGED_RPA_REFINED_ENERGY_NODES" => "64",
                   "CHARGED_RPA_FIXED_T_MEV" => "170", "CHARGED_RPA_FIXED_MUB_MEV" => "240") do
        build_fixedpoint_rows()
    end
    @test Set(r.background_label for r in rows) == Set(["charge_symmetric_reference", "finite_bqs_reference"])
    for mu in (0., 240.)
        sample = filter(r -> r.muB_MeV == mu, rows)
        @test Set(r.meson for r in sample) == Set(["pi_plus", "pi_minus", "K_plus", "K_minus"])
        for channel in unique(r.meson for r in sample)
            group = filter(r -> r.meson == channel, sample)
            @test Set(r.variant for r in group) == Set(["ordered_retarded_eta_coarse",
                "ordered_retarded_nodes_coarse", "ordered_retarded_refined",
                "ordered_legacy_B0", "legacy_symmetrized_B0"])
        end
        @test all(r -> r.production_candidate_status == "not_authorized" &&
            !isempty(r.kernel_pair) && isfinite(r.coupling_fm2), sample)
        refined = filter(r -> r.variant == "ordered_retarded_refined", sample)
        @test all(r -> r.Pi_relative_to_refined == r.inverse_relative_to_refined ==
            r.propagator_relative_to_refined == 0, refined)
        check = iszero(mu) ? isfinite : isnan
        @test all(r -> check(r.Pi_positive_energy_partner_relative) &&
            check(r.propagator_positive_energy_partner_relative), sample)
        @test all(r -> r.positive_energy_charge_partner_status ==
            (iszero(mu) ? "evaluated_muB0" : "not_applicable_finite_mu"), sample)
    end
end
end
