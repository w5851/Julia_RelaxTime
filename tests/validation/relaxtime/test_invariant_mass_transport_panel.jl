using Test, CSV
if !isdefined(Main, :PhaseGuidedCLI)
    include(joinpath(@__DIR__, "..", "..", "..", "scripts", "relaxtime", "run_phase_guided_transport_scan.jl"))
end
if !isdefined(Main, :validation_targets_path)
    include(joinpath(@__DIR__, "..", "common", "data_paths.jl"))
end

@testset "continuous transport against converged laboratory-energy integrals" begin
    rows = collect(CSV.File(validation_targets_path("relaxtime","reference","invariant_mass_transport_v1.csv")))
    @test length(unique(r.id for r in rows)) == length(rows) == 12
    mixed = only(CSV.File(validation_targets_path("relaxtime","reference","invariant_mass_mixed_threshold_v1.csv")))
    @test mixed.id == "mixed_eta" && all(r -> r.id != mixed.id, rows)
    sp = Models.TransportSamplingProfiles
    ks = RelaxTime.RelaxationTime.REQUIRED_RATE_KEYS_FOR_TAU
    for row in Iterators.flatten((rows,(mixed,))), name in (row.profile, replace(String(row.profile), "_v1" => "_v2"))
        @testset "$name/$(row.id)" begin
            profile = sp.load_profile(name)
            rt = sp.build_runtime(profile)
            T, mu = row.T_MeV / ħc_MeV_fm, row.muB_MeV / (3ħc_MeV_fm)
            if row.branch == "stable"
                r = Models.solve_gap_and_transport(profile,T,mu;xi=row.xi)
            else
                opts = (model=rt.model,p_num=profile.background.p_nodes,t_num=profile.background.cos_nodes,
                        residual_norm_max=profile.background.residual_norm_max)
                pair = GapTransportScanPhaseEquilibrium.solve_two_branch_candidates(T,mu,row.xi,opts)
                @test pair.distinct
                @test row.branch in ("high","low")
                eq = row.branch == "high" ? pair.high_mass_hadron : pair.low_mass_quark
                r = Models.solve_transport_from_equilibrium(profile,eq,T,mu;xi=row.xi)
            end
            @test r.equilibrium.residual_norm <= 1e-9
            @test r.bulk_coeffs.branch_locked && r.bulk_coeffs.base_residual_norm <= 1e-9
            @test abs(first(r.masses) - row.m_light_inv_fm) < 1e-6
            @test keys(r.rates) == ks && all(v -> isfinite(v) && v >= 0,r.rates)
            actual = merge((; (Symbol("tau_",k)=>v for (k,v) in pairs(r.tau))...),
                (eta_over_s=r.transport.eta/r.thermo_background.entropy,
                 zeta_over_s=r.transport.zeta/r.thermo_background.entropy,sigma_over_T=r.transport.sigma/T))
            for (k,v) in pairs(actual)
                @test abs(v/getproperty(row,k)-1) < 0.001
            end
        end
    end
end
