# Independent acceptance of the archive replay, no solver import.
# julia --project=... test_q0_charge_pair.jl ARCHIVE_ROOT OUTPUT [PILOT]
module Q0ChargePairAcceptance
using Test, CSV, SHA, JSON3, Printf
digest(file)=bytes2hex(sha256(read(file)))
readj(file)=JSON3.read(read(file,String))
const base="data/outputs/results/relaxtime/meson_density/freezeout_defaults_20261017_fine"
const channels=(:pi_plus,:pi_minus,:K_plus,:K_minus)
function checked(path)
    @test digest(path)==strip(read(path*".sha256",String))
    readj(path)
end
function accept(raw,out,pilot=nothing)
    input=joinpath(raw,base)
    frozen=checked(joinpath(input,"manifest.json"))
    launch=checked(joinpath(out,"run.json"))
    manifest=checked(joinpath(out,"manifest.json"))
    @test digest(joinpath(out,"run.json"))==manifest.run_sha256
    @test launch.original_scan_identity==frozen.scan_identity
    @test launch.scan_identity==manifest.scan_identity
    @test launch.settings==frozen.settings==manifest.settings
    @test launch.density_route==manifest.density_route=="q0_lambda_reference"
    @test manifest.positive_regression_passed && !manifest.production_authorized && manifest.diagnostic_only
    @test !launch.solver_called && launch.endpoint_policy=="finite_window"
    @test launch.channels.pi_plus==["u","d"] && launch.channels.pi_minus==["d","u"]
    @test launch.channels.K_plus==["u","s"] && launch.channels.K_minus==["s","u"]
    @test all(digest(joinpath(out,String(k)))==s for (k,s) in pairs(manifest.outputs))
    original=CSV.File(joinpath(input,"freezeout_ratios.csv");ntasks=1)
    rows=CSV.File(joinpath(out,"freezeout_ratios.csv");ntasks=1)
    @test length(original)==length(rows)==manifest.point_count==100
    @test count(r->r.plus_passed,rows)==manifest.plus_successful_points==99
    @test count(r->r.minus_passed,rows)==manifest.minus_successful_points
    @test count(r->r.paired_passed,rows)==manifest.paired_successful_points
    @test length(unique((x.profile_name,x.sqrt_s_NN_GeV) for x in rows))==100
    maxplus=maxrho=maxmuB=0.
    for (a,b) in zip(original,rows)
        @test (a.profile_name,a.family,a.source_tag,a.sqrt_s_NN_GeV,a.T_MeV,a.muB_MeV,a.plus_passed)==
              (b.profile_name,b.family,b.source_tag,b.sqrt_s_NN_GeV,b.T_MeV,b.muB_MeV,b.plus_passed)
        @test b.paired_passed==(b.plus_passed && b.minus_passed)
        @test b.positive_regression_passed && b.diagnostic_only && !b.production_authorized
        @test b.point_path=="points/$(b.profile_name)/"*@sprintf("energy_%03d.json",b.energy_index)
        p=checked(joinpath(out,b.point_path))
        src=joinpath(input,b.point_path)
        @test digest(src)==b.background_source_sha256==p.background_source_sha256
        @test p.scan_identity==manifest.scan_identity
        @test p.background==readj(src).background
        bg=p.background.bg
        @test isapprox(b.muQ_MeV,(bg.mu.u-bg.mu.d)*launch.hc_MeV_fm;atol=1e-12)
        @test isapprox(b.muS_MeV,(bg.mu.d-bg.mu.s)*launch.hc_MeV_fm;atol=1e-12)
        maxmuB=max(maxmuB,abs(b.muB_MeV-(bg.mu.u+2bg.mu.d)*launch.hc_MeV_fm))
        for c in channels
            ch=p.channels[c]
            @test ch.density_route=="q0_lambda_reference" && ch.density_prescription=="finite_window"
            @test count(r->r.endpoint_warning,ch.rows)==b[Symbol(c,:_endpoint_warning_shells)]
            v=b[Symbol(c,:_density_inv_fm3)]
            if ch.passed
                @test length(ch.rows)==32 && all(r->r.passed && isfinite(r.density),ch.rows)
                @test v==ch.density_inv_fm3 && all(r->0<r.q_inv_fm<8 && r.omega_lower_inv_fm==1e-5,ch.rows)
                @test isapprox(sum(r.weight*r.density for r in ch.rows),v;rtol=1e-12,atol=1e-15)
                @test all(isapprox(r.bound+r.landau+r.pair,r.density;rtol=1e-11,atol=1e-15) for r in ch.rows)
                if c in (:pi_plus,:K_plus)
                    maxrho=max(maxrho,abs(v-a[Symbol(c,:_density_inv_fm3)]))
                    @test isapprox(v,a[Symbol(c,:_density_inv_fm3)];rtol=1e-9,atol=1e-12)
                end
            else
                @test isnan(v) && ch.density_inv_fm3===nothing && !isempty(ch.reason)
                @test b[Symbol(c,:_failure_reason)]==ch.reason
                println("failed: ",b.profile_name," ",b.sqrt_s_NN_GeV," ",c," ",ch.reason," origin=",p.failed_channel_origin[c])
            end
        end
        for (k,pi,ok,ratio) in ((:K_plus,:pi_plus,b.plus_passed,b.Kplus_over_pi_plus),
                                 (:K_minus,:pi_minus,b.minus_passed,b.Kminus_over_pi_minus))
            x,y=p.channels[k],p.channels[pi]
            @test ok==(x.passed && y.passed && y.density_inv_fm3>0)
            if ok
                @test x.density_inv_fm3/y.density_inv_fm3==ratio
            else
                @test isnan(ratio)
            end
        end
        if b.plus_passed
            maxplus=max(maxplus,abs(a.Kplus_over_pi_plus-b.Kplus_over_pi_plus))
            @test isapprox(b.Kplus_over_pi_plus,a.Kplus_over_pi_plus;rtol=1e-9,atol=1e-12)
        end
    end
    @test maxmuB<1e-9
    println("max |delta K+/pi+|=",maxplus," max |delta plus density|=",maxrho," max |delta muB| MeV=",maxmuB)
    for family in ("cleymans2006","andronic2018")
        g=filter(r->r.profile_name==family,collect(rows))
        @test length(g)==50
        both=filter(r->r.paired_passed,g)
        i=only(filter(r->r.sqrt_s_NN_GeV==7.7,both))
        println(family,": 7.7 + ",i.Kplus_over_pi_plus," - ",i.Kminus_over_pi_minus,
            " nPi+=",i.pi_plus_density_inv_fm3," nK+=",i.K_plus_density_inv_fm3,
            " nPi-=",i.pi_minus_density_inv_fm3," nK-=",i.K_minus_density_inv_fm3,
            " T=",i.T_MeV," muB=",i.muB_MeV," muQ=",i.muQ_MeV," muS=",i.muS_MeV)
        for k in (:Kplus_over_pi_plus,:Kminus_over_pi_minus)
            v=[r[k] for r in both]
            println(family," ",k," n=",length(v)," range=",extrema(v)," argmax GeV=",both[argmax(v)].sqrt_s_NN_GeV)
        end
    end
    if pilot!==nothing
        sym=checked(joinpath(pilot,"symmetric_control.json"))
        cc=checked(joinpath(pilot,"conjugate_control.json"))
        c=only(filter(r->r.sqrt_s_NN_GeV==7.7 && r.profile_name=="cleymans2006",collect(rows)))
        for (x,y) in ((:K_plus,:K_minus),(:pi_plus,:pi_minus))
            @test sym.channels[x].density_inv_fm3==sym.channels[y].density_inv_fm3
            @test cc.channels[x].density_inv_fm3==c[Symbol(y,:_density_inv_fm3)]
            @test cc.channels[y].density_inv_fm3==c[Symbol(x,:_density_inv_fm3)]
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    @testset "frozen q0 charged-pair archive" begin
        accept(ARGS...)
    end
end
end

