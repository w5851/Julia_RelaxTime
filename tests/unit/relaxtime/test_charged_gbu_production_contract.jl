using Test,TOML,JSON3
isdefined(Main,:Models) || Base.include(Main,joinpath(@__DIR__,"..","..","..","src","models","Models.jl"))
const W = Main.Models.ChargedGBUWorkflow
@testset "Infinite GBU explicit production contract" begin
    c=TOML.parsefile(W.DEFAULT_CONFIG)
    @test W.validate_config(c)===c
    @test endswith(replace(W.default_figure_output("data/outputs/results/relaxtime/meson_density/charged_gbu_infinite/freezeout_test"),'\\'=>'/'),
        "data/outputs/figures/relaxtime/meson_density/charged_gbu_infinite/freezeout_test")
    @test W.energy_grid([3.,200.,7.7])==[200.,7.7,3.]
    for e in (Float64[],[0.],[NaN],[3.,3.]);@test_throws ArgumentError W.energy_grid(e);end
    for (key,value) in (("thermal_target","finite"),("meson_feedback",true),("production_default",false),("default_tier","formal"))
        bad=deepcopy(c);bad[key]=value;@test_throws ArgumentError W.validate_config(bad)
    end
    bad=deepcopy(c);bad["gates"]["q_relative"]=.1;@test_throws ArgumentError W.validate_config(bad)
    pt=(T_MeV=150.,muB_MeV=300.)
    r=Dict(ch=>(passed=true,density=ch[1]=='K' ? .2 : 1.) for ch in ("pi_plus","pi_minus","K_plus","K_minus"))
    row=W.ratio_row(7.7,pt,r)
    @test row.plus_passed && row.minus_passed
    @test row.Kplus_over_pi_plus==.2
    r["pi_plus"]=(passed=false,density=1.)
    @test isnan(W.ratio_row(7.7,pt,r).Kplus_over_pi_plus)
    @test !W.ratio_row(7.7,pt,Dict()).plus_passed
    a=(density=1.,bound=2.,landau=.1,pair=-1.1,omega_tail=1e-12)
    tails=[(density=10.0^(-j-6),omega_tail=1e-14) for j in 1:4]
    @test W.reduce_bands(a,a,tails,c["gates"]).passed
    @test !W.reduce_bands(merge(a,(bound=2.1,pair=-1.2)),a,tails,c["gates"]).passed
    @test !W.reduce_bands(a,a,reverse(tails),c["gates"]).passed
    @test W.jsonsafe((density=NaN,))["density"]===nothing
    mktempdir() do dir
        W.writejson(joinpath(dir,"result.json"),(density=1.,))
        W.writejson(joinpath(dir,"manifest.json"),(version=1,))
        hashes=W.output_hashes(dir)
        @test haskey(hashes,"result.json") && haskey(hashes,"result.json.sha256")
        @test !haskey(hashes,"manifest.json")
        @test !haskey(hashes,"manifest.json.sha256")
        W.writejson(joinpath(dir,"manifest.json"),(version=2,))
        @test W.output_hashes(dir)==hashes
    end
end

@testset "Integer-typed tail edges are normalized for gauleg" begin
    # JSON3 reads `[8.0,12.0,...]` back as Int64, and a TOML literal written without
    # decimals does the same. gauleg only accepts Float64 endpoints, so the reduced
    # config must be normalized before the tail bands are built.
    for raw in (Any[8,12,16,24,32],Any[8.0,12.0,16.0,24.0,32.0])
        edges=W._tail_edges_inv_fm(Dict{String,Any}("q_tail_edges_inv_fm"=>raw))
        @test edges isa Vector{Float64}
        @test edges==Float64[8,12,16,24,32]
        @test all(p->p isa Tuple{Float64,Float64},collect(zip(edges[1:end-1],edges[2:end])))
    end
end

@testset "Integer-typed tail edges survive a JSON3 round trip" begin
    # Reproduces the failure site: run.json stores [8.0,12.0,...] but JSON3 reads it
    # back with an integral element type, and those values reach gauleg verbatim.
    reparsed=JSON3.read("{\"q_tail_edges_inv_fm\":[8.0,12.0,16.0,24.0,32.0]}")
    n=Dict{String,Any}("q_tail_edges_inv_fm"=>reparsed["q_tail_edges_inv_fm"])
    edges=W._tail_edges_inv_fm(n)
    @test edges isa Vector{Float64}
    @test edges==Float64[8,12,16,24,32]
    @test all(p->p isa Tuple{Float64,Float64},collect(zip(edges[1:end-1],edges[2:end])))
end
