using Test, TOML
const _CHARGED_GBU_ENTRY_ROOT=normpath(joinpath(@__DIR__,"..","..",".."))
isdefined(Main,:Models) || Base.include(Main,joinpath(_CHARGED_GBU_ENTRY_ROOT,"src","models","Models.jl"))
include(joinpath(_CHARGED_GBU_ENTRY_ROOT,"scripts","relaxtime","run_charged_gbu_freezeout_scan.jl"))
@testset "Charged GBU scan contracts" begin
    cli=ChargedGBUFreezeoutCLI
    @test cli.parse_args(["--help"])===nothing
    opts=cli.parse_args(["--sqrts-list","3,7.7,200","--workers","1","--no-plot","--resume"])
    @test opts[:energies]==[3.,7.7,200.]
    @test opts[:workers]==1 && opts[:resume] && !opts[:make_plot]
    figopts=cli.parse_args(["--figure-output","figures"])
    @test figopts[:figure_output]=="figures"
    @test_throws ErrorException cli.parse_args(["--unknown"])
    @test_throws ErrorException cli.parse_args(["--output"])
    @test_throws ArgumentError Main.Models.solve_charged_meson_density_point(0.0,300.0)
    @test_throws ArgumentError Main.Models.run_charged_gbu_freezeout_scan(output="unused",energies=[NaN])
    w=Main.Models.ChargedGBUWorkflow
    mktempdir() do dir
        path=joinpath(dir,"checkpoint.json")
        w.writejson(path,(density=NaN,passed=false))
        @test w.readjson(path).density===nothing
        open(io->write(io,"{}"),path,"w")
        @test_throws ErrorException w.readjson(path)
    end
    legacy=read(joinpath(_CHARGED_GBU_ENTRY_ROOT,"scripts","relaxtime","run_freezeout_meson_density_scan.jl"),String)
    @test occursin(":regime => :stable",legacy)
end

@testset "PNJL BQS background to ordered charged retarded shell" begin
    models = Main.Models
    workflow = models.ChargedGBUWorkflow
    gbu = Main.RelaxTime.ChargedGBU
    settings = workflow.validate_config(TOML.parsefile(workflow.DEFAULT_CONFIG))
    point = first(models.build_freezeout_scan_points([200.0]))
    eq = workflow.background(models.create_model(:PNJL), point, settings)
    bg = eq.bg
    @test bg.residual <= settings["gates"]["background_residual"]
    @test keys(bg.coupling) == Set(gbu.CHANNELS)
    @test bg.mu.u != bg.mu.s && bg.m.u != bg.m.s
    p = workflow.profile(bg, :K_plus, 1.4, settings)
    inverse = gbu.inverse_propagator(p, 0.7 + p.kernel.shift)
    @test inverse ≈ 1 - 4bg.coupling[:K_plus] * gbu.polarization(p, 0.7 + p.kernel.shift)
    @test gbu.cut_phase(p, 0.7) ≈ -angle(inverse)
    shell = gbu.shell(p; nodes=settings["numerics"]["omega_nodes"])
    @test shell.density ≈ shell.bound + shell.landau + shell.pair
    @test shell.density > 0 && shell.root_count == length(shell.roots)
    @test shell.landau < 0 || shell.pair < 0
    bu_window = gbu.cut_integral(p, 0.25, 0.75, bg.T; formulation=:bu)
    gbu_window = gbu.cut_integral(p, 0.25, 0.75, bg.T; formulation=:gbu)
    @test isfinite(bu_window) && abs(bu_window) > abs(gbu_window) > 0
    @test_throws ArgumentError gbu.cut_integral(p, 0.0, 0.75, bg.T; formulation=:bu)
end
