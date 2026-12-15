using Test
const root=abspath(ARGS[1])
ok=Ref(true)
for file in ["unit/models/test_fixed_mub_conserved_charges.jl",
             "integration/models/test_fixed_mub_conserved_charges_smoke.jl",
             "integration/relaxtime/test_bqs_phase_selection.jl",
             "scripts/relaxtime/test_charged_gbu_contour_scan_contract.jl",
             "integration/relaxtime/test_charged_gbu_freezeout_comparison.jl",
             "integration/pnjl/test_palc_scan_default_smoke.jl"]
 println("Run ",file);flush(stdout)
 try
   include(joinpath(root,"tests",file))
 catch err
   ok[]=false;println("TESTFAIL ",file," ",sprint(showerror,err,catch_backtrace()))
 end
 flush(stdout)
end
@assert ok[]
