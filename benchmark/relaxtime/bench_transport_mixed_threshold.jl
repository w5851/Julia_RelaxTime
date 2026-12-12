# Supplemental stress case at the light-pair threshold of the neutral mixed
# pseudoscalar (eta), beside the published full-RS crossing at xi=0.42–0.43.
# Run from the source checkout being measured. This also works in the original
# checkout with the current transport_e2e_panel.jl copied into benchmark/.
include(joinpath(pwd(),"benchmark","relaxtime","transport_e2e_panel.jl"))
length(ARGS)==2 && ARGS[2] in ("stock","final","oracle","oracle_dense") ||
    error("usage: NEW_OUTPUT_DIR stock|final|oracle|oracle_dense")
empty!(PANEL)
push!(PANEL,("mixed_eta",138.3096002910106,900.,0.43,:stable,"invariant_mass_v1"))
ARGS[2] in ("oracle","oracle_dense") &&
    include(joinpath(PROJECT_ROOT,"benchmark","relaxtime","transport_e2e_oracle.jl"))
run_panel(ARGS)
write(joinpath(ARGS[1],"point_driver_sha256.txt"),bytes2hex(sha256(read(@__FILE__)))*"\n")
