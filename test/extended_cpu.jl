# Standalone tests for the layered sea-ice kernel and both opt-in convection hosts.
# Share one Julia process to amortize package loading across the three tests.
include("sea_ice_lead_closing_snow_fixed_point.jl")
include("tiedtke_bechtold_host.jl")
include("tiedtke_bechtold_stage1b_host.jl")
println("READYESM_EXTENDED_CPU_PASS")
