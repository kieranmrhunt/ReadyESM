"""Data-independent CPU gate for a fresh ReadyESM source checkout."""

using ReadyESM, Test

get(ENV, "READYESM_TEST_DEVICE", "cpu") == "cpu" ||
    error("clean checkout smoke requires CPU")

@testset "Production configuration inspection without downloaded inputs" begin
    config = ReadyESM.load_config(
        joinpath(ReadyESM.PROJECT_ROOT, "config", "production.yml");
        check_input_files=false,
    )
    @test config.device == :gpu
    @test (config.truncation, config.nlayers) == (31, 27)
    @test config.duration_days == 730
    @test config.forcing.radiation == :rrtmgp_all_sky
    @test config.forcing.cloud_relative_humidity_min == 0.4
    @test config.forcing.aerosol_scheme == :cmip_prescribed
end

include("conservative_humidity_expanded.jl")
include("sea_ice_consistent_pressure.jl")
include("sea_ice_physical_limits.jl")
include("catke_tuple_surface_flux.jl")
println("CLEAN_CHECKOUT_CPU_SMOKE_PASS")
