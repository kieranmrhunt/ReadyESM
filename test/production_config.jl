using ReadyESM, Test, Dates, SHA

@testset "Released production configuration" begin
    config = load_config(joinpath(ReadyESM.PROJECT_ROOT, "config", "production.yml");
        check_input_files = false)
    @test config.device == :gpu
    @test config.duration_days == 730
    @test config.analysis_start_day == 365
    @test (config.truncation, config.nlayers) == (63, 27)
    @test config.ocean_grid == :tripolar_1degree
    @test (config.ocean_nlongitude, config.ocean_nlatitude, config.ocean_nlayers) == (360, 180, 60)
    @test config.ocean_dynamics
    @test config.sea_ice_dynamics
    @test config.sea_ice_lead_closing_thickness_m == 0.5
    @test config.land_model == :terrarium
    @test config.terrarium_precision == :float64
    @test config.terrarium_soil_layers == 16
    @test config.atmosphere_vertical_diffusion == :holtslag_boville_k_profile_v1
    @test config.atmosphere_pbl_diffusivity_scale == 1.0
    @test config.atmosphere_pbl_mix_momentum
    @test !config.atmosphere_pbl_mix_heat
    @test !config.atmosphere_pbl_mix_humidity
    @test config.atmosphere_dissipative_heating == :kinetic_energy_v1
    @test ExperimentConfig().atmosphere_dissipative_heating == :off
    @test config.atmosphere_vertical_advection == :centered_full_temperature
    @test config.atmosphere_hyperdiffusion_hours == 4
    @test config.atmosphere_divergence_hyperdiffusion_hours == 4
    @test ExperimentConfig().atmosphere_divergence_hyperdiffusion_hours == 1
    spectral_grid = ReadyESM.SpeedyWeather.SpectralGrid(;
        NF = Float32, trunc = 7,
        Grid = ReadyESM.SpeedyWeather.RingGrids.FullGaussianGrid,
        nlayers = 8)
    horizontal_diffusion = ReadyESM._atmosphere_horizontal_diffusion(config, spectral_grid)
    @test horizontal_diffusion isa ReadyESM.DissipativeHyperDiffusion
    @test horizontal_diffusion.heat
    plain_diffusion = ReadyESM._plain_horizontal_diffusion(horizontal_diffusion)
    @test Second(plain_diffusion.time_scale) == Second(14_400)
    @test Second(plain_diffusion.time_scale_div) == Second(14_400)
    @test config.atmosphere_large_scale_precipitation == :net_column_conservative
    @test !config.atmosphere_large_scale_melt_cooling
    @test config.atmosphere_large_scale_condensation_time_scale_seconds == 2700
    @test isnothing(ExperimentConfig().atmosphere_large_scale_condensation_time_scale_seconds)
    @test !config.atmosphere_moist_mass_coupling
    @test config.atmosphere_saturation_law == :mixed_phase
    @test config.atmosphere_convection == :betts_miller_sigma_rh_v1
    @test config.atmosphere_convection_upper_relative_humidity == 0.6
    @test config.atmosphere_convection_lower_relative_humidity == 0.7
    @test config.atmosphere_convection_transition_top_sigma == 0.3
    @test config.atmosphere_convection_transition_bottom_sigma == 0.7
    @test config.atmosphere_convection_timescale_seconds == 7200
    @test config.atmosphere_initial_spectral_truncation
    @test !ExperimentConfig().atmosphere_initial_spectral_truncation
    @test config.forcing.radiation == :rrtmgp_all_sky
    @test config.forcing.solar_distance_correction
    @test !ExperimentConfig().forcing.solar_distance_correction
    @test config.forcing.co2_ppm == 420
    @test config.forcing.well_mixed_gas_path == joinpath(ReadyESM.PROJECT_ROOT,
        "data", "forcing_1993", "wmghg_cmip6_ssp245_1850-2100.nc")
    @test config.forcing.well_mixed_gas_fixed_year == 1993
    @test config.forcing.ozone_path == joinpath(ReadyESM.PROJECT_ROOT,
        "data", "forcing_1993", "o3_cmip6_historical_199201-199512.nc")
    @test config.forcing.ozone_fixed_year == 0
    @test config.forcing.upper_radiative_cap_path == joinpath(ReadyESM.PROJECT_ROOT,
        "data", "upper_radiative_cap", "era5_1993_sampled_monthly_upper_cap.csv")
    @test bytes2hex(open(SHA.sha256, config.forcing.well_mixed_gas_path)) ==
        "d399d2d530ba946f4a53ec01a25caba956a8e2ac21646f5e02c2f45ef7f1b1b9"
    @test bytes2hex(open(SHA.sha256, config.forcing.ozone_path)) ==
        "fc687e57baba2df2e83182453827f08e1543131b5296602c298c72998b021d15"
    @test bytes2hex(open(SHA.sha256, config.forcing.upper_radiative_cap_path)) ==
        "5f07536991bd4a6a59536f7e5d86b58af803813c043d154d7a7d0d9184f5ca28"
    @test config.forcing.cloud_liquid_water_path_gm2 == 67.5
    @test config.forcing.cloud_ice_water_path_gm2 == 25
    @test config.forcing.cloud_relative_humidity_min == 0.4
    @test config.forcing.aerosol_optical_depth_550nm == 0
    @test config.forcing.aerosol_scheme == :cmip_prescribed
    @test config.forcing.solar_constant_entry == "picontrol"
    @test config.forcing.solar_constant_w_m2 == 1360.7470703125
    @test config.scored_outputs
    @test config.terrarium_surface_albedo == :era5_spectral
    @test config.terrarium_albedo_crossing_band == :equal_halves
    @test config.terrarium_albedo_cycle_sha256 ==
        "2f8e9193e2fea340e81dacc0e486c1d7de7f3b3a1b1e44dfc16ae3eef76f5c0c"
    @test config.terrarium_vegetation_cycle == :cover_lai
    @test config.terrarium_vegetation_cycle_sha256 ==
        "b80d7e01a4390340794030f1f924e5583d813fb163a1f9d875ae749091c13f60"
    @test ExperimentConfig().terrarium_surface_albedo == :constant
    @test ExperimentConfig().terrarium_vegetation_cycle == :off
    for (path, expected) in (
        (config.terrarium_albedo_cycle_path, config.terrarium_albedo_cycle_sha256),
        (config.terrarium_vegetation_cycle_path, config.terrarium_vegetation_cycle_sha256),
    )
        @test isfile(path)
        @test bytes2hex(open(sha256, path)) == expected
    end
    # The prepared aerosol input is intentionally absent from public checkouts.
    # Verify its declared path and published hash there; verify bytes when a
    # local input has been prepared for a data-backed run.
    aerosol_relative_path = joinpath("data", "uoexeter_cmip_2_2_1_prepared_v7",
        "uoexeter_strat_bands_199212_199501_v7.nc")
    aerosol_sha256 = "30e4e7383d6511c85c9aecdf84505bdb9f56d1aba717055aa0097c160daf607a"
    aerosol_path = config.forcing.aerosol_cmip_stratospheric_path
    @test aerosol_path == joinpath(ReadyESM.PROJECT_ROOT, aerosol_relative_path)
    aerosol_guide = read(joinpath(ReadyESM.PROJECT_ROOT, "data", "README_aerosol.md"), String)
    @test occursin(aerosol_relative_path, aerosol_guide)
    @test occursin(aerosol_sha256, aerosol_guide)
    if isfile(aerosol_path)
        @test bytes2hex(open(sha256, aerosol_path)) == aerosol_sha256
    else
        @test_skip isfile(aerosol_path)
    end
end

@testset "Six-month scoring uses the production physics and forcing" begin
    # Check both the effective settings and the full input, including nested
    # forcing. Only the run length and analysis window differ between profiles.
    paths = joinpath.(ReadyESM.PROJECT_ROOT, "config", ("production.yml", "production_six_month.yml"))
    production, scoring = ReadyESM.YAML.load_file.(paths)
    @test scoring == merge(production, Dict("duration_days" => 181, "analysis_start_day" => 0))

    config = load_config(last(paths); check_input_files = false)
    @test (config.duration_days, config.analysis_start_day) == (181, 0)
    @test config.atmosphere_vertical_diffusion == :holtslag_boville_k_profile_v1
    @test config.atmosphere_pbl_mix_momentum
    @test !config.atmosphere_pbl_mix_heat
    @test !config.atmosphere_pbl_mix_humidity
    @test config.forcing.cloud_liquid_water_path_gm2 == 67.5
end

@testset "T31 profiles differ from T63 production only in grid, radiation interval, land mask, liquid path and condensation time" begin
    # Production runs at T63. The T31 profiles keep every T63 setting except
    # the name, the truncation, the radiation interval (hourly at each grid's
    # time step), the named T63 land-sea mask, the cloud liquid water path and
    # their own output folder, so T31 files never overwrite T63 files. The
    # liquid path 67.5 g/m2 comes from the frozen T63 selection rule and the
    # four-member six-month T63 test. T63 fixes the large-scale condensation
    # time at 2700 s. T31 leaves it unset, which is the same 3 steps of 900 s.
    mask_sha256 = "8b8b54b0f7be7db2789c872f5b04dbd3447cdaca1d87687ca0853d8149eb2a5f"
    mask_relative = "data/land_sea_mask_speckfree_v1/land-sea_mask_t63_speckfree.nc"
    for (t31_name, t63_name) in (("production_t31.yml", "production.yml"),
                                 ("production_t31_six_month.yml", "production_six_month.yml"))
        t31, t63 = ReadyESM.YAML.load_file.(joinpath.(ReadyESM.PROJECT_ROOT, "config", (t31_name, t63_name)))
        expected = merge(t31, Dict(
            "name" => "production",
            "truncation" => 63,
            "atmosphere_land_sea_mask_path" => mask_relative,
            "atmosphere_land_sea_mask_sha256" => mask_sha256,
            "atmosphere_large_scale_condensation_time_scale_seconds" => 2700.0,
            "forcing" => merge(t31["forcing"], Dict("radiation_every_n_steps" => 8,
                "cloud_liquid_water_path_gm2" => 67.5)),
            "output_dir" => "artifacts/production",
        ))
        @test t31["name"] == "production_t31"
        @test t31["output_dir"] == "artifacts/production_t31"
        @test t31["truncation"] == 31
        @test t31["forcing"]["radiation_every_n_steps"] == 4
        @test t31["forcing"]["cloud_liquid_water_path_gm2"] == 75
        @test !haskey(t31, "atmosphere_land_sea_mask_path")
        @test !haskey(t31, "atmosphere_large_scale_condensation_time_scale_seconds")
        @test t63 == expected

        config = load_config(joinpath(ReadyESM.PROJECT_ROOT, "config", t63_name);
            check_input_files = false)
        @test (config.truncation, config.nlayers) == (63, 27)
        @test config.atmosphere_timestep_at_t31_minutes == 15
        @test config.forcing.radiation_every_n_steps == 8
        @test config.forcing.cloud_liquid_water_path_gm2 == 67.5
        @test config.atmosphere_land_sea_mask_path == joinpath(ReadyESM.PROJECT_ROOT, mask_relative)
        @test bytes2hex(open(sha256, config.atmosphere_land_sea_mask_path)) == mask_sha256
    end
    sums = read(joinpath(ReadyESM.PROJECT_ROOT, "data", "land_sea_mask_speckfree_v1", "SHA256SUMS"), String)
    @test occursin("$mask_sha256  land-sea_mask_t63_speckfree.nc", sums)
end

@testset "Large-scale condensation time scale is fixed in seconds" begin
    # SpeedyWeather counts the condensation time scale in time steps (3 by default). T63 production fixes
    # 2700 s, which is 6 steps of 450 s. The T31 profile leaves it unset, which is 3 steps of 900 s = 2700 s.
    SW = ReadyESM.SpeedyWeather
    production = load_config(joinpath(ReadyESM.PROJECT_ROOT, "config", "production.yml"); check_input_files = false)
    t31 = load_config(joinpath(ReadyESM.PROJECT_ROOT, "config", "production_t31.yml"); check_input_files = false)
    @test production.atmosphere_large_scale_condensation_time_scale_seconds == 2700
    @test isnothing(t31.atmosphere_large_scale_condensation_time_scale_seconds)
    fields(x) = (; (n => getfield(x, n) for n in fieldnames(typeof(x)))...)
    with(config; kwargs...) = ExperimentConfig(; merge(fields(config), (; kwargs...))...)
    stepper(config, trunc) = SW.Leapfrog(SW.SpectralGrid(; NF = Float32, trunc, nlayers = 8);
        Δt_at_T31 = Second(round(Int, 60 * config.atmosphere_timestep_at_t31_minutes)))
    fixed_t31 = with(t31; atmosphere_large_scale_condensation_time_scale_seconds = 2700.0)
    for (config, trunc, steps) in ((fixed_t31, 31, 3), (production, 63, 6))
        sg = SW.SpectralGrid(; NF = Float32, trunc, nlayers = 8)
        ts = stepper(config, trunc)
        @test Dates.value(ts.Δt_millisec) == 1000 * 2700 ÷ steps
        @test ReadyESM._large_scale_condensation_options(config, ts) == (; time_scale = Float64(steps))
        built = ReadyESM._atmosphere_large_scale_condensation(config, sg, ts)
        @test built isa ReadyESM.NetColumnImplicitCondensation
        @test built.condensation.time_scale === Float32(steps)
        legacy = with(config; atmosphere_large_scale_condensation_time_scale_seconds = nothing)
        @test ReadyESM._large_scale_condensation_options(legacy, ts) == (;)
        @test ReadyESM._atmosphere_large_scale_condensation(legacy, sg, ts).condensation.time_scale === 3.0f0
        melt = with(config; atmosphere_large_scale_melt_cooling = true)
        @test ReadyESM._atmosphere_large_scale_condensation(melt, sg, ts).condensation.condensation.time_scale ===
            Float32(steps)
        observed = with(config; atmosphere_large_scale_precipitation = :upstream_observed)
        @test ReadyESM._atmosphere_large_scale_condensation(observed, sg, ts).condensation.time_scale === Float32(steps)
    end
    # Unset T31 builds the same scheme as 2700 s at T31.
    sg31 = SW.SpectralGrid(; NF = Float32, trunc = 31, nlayers = 8)
    ts31 = stepper(t31, 31)
    @test fields(ReadyESM._atmosphere_large_scale_condensation(t31, sg31, ts31).condensation) ==
          fields(ReadyESM._atmosphere_large_scale_condensation(fixed_t31, sg31, ts31).condensation)
    # Unset leaves the restart identity unchanged. Set, the value is bound.
    @test ReadyESM._dynamic_config_identity_hash(t31) != ReadyESM._dynamic_config_identity_hash(fixed_t31)
    @test ReadyESM._dynamic_config_identity_hash(production) != ReadyESM._dynamic_config_identity_hash(
        with(production; atmosphere_large_scale_condensation_time_scale_seconds = nothing))
    valid(config) = ReadyESM.validate(config; check_input_files = false)
    @test valid(production) === production
    for bad in (0.0, -1.0, NaN, Inf)
        @test_throws ArgumentError valid(with(production; atmosphere_large_scale_condensation_time_scale_seconds = bad))
    end
end

@testset "Land-sea mask file settings are checked" begin
    # Other production inputs are absent from public checkouts, so these checks
    # skip input files and test the missing mask through the loader itself.
    base = load_config(joinpath(ReadyESM.PROJECT_ROOT, "config", "production.yml");
        check_input_files = false)
    fields(x) = (; (n => getfield(x, n) for n in fieldnames(typeof(x)))...)
    with(config; kwargs...) = ExperimentConfig(; merge(fields(config), (; kwargs...))...)
    valid(config) = ReadyESM.validate(config; check_input_files = false)
    @test isempty(ExperimentConfig().atmosphere_land_sea_mask_path)
    @test isempty(ExperimentConfig().atmosphere_land_sea_mask_sha256)
    @test valid(base) === base
    @test_throws ArgumentError valid(with(base; atmosphere_land_sea_mask_sha256 = ""))
    @test_throws ArgumentError valid(with(base; atmosphere_land_sea_mask_sha256 = uppercase(base.atmosphere_land_sea_mask_sha256)))
    @test_throws ArgumentError valid(with(base; atmosphere_land_sea_mask_path = ""))
    sg = ReadyESM.SpeedyWeather.SpectralGrid(; NF = Float32, trunc = 31, nlayers = 8)
    missing_file = with(base; atmosphere_land_sea_mask_path = base.atmosphere_land_sea_mask_path * ".missing")
    @test_throws ArgumentError ReadyESM._configured_land_sea_mask(sg, missing_file)
    wrong = with(base; atmosphere_land_sea_mask_sha256 = repeat("0", 64))
    @test_throws ArgumentError ReadyESM._configured_land_sea_mask(sg, wrong)
    @test ReadyESM._configured_land_sea_mask(sg, base) isa ReadyESM.SpeedyWeather.EarthLandSeaMask
    @test ReadyESM._configured_land_sea_mask(sg, ExperimentConfig()) isa ReadyESM.SpeedyWeather.EarthLandSeaMask
end
println("PRODUCTION_CONFIG_TEST_PASS")
