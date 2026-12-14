Base.@kwdef struct ForcingConfig
    co2_ppm::Float64 = 420.0
    # Optional well-mixed CH4 and N2O for RRTMGP. `nothing` keeps the RRTMGP
    # standard-profile values (1900 ppb and 340 ppb) and leaves the solver
    # untouched, so configurations without these keys are unchanged.
    ch4_ppb::Union{Nothing, Float64} = nothing
    n2o_ppb::Union{Nothing, Float64} = nothing
    # Optional time-varying well-mixed gases (CO2, CH4, N2O, CFC-12, CFC-11-eq) from a sealed annual file
    # (well_mixed_gas_schedule.jl). Empty keeps the constant production gases. A fixed year > 0 holds that year.
    well_mixed_gas_path::String = ""
    well_mixed_gas_fixed_year::Int = 0
    # Optional prescribed zonal-mean ozone from a prepared monthly file (prescribed_ozone.jl). Empty keeps the analytic
    # production profile. A fixed year > 0 repeats that year's twelve months.
    ozone_path::String = ""
    ozone_fixed_year::Int = 0
    # Opt-in January 1993 diagnostic only: ERA5 same-date zonal 5/1 hPa
    # temperatures for two radiation-only cap layers. Not a climatology.
    upper_radiative_cap_path::String = ""
    aerosol_optical_depth_550nm::Float64 = 0.0
    # Optional prescribed CMIP aerosol optics (prescribed_aerosol_cmip.jl, PA2): :none (default) or :cmip_prescribed,
    # the MACv2 pre-industrial background file plus the MACv2-SP-1-0 parameter file; a year > 0 holds that MACv2-SP
    # year, 0 follows the model date. The optional stratospheric file (prepared UOEXETER-CMIP-2-2-1 band moments)
    # follows the model date and needs year 0; empty means tropospheric aerosol only.
    aerosol_scheme::Symbol = :none
    aerosol_cmip_background_path::String = ""
    aerosol_cmip_plumes_path::String = ""
    aerosol_cmip_year::Int = 0
    aerosol_cmip_stratospheric_path::String = ""
    aerosol_species::String = "sulfate"
    radiation::Symbol = :speedy_simplified
    radiation_every_n_steps::Int = 1
    solar_distance_correction::Bool = false
    # Total solar irradiance (src/solar_forcing.jl, design tsi_option_claude/DESIGN.md v2). 1365 W/m2 with an empty source
    # is the SpeedyWeather Earth default that every earlier release used. Any other value must name an entry of the pinned
    # table SOLAR_CONSTANT_ENTRIES (data/cmip6_solar_tsi/tsi_values.toml), agree with its value and carry its label. The
    # provenance records the value with the entry's source file, SHA-256, year and reduction.
    solar_constant_w_m2::Float64 = 1365.0
    solar_constant_source::String = ""
    solar_constant_entry::String = ""
    cloud_scheme::Symbol = :none
    cloud_humidity_search_min_sigma::Float64 = 0.0
    # Relative humidity at which the diagnostic cloud law starts to form humidity cloud
    # (SpeedyWeather DiagnosticClouds relative_humidity_threshold_min). 0.3 is the SPEEDY value
    # and keeps the released behaviour. It is active only with an all-sky cloud scheme.
    cloud_relative_humidity_min::Float64 = 0.3
    cloud_liquid_water_path_gm2::Float64 = 60.0
    cloud_ice_water_path_gm2::Float64 = 25.0
    cloud_condensate_retention_fraction::Float64 = 0.0
    cloud_condensate_residence_time_hours::Float64 = 6.0
end

Base.@kwdef struct CarbonConfig
    mode::Symbol = :off
    atmospheric_co2_ppm::Float64 = 420.0
    ocean_equilibrium_co2_ppm::Float64 = 280.0
    alkalinity_at_salinity_35_umol_kg::Float64 = 2300.0
    chemistry_salinity_floor::Float64 = 5.0
    emissions_pgc_per_year::Float64 = 0.0
end

Base.@kwdef struct ExperimentConfig
    name::String = "baseline"
    device::Symbol = :cpu
    truncation::Int = 15
    nlayers::Int = 8
    duration_days::Float64 = 10.0
    analysis_start_day::Float64 = 0.0
    start_date::DateTime = DateTime(2000, 1, 1)
    atmosphere_timestep_at_t31_minutes::Float64 = 40.0
    # Optional land-sea mask file in the 0.1-degree format of the SpeedyWeather asset, with its SHA-256.
    # Empty keeps the SpeedyWeather asset. See data/land_sea_mask_speckfree_v1/README.md.
    atmosphere_land_sea_mask_path::String = ""
    atmosphere_land_sea_mask_sha256::String = ""
    atmosphere_hyperdiffusion_hours::Float64 = 4.0
    atmosphere_divergence_hyperdiffusion_hours::Float64 = 1.0
    # The metric-v2 operator is numerically stable but failed its matched
    # 30-day climate gate.  Keep it available only through an explicit
    # experiment selection; ordinary configurations inherit the qualified
    # SpeedyWeather 0.21.1 zero-transport control.
    atmosphere_vertical_diffusion::Symbol =
        :speedyweather_0_21_1_zero_operator_control
    # Vertical advection of the dynamical core. The default keeps SpeedyWeather 0.21.1, which advects only the
    # temperature anomaly. :centered_full_temperature ports upstream PR #1286 (full_temperature_vertical_advection.jl).
    atmosphere_vertical_advection::Symbol = :speedyweather_0_21_1_centered
    # K-profile strength-screen parameters (pbl_k_profile_host.jl). Diagnostic experiments only. The defaults keep
    # the K-profile bitwise, and non-default values require atmosphere_vertical_diffusion=holtslag_boville_k_profile_v1.
    atmosphere_pbl_diffusivity_scale::Float64 = 1.0
    atmosphere_pbl_mix_heat::Bool = true
    atmosphere_pbl_mix_humidity::Bool = true
    # Opt-in boundary-layer momentum mixing with the same K-profile coefficients (default false keeps the scheme
    # bitwise). It requires atmosphere_vertical_diffusion=holtslag_boville_k_profile_v1.
    atmosphere_pbl_mix_momentum::Bool = false
    # Opt-in dissipative heating (dissipative_heating.jl): :off (default, the release components unchanged),
    # :diagnose_v1 (record the kinetic-energy loss of the momentum sinks, no heat) or :kinetic_energy_v1 (return it
    # as heat).
    atmosphere_dissipative_heating::Symbol = :off
    atmosphere_large_scale_precipitation::Symbol = :upstream_observed
    # Opt-in (large_scale_melt_cooling.jl): keep the cooling of large-scale snow that melts as it falls, which
    # SpeedyWeather 0.21.1 computes and then discards. Requires net_column_conservative precipitation.
    atmosphere_large_scale_melt_cooling::Bool = false
    # Physical time scale of SpeedyWeather's implicit large-scale condensation, in seconds. SpeedyWeather 0.21.1
    # counts this time scale in time steps (3 by default), so it halves when the time step halves. A positive
    # value fixes the physical time: time_scale = seconds / Δt. Unset keeps SpeedyWeather's 3 time steps and
    # leaves the restart identity unchanged.
    atmosphere_large_scale_condensation_time_scale_seconds::Union{Nothing, Float64} = nothing
    # Saturation law for SpeedyWeather's moist physics and the diagnostic cloud
    # search: :liquid (SpeedyWeather 0.21.1) or :mixed_phase (liquid and ice).
    atmosphere_saturation_law::Symbol = :liquid
    # Zero the l = lmax+1 spectral row of the prognostic state after the initial conditions are set
    # (spectral_truncation.jl). Opt-in: false keeps the existing launch bitwise.
    atmosphere_initial_spectral_truncation::Bool = false
    # Couple the physics vapour sources (E - P) to the air mass, and keep the global mean of the ln(p_s) tendency
    # (moist_mass_coupling.jl). Opt-in for the net-column Betts-Miller host: false keeps every model unchanged.
    atmosphere_moist_mass_coupling::Bool = false
    atmosphere_convection::Symbol = :betts_miller_constant_rh
    atmosphere_convection_timescale_seconds::Int = 14400
    atmosphere_c08_entrainment_scale::Float64 = 0.75
    atmosphere_c08_precipitation_conversion_m_inv::Float64 = 0.0015
    atmosphere_c08_condensate_threshold_kg_kg::Float64 = 0.0005
    atmosphere_c07_momentum_strength::Float64 = 0.5
    atmosphere_c07_maximum_subcycles::Int = 16
    atmosphere_convection_upper_relative_humidity::Float64 = 0.5
    atmosphere_convection_lower_relative_humidity::Float64 = 0.7
    atmosphere_convection_transition_top_sigma::Float64 = 0.3
    atmosphere_convection_transition_bottom_sigma::Float64 = 0.7
    atmosphere_speed_limit_ms::Float64 = 80.0
    atmosphere_speed_limit_drag_per_m::Float64 = 4.0e-7
    atmosphere_surface_speed_limit_ms::Float64 = 80.0
    atmosphere_surface_speed_limit_drag_per_m::Float64 = 4.0e-7
    mixed_layer_depth_m::Float64 = 50.0
    ocean_model::Symbol = :slab
    ocean_grid::Symbol = :idealized
    ocean_dynamics::Bool = false
    sea_ice_dynamics::Bool = false
    sea_ice_momentum_substeps::Int = 240
    sea_ice_pressure_formulation::Symbol = :replacement_pressure
    # Opt-in lead-closing thickness h_0 (m) for the freezing term of the sea-ice concentration rule
    # (src/sea_ice_lead_closing.jl). 0 keeps the release rule, which uses the 0.05 m consolidation thickness.
    sea_ice_lead_closing_thickness_m::Float64 = 0.0
    # Optional southern h_0 (m). `nothing` applies sea_ice_lead_closing_thickness_m everywhere. A number applies that
    # key from the equator northward (cell-centre latitude >= 0) and this one south of it, with 0 keeping the release
    # rule in that hemisphere.
    sea_ice_lead_closing_thickness_south_m::Union{Nothing, Float64} = nothing
    sea_ice_immersed_boundary_drag_coefficient::Float64 = 0.0
    ocean_nlongitude::Int = 32
    ocean_nlatitude::Int = 16
    ocean_nlayers::Int = 4
    ocean_depth_m::Float64 = 1000.0
    ocean_bathymetry_correction::Symbol = :none
    ocean_tripolar_wet_mask::Symbol = :interpolated_mean_elevation
    ocean_shortwave_scheme::Symbol = :two_color_default
    ocean_river_mouth_mixing::Symbol = :none
    ocean_river_mouth_vertical_diffusivity_m2s::Float64 = 1.0e-2
    ocean_river_mouth_horizontal_diffusivity_m2s::Float64 = 4.0e3
    ocean_river_mouth_mixing_depth_m::Float64 = 50.0
    ocean_river_mouth_reference_freshwater_mass_flux_kgm2s::Float64 = 0.0
    ocean_polar_sponge_start_latitude_degrees::Float64 = 70.0
    ocean_polar_sponge_stop_latitude_degrees::Float64 = 75.0
    ocean_polar_sponge_timescale_hours::Float64 = 3.0
    ocean_initial_conditions::Symbol = :analytic
    ecco_year::Int = 1993
    ecco_month::Int = 1
    ecco_initial_conditions_directory::String = ""
    atmosphere_initial_conditions::Symbol = :analytic
    era5_pressure_levels_path::String = ""
    era5_single_levels_path::String = ""
    era5_land_state_path::String = ""
    era5_month::Int = 1
    land_model::Symbol = :speedy_bucket
    terrarium_runoff_routing::Symbol = :equal_area_flux
    terrarium_runoff_enthalpy::Bool = false
    terrarium_initial_conditions::Symbol = :hydrostatic
    terrarium_evapotranspiration::Symbol = :bare_ground
    # Unsaturated conductivity law: released keeps Terrarium's S^(n/(n+1)) inner power; van_genuchten_mualem uses the
    # standard S^(1/m) (Oracle O-007).
    terrarium_unsat_conductivity::Symbol = :van_genuchten_released
    # Opt-in ERA5 visible/NIR direct/diffuse surface albedo; constant preserves the released path.
    terrarium_surface_albedo::Symbol = :constant
    terrarium_albedo_cycle_path::String = ""
    terrarium_albedo_cycle_sha256::String = ""
    terrarium_albedo_crossing_band::Symbol = :equal_halves
    # Optional prescribed seasonal vegetation cover and conditional LAI.
    terrarium_vegetation_cycle::Symbol = :off
    terrarium_vegetation_cycle_path::String = ""
    terrarium_vegetation_cycle_sha256::String = ""
    terrarium_max_leaf_conductance_ms::Float64 = 2.0e-3
    terrarium_min_leaf_conductance_ms::Float64 = 5.0e-5
    terrarium_light_half_saturation_wm2::Float64 = 100.0
    terrarium_vpd_scale_pa::Float64 = 2000.0
    terrarium_canopy_extinction_coefficient::Float64 = 0.5
    terrarium_root_a_m1::Float64 = 7.0
    terrarium_root_b_m1::Float64 = 2.0
    terrarium_soil_layers::Int = 8
    terrarium_max_layer_thickness_m::Float64 = 5.0
    terrarium_timestep_seconds::Float64 = 60.0
    # Opt-in mixed precision: atmosphere/ocean allocations are unaffected.
    terrarium_precision::Symbol = :float32
    output_dir::String = joinpath(PROJECT_ROOT, "artifacts", "baseline")
    # Opt-in: write the files the release scorer reads (monthly.nc, wind.nc, toa_monthly.nc, eddy_6hourly.nc).
    scored_outputs::Bool = false
    # Opt-in read-only sea-ice branch observer v1 (src/sea_ice_branch_observer.jl). A run-control field: it records the
    # final-stage sea-ice thermodynamic update without changing the model state, so it is not in the restart identity.
    sea_ice_branch_observer::Bool = false
    forcing::ForcingConfig = ForcingConfig()
    carbon::CarbonConfig = CarbonConfig()
end

const _LOCALIZED_ESTUARY_MIXING_MODES = (
    :localized_estuary_v1,
    :localized_estuary_v2,
    :localized_estuary_v3,
    :localized_estuary_v4,
    :localized_estuary_v5,
)

const _ECCO_INITIAL_CONDITION_MODES = (
    :ecco_1993,
    :ecco_1993_full_state,
    :ecco_monthly,
    :ecco_monthly_full_state,
)

@inline _is_localized_estuary_mixing(mode::Symbol) =
    mode in _LOCALIZED_ESTUARY_MIXING_MODES

@inline _is_ecco_initial_conditions(mode::Symbol) =
    mode in _ECCO_INITIAL_CONDITION_MODES

@inline _is_full_state_ecco_initial_conditions(mode::Symbol) =
    mode in (:ecco_1993_full_state, :ecco_monthly_full_state)

@inline function _ecco_initial_condition_date(config::ExperimentConfig)
    return config.ocean_initial_conditions in (:ecco_1993, :ecco_1993_full_state) ?
        DateTime(1993, 1, 1) : DateTime(config.ecco_year, config.ecco_month, 1)
end

@inline _ecco_initial_condition_month_label(config::ExperimentConfig) =
    Dates.format(_ecco_initial_condition_date(config), dateformat"yyyy-mm")

function _mapping_value(mapping::AbstractDict, key::AbstractString, default)
    return get(mapping, key, get(mapping, Symbol(key), default))
end

_optional_float(value) = isnothing(value) ? nothing : Float64(value)

function _validate_mapping_keys(mapping, allowed_keys, label)
    mapping isa AbstractDict || throw(ArgumentError(
        "$label must be a YAML mapping",
    ))
    allowed = Set(String.(allowed_keys))
    unknown = sort!(String[
        key isa AbstractString || key isa Symbol ? String(key) : repr(key)
        for key in keys(mapping)
        if !(key isa AbstractString || key isa Symbol) || String(key) ∉ allowed
    ])
    isempty(unknown) || throw(ArgumentError(
        "$label contains unknown key(s): $(join(unknown, ", "))",
    ))
    return mapping
end

function _validate_finite_float_fields(value, label)
    for field in fieldnames(typeof(value))
        field_value = getfield(value, field)
        field_value isa AbstractFloat || continue
        isfinite(field_value) || throw(ArgumentError(
            "$label field $field must be finite",
        ))
    end
    return value
end

function _resolve_optional_path(path_raw)
    path = String(path_raw)
    isempty(path) && return path
    return isabspath(path) ? path : joinpath(PROJECT_ROOT, path)
end

function _parse_start_date(value)
    value isa DateTime && return value
    value isa Date && return DateTime(value)
    try
        return DateTime(String(value))
    catch exception
        throw(ArgumentError(
            "start_date must be an ISO-8601 date or date-time: " *
            sprint(showerror, exception),
        ))
    end
end

"""
    load_config(path; check_input_files=true)

Load and validate an experiment. Set `check_input_files=false` to inspect its
settings before downloading ERA5/ECCO inputs. Model builders always validate
input availability before construction.
"""
function load_config(path::AbstractString; check_input_files::Bool = true)
    raw = YAML.load_file(path)
    _validate_mapping_keys(
        raw,
        fieldnames(ExperimentConfig),
        "experiment configuration",
    )
    forcing_raw = _mapping_value(raw, "forcing", Dict{String, Any}())
    _validate_mapping_keys(
        forcing_raw,
        fieldnames(ForcingConfig),
        "forcing configuration",
    )
    forcing = ForcingConfig(
        co2_ppm = Float64(_mapping_value(forcing_raw, "co2_ppm", 420.0)),
        ch4_ppb = _optional_float(_mapping_value(forcing_raw, "ch4_ppb", nothing)),
        n2o_ppb = _optional_float(_mapping_value(forcing_raw, "n2o_ppb", nothing)),
        well_mixed_gas_path = _resolve_optional_path(
            _mapping_value(forcing_raw, "well_mixed_gas_path", "")),
        well_mixed_gas_fixed_year = Int(_mapping_value(forcing_raw, "well_mixed_gas_fixed_year", 0)),
        ozone_path = _resolve_optional_path(_mapping_value(forcing_raw, "ozone_path", "")),
        ozone_fixed_year = Int(_mapping_value(forcing_raw, "ozone_fixed_year", 0)),
        upper_radiative_cap_path = _resolve_optional_path(
            _mapping_value(forcing_raw, "upper_radiative_cap_path", "")),
        aerosol_optical_depth_550nm = Float64(
            _mapping_value(forcing_raw, "aerosol_optical_depth_550nm", 0.0),
        ),
        aerosol_scheme = Symbol(_mapping_value(forcing_raw, "aerosol_scheme", "none")),
        aerosol_cmip_background_path = _resolve_optional_path(_mapping_value(forcing_raw, "aerosol_cmip_background_path", "")),
        aerosol_cmip_plumes_path = _resolve_optional_path(_mapping_value(forcing_raw, "aerosol_cmip_plumes_path", "")),
        aerosol_cmip_year = Int(_mapping_value(forcing_raw, "aerosol_cmip_year", 0)),
        aerosol_cmip_stratospheric_path = _resolve_optional_path(_mapping_value(forcing_raw, "aerosol_cmip_stratospheric_path", "")),
        aerosol_species = String(_mapping_value(forcing_raw, "aerosol_species", "sulfate")),
        radiation = Symbol(_mapping_value(forcing_raw, "radiation", "speedy_simplified")),
        radiation_every_n_steps = Int(
            _mapping_value(forcing_raw, "radiation_every_n_steps", 1),
        ),
        cloud_scheme = Symbol(_mapping_value(forcing_raw, "cloud_scheme", "none")),
        solar_distance_correction = Bool(
            _mapping_value(forcing_raw, "solar_distance_correction", false),
        ),
        solar_constant_w_m2 = Float64(
            _mapping_value(forcing_raw, "solar_constant_w_m2", DEFAULT_SOLAR_CONSTANT_W_M2),
        ),
        solar_constant_source = String(_mapping_value(forcing_raw, "solar_constant_source", "")),
        solar_constant_entry = String(_mapping_value(forcing_raw, "solar_constant_entry", "")),
        cloud_humidity_search_min_sigma = Float64(
            _mapping_value(forcing_raw, "cloud_humidity_search_min_sigma", 0.0),
        ),
        cloud_relative_humidity_min = Float64(
            _mapping_value(forcing_raw, "cloud_relative_humidity_min", 0.3),
        ),
        cloud_liquid_water_path_gm2 = Float64(
            _mapping_value(forcing_raw, "cloud_liquid_water_path_gm2", 60.0),
        ),
        cloud_ice_water_path_gm2 = Float64(
            _mapping_value(forcing_raw, "cloud_ice_water_path_gm2", 25.0),
        ),
        cloud_condensate_retention_fraction = Float64(
            _mapping_value(
                forcing_raw,
                "cloud_condensate_retention_fraction",
                0.0,
            ),
        ),
        cloud_condensate_residence_time_hours = Float64(
            _mapping_value(
                forcing_raw,
                "cloud_condensate_residence_time_hours",
                6.0,
            ),
        ),
    )
    carbon_raw = _mapping_value(raw, "carbon", Dict{String, Any}())
    _validate_mapping_keys(
        carbon_raw,
        fieldnames(CarbonConfig),
        "carbon configuration",
    )
    carbon = CarbonConfig(
        mode = Symbol(_mapping_value(carbon_raw, "mode", "off")),
        atmospheric_co2_ppm = Float64(
            _mapping_value(carbon_raw, "atmospheric_co2_ppm", 420.0),
        ),
        ocean_equilibrium_co2_ppm = Float64(
            _mapping_value(carbon_raw, "ocean_equilibrium_co2_ppm", 280.0),
        ),
        alkalinity_at_salinity_35_umol_kg = Float64(
            _mapping_value(
                carbon_raw,
                "alkalinity_at_salinity_35_umol_kg",
                2300.0,
            ),
        ),
        chemistry_salinity_floor = Float64(
            _mapping_value(carbon_raw, "chemistry_salinity_floor", 5.0),
        ),
        emissions_pgc_per_year = Float64(
            _mapping_value(carbon_raw, "emissions_pgc_per_year", 0.0),
        ),
    )

    output_dir_raw = String(
        _mapping_value(raw, "output_dir", joinpath("artifacts", "baseline")),
    )
    output_dir = isabspath(output_dir_raw) ? output_dir_raw : joinpath(PROJECT_ROOT, output_dir_raw)
    atmosphere_initial_conditions = Symbol(
        _mapping_value(raw, "atmosphere_initial_conditions", "analytic"),
    )
    ocean_initial_conditions = Symbol(
        _mapping_value(raw, "ocean_initial_conditions", "analytic"),
    )
    era5_month = Int(_mapping_value(raw, "era5_month", 1))
    ecco_year = Int(_mapping_value(raw, "ecco_year", 1993))
    ecco_month = Int(_mapping_value(raw, "ecco_month", 1))
    default_start_date = if atmosphere_initial_conditions in (
        :era5_monthly,
        :era5_instantaneous,
    )
        DateTime(1993, era5_month, 1)
    elseif ocean_initial_conditions in (:ecco_1993, :ecco_1993_full_state)
        # The pinned ECCO initializer below loads the January 1993 state. Keep
        # the model calendar aligned even for analytic-atmosphere experiments
        # that omit an explicit start_date.
        DateTime(1993, 1, 1)
    elseif ocean_initial_conditions in (:ecco_monthly, :ecco_monthly_full_state)
        DateTime(ecco_year, ecco_month, 1)
    else
        DateTime(2000, 1, 1)
    end

    config = ExperimentConfig(
        name = String(_mapping_value(raw, "name", "baseline")),
        device = Symbol(_mapping_value(raw, "device", "cpu")),
        truncation = Int(_mapping_value(raw, "truncation", 15)),
        nlayers = Int(_mapping_value(raw, "nlayers", 8)),
        duration_days = Float64(_mapping_value(raw, "duration_days", 10.0)),
        analysis_start_day = Float64(
            _mapping_value(raw, "analysis_start_day", 0.0),
        ),
        start_date = _parse_start_date(
            _mapping_value(raw, "start_date", default_start_date),
        ),
        atmosphere_timestep_at_t31_minutes = Float64(
            _mapping_value(raw, "atmosphere_timestep_at_t31_minutes", 40.0),
        ),
        atmosphere_land_sea_mask_path = _resolve_optional_path(
            _mapping_value(raw, "atmosphere_land_sea_mask_path", ""),
        ),
        atmosphere_land_sea_mask_sha256 = String(
            _mapping_value(raw, "atmosphere_land_sea_mask_sha256", ""),
        ),
        atmosphere_hyperdiffusion_hours = Float64(
            _mapping_value(raw, "atmosphere_hyperdiffusion_hours", 4.0),
        ),
        atmosphere_divergence_hyperdiffusion_hours = Float64(
            _mapping_value(
                raw,
                "atmosphere_divergence_hyperdiffusion_hours",
                1.0,
            ),
        ),
        atmosphere_vertical_diffusion = Symbol(
            _mapping_value(
                raw,
                "atmosphere_vertical_diffusion",
                "metric_bulk_richardson",
            ),
        ),
        atmosphere_vertical_advection = Symbol(
            _mapping_value(raw, "atmosphere_vertical_advection", "speedyweather_0_21_1_centered"),
        ),
        atmosphere_pbl_diffusivity_scale = Float64(
            _mapping_value(raw, "atmosphere_pbl_diffusivity_scale", 1.0),
        ),
        atmosphere_pbl_mix_heat = Bool(
            _mapping_value(raw, "atmosphere_pbl_mix_heat", true),
        ),
        atmosphere_pbl_mix_humidity = Bool(
            _mapping_value(raw, "atmosphere_pbl_mix_humidity", true),
        ),
        atmosphere_pbl_mix_momentum = Bool(
            _mapping_value(raw, "atmosphere_pbl_mix_momentum", false),
        ),
        atmosphere_dissipative_heating = Symbol(
            _mapping_value(raw, "atmosphere_dissipative_heating", "off"),
        ),
        atmosphere_large_scale_precipitation = Symbol(
            _mapping_value(
                raw,
                "atmosphere_large_scale_precipitation",
                "upstream_observed",
            ),
        ),
        atmosphere_large_scale_melt_cooling = Bool(
            _mapping_value(raw, "atmosphere_large_scale_melt_cooling", false),
        ),
        atmosphere_large_scale_condensation_time_scale_seconds = _optional_float(
            _mapping_value(raw, "atmosphere_large_scale_condensation_time_scale_seconds", nothing),
        ),
        atmosphere_saturation_law = Symbol(
            _mapping_value(raw, "atmosphere_saturation_law", "liquid"),
        ),
        atmosphere_initial_spectral_truncation = Bool(
            _mapping_value(raw, "atmosphere_initial_spectral_truncation", false),
        ),
        atmosphere_moist_mass_coupling = Bool(
            _mapping_value(raw, "atmosphere_moist_mass_coupling", false),
        ),
        atmosphere_convection = Symbol(
            _mapping_value(
                raw,
                "atmosphere_convection",
                "betts_miller_constant_rh",
            ),
        ),
        atmosphere_convection_timescale_seconds = Int(
            _mapping_value(raw, "atmosphere_convection_timescale_seconds", 14400),
        ),
        atmosphere_convection_upper_relative_humidity = Float64(
            _mapping_value(
                raw,
                "atmosphere_convection_upper_relative_humidity",
                0.5,
            ),
        ),
        atmosphere_c08_entrainment_scale = Float64(
            _mapping_value(raw, "atmosphere_c08_entrainment_scale", 0.75),
        ),
        atmosphere_c08_precipitation_conversion_m_inv = Float64(
            _mapping_value(raw, "atmosphere_c08_precipitation_conversion_m_inv", 0.0015),
        ),
        atmosphere_c08_condensate_threshold_kg_kg = Float64(
            _mapping_value(raw, "atmosphere_c08_condensate_threshold_kg_kg", 0.0005),
        ),
        atmosphere_c07_momentum_strength = Float64(
            _mapping_value(raw, "atmosphere_c07_momentum_strength", 0.5),
        ),
        atmosphere_c07_maximum_subcycles = Int(
            _mapping_value(raw, "atmosphere_c07_maximum_subcycles", 16),
        ),
        atmosphere_convection_lower_relative_humidity = Float64(
            _mapping_value(
                raw,
                "atmosphere_convection_lower_relative_humidity",
                0.7,
            ),
        ),
        atmosphere_convection_transition_top_sigma = Float64(
            _mapping_value(
                raw,
                "atmosphere_convection_transition_top_sigma",
                0.3,
            ),
        ),
        atmosphere_convection_transition_bottom_sigma = Float64(
            _mapping_value(
                raw,
                "atmosphere_convection_transition_bottom_sigma",
                0.7,
            ),
        ),
        atmosphere_speed_limit_ms = Float64(
            _mapping_value(raw, "atmosphere_speed_limit_ms", 80.0),
        ),
        atmosphere_speed_limit_drag_per_m = Float64(
            _mapping_value(raw, "atmosphere_speed_limit_drag_per_m", 4.0e-7),
        ),
        atmosphere_surface_speed_limit_ms = Float64(
            _mapping_value(raw, "atmosphere_surface_speed_limit_ms", 80.0),
        ),
        atmosphere_surface_speed_limit_drag_per_m = Float64(
            _mapping_value(
                raw,
                "atmosphere_surface_speed_limit_drag_per_m",
                4.0e-7,
            ),
        ),
        mixed_layer_depth_m = Float64(_mapping_value(raw, "mixed_layer_depth_m", 50.0)),
        ocean_model = Symbol(_mapping_value(raw, "ocean_model", "slab")),
        ocean_grid = Symbol(_mapping_value(raw, "ocean_grid", "idealized")),
        ocean_dynamics = Bool(_mapping_value(raw, "ocean_dynamics", false)),
        sea_ice_dynamics = Bool(_mapping_value(raw, "sea_ice_dynamics", false)),
        sea_ice_momentum_substeps = Int(
            _mapping_value(raw, "sea_ice_momentum_substeps", 240),
        ),
        sea_ice_pressure_formulation = Symbol(
            _mapping_value(
                raw,
                "sea_ice_pressure_formulation",
                "replacement_pressure",
            ),
        ),
        sea_ice_lead_closing_thickness_m = Float64(
            _mapping_value(raw, "sea_ice_lead_closing_thickness_m", 0.0),
        ),
        sea_ice_lead_closing_thickness_south_m = _optional_float(
            _mapping_value(raw, "sea_ice_lead_closing_thickness_south_m", nothing),
        ),
        sea_ice_immersed_boundary_drag_coefficient = Float64(
            _mapping_value(
                raw,
                "sea_ice_immersed_boundary_drag_coefficient",
                0.0,
            ),
        ),
        ocean_nlongitude = Int(_mapping_value(raw, "ocean_nlongitude", 32)),
        ocean_nlatitude = Int(_mapping_value(raw, "ocean_nlatitude", 16)),
        ocean_nlayers = Int(_mapping_value(raw, "ocean_nlayers", 4)),
        ocean_depth_m = Float64(_mapping_value(raw, "ocean_depth_m", 1000.0)),
        ocean_bathymetry_correction = Symbol(
            _mapping_value(raw, "ocean_bathymetry_correction", "none"),
        ),
        ocean_tripolar_wet_mask = Symbol(
            _mapping_value(
                raw,
                "ocean_tripolar_wet_mask",
                "interpolated_mean_elevation",
            ),
        ),
        ocean_shortwave_scheme = Symbol(
            _mapping_value(raw, "ocean_shortwave_scheme", "two_color_default"),
        ),
        ocean_river_mouth_mixing = Symbol(
            _mapping_value(raw, "ocean_river_mouth_mixing", "none"),
        ),
        ocean_river_mouth_vertical_diffusivity_m2s = Float64(
            _mapping_value(
                raw,
                "ocean_river_mouth_vertical_diffusivity_m2s",
                1.0e-2,
            ),
        ),
        ocean_river_mouth_horizontal_diffusivity_m2s = Float64(
            _mapping_value(
                raw,
                "ocean_river_mouth_horizontal_diffusivity_m2s",
                4.0e3,
            ),
        ),
        ocean_river_mouth_mixing_depth_m = Float64(
            _mapping_value(raw, "ocean_river_mouth_mixing_depth_m", 50.0),
        ),
        ocean_river_mouth_reference_freshwater_mass_flux_kgm2s = Float64(
            _mapping_value(
                raw,
                "ocean_river_mouth_reference_freshwater_mass_flux_kgm2s",
                0.0,
            ),
        ),
        ocean_polar_sponge_start_latitude_degrees = Float64(
            _mapping_value(
                raw,
                "ocean_polar_sponge_start_latitude_degrees",
                70.0,
            ),
        ),
        ocean_polar_sponge_stop_latitude_degrees = Float64(
            _mapping_value(
                raw,
                "ocean_polar_sponge_stop_latitude_degrees",
                75.0,
            ),
        ),
        ocean_polar_sponge_timescale_hours = Float64(
            _mapping_value(raw, "ocean_polar_sponge_timescale_hours", 3.0),
        ),
        ocean_initial_conditions = ocean_initial_conditions,
        ecco_year = ecco_year,
        ecco_month = ecco_month,
        ecco_initial_conditions_directory = _resolve_optional_path(
            _mapping_value(raw, "ecco_initial_conditions_directory", ""),
        ),
        atmosphere_initial_conditions = atmosphere_initial_conditions,
        era5_pressure_levels_path = _resolve_optional_path(
            _mapping_value(raw, "era5_pressure_levels_path", ""),
        ),
        era5_single_levels_path = _resolve_optional_path(
            _mapping_value(raw, "era5_single_levels_path", ""),
        ),
        era5_land_state_path = _resolve_optional_path(
            _mapping_value(raw, "era5_land_state_path", ""),
        ),
        era5_month = era5_month,
        land_model = Symbol(_mapping_value(raw, "land_model", "speedy_bucket")),
        terrarium_runoff_routing = Symbol(_mapping_value(
            raw,
            "terrarium_runoff_routing",
            "equal_area_flux",
        )),
        terrarium_runoff_enthalpy = Bool(_mapping_value(
            raw,
            "terrarium_runoff_enthalpy",
            false,
        )),
        terrarium_initial_conditions = Symbol(
            _mapping_value(raw, "terrarium_initial_conditions", "hydrostatic"),
        ),
        terrarium_unsat_conductivity = Symbol(
            _mapping_value(raw, "terrarium_unsat_conductivity", "van_genuchten_released"),
        ),
        terrarium_surface_albedo = Symbol(
            _mapping_value(raw, "terrarium_surface_albedo", "constant"),
        ),
        terrarium_albedo_cycle_path = _resolve_optional_path(
            _mapping_value(raw, "terrarium_albedo_cycle_path", ""),
        ),
        terrarium_albedo_cycle_sha256 = String(
            _mapping_value(raw, "terrarium_albedo_cycle_sha256", ""),
        ),
        terrarium_albedo_crossing_band = Symbol(
            _mapping_value(raw, "terrarium_albedo_crossing_band", "equal_halves"),
        ),
        terrarium_vegetation_cycle = Symbol(
            _mapping_value(raw, "terrarium_vegetation_cycle", "off"),
        ),
        terrarium_vegetation_cycle_path = _resolve_optional_path(
            _mapping_value(raw, "terrarium_vegetation_cycle_path", ""),
        ),
        terrarium_vegetation_cycle_sha256 = String(
            _mapping_value(raw, "terrarium_vegetation_cycle_sha256", ""),
        ),
        terrarium_evapotranspiration = Symbol(
            _mapping_value(raw, "terrarium_evapotranspiration", "bare_ground"),
        ),
        terrarium_max_leaf_conductance_ms = Float64(
            _mapping_value(raw, "terrarium_max_leaf_conductance_ms", 2.0e-3),
        ),
        terrarium_min_leaf_conductance_ms = Float64(
            _mapping_value(raw, "terrarium_min_leaf_conductance_ms", 5.0e-5),
        ),
        terrarium_light_half_saturation_wm2 = Float64(
            _mapping_value(raw, "terrarium_light_half_saturation_wm2", 100.0),
        ),
        terrarium_vpd_scale_pa = Float64(
            _mapping_value(raw, "terrarium_vpd_scale_pa", 2000.0),
        ),
        terrarium_canopy_extinction_coefficient = Float64(
            _mapping_value(raw, "terrarium_canopy_extinction_coefficient", 0.5),
        ),
        terrarium_root_a_m1 = Float64(
            _mapping_value(raw, "terrarium_root_a_m1", 7.0),
        ),
        terrarium_root_b_m1 = Float64(
            _mapping_value(raw, "terrarium_root_b_m1", 2.0),
        ),
        terrarium_soil_layers = Int(_mapping_value(raw, "terrarium_soil_layers", 8)),
        terrarium_max_layer_thickness_m = Float64(
            _mapping_value(raw, "terrarium_max_layer_thickness_m", 5.0),
        ),
        terrarium_timestep_seconds = Float64(
            _mapping_value(raw, "terrarium_timestep_seconds", 60.0),
        ),
        terrarium_precision = Symbol(_mapping_value(raw, "terrarium_precision", "float32")),
        output_dir = output_dir,
        scored_outputs = Bool(_mapping_value(raw, "scored_outputs", false)),
        sea_ice_branch_observer = Bool(_mapping_value(raw, "sea_ice_branch_observer", false)),
        forcing = forcing,
        carbon = carbon,
    )
    validate(config; check_input_files)
    return config
end

# Prognostic cloud selector. Release 4caab68 has one prognostic cloud scheme, prognostic_condensate. The atmosphere
# builder (baseline.jl) uses this selector to wrap the convection in PrognosticCondensateConvection, and the
# Tiedtke-Bechtold stage 1a validation below refuses every member, so a prognostic mode added here is refused with
# Tiedtke-Bechtold too (TB DESIGN.md integration item 6). Same name and form as the root development tree.
const _PROGNOSTIC_CLOUD_SCHEMES = (:prognostic_condensate,)
_uses_prognostic_cloud_condensate(scheme::Symbol) = scheme in _PROGNOSTIC_CLOUD_SCHEMES

# Settings of the Betts-Miller (relaxation time scale, reference relative humidity and its sigma transition) and
# C08/C07 schemes. Tiedtke-Bechtold stage 1a reads none of them, so it requires their defaults.
const _TIEDTKE_BECHTOLD_INERT_CONVECTION_SETTINGS = (
    :atmosphere_convection_timescale_seconds,
    :atmosphere_convection_upper_relative_humidity,
    :atmosphere_convection_lower_relative_humidity,
    :atmosphere_convection_transition_top_sigma,
    :atmosphere_convection_transition_bottom_sigma,
    :atmosphere_c08_entrainment_scale,
    :atmosphere_c08_precipitation_conversion_m_inv,
    :atmosphere_c08_condensate_threshold_kg_kg,
    :atmosphere_c07_momentum_strength,
    :atmosphere_c07_maximum_subcycles,
)

"""Whether a convection symbol selects Tiedtke-Bechtold (stage 1a or stage 1B)."""
_is_tiedtke_bechtold_convection(scheme::Symbol) =
    scheme in (:tiedtke_bechtold_eqcape_stage1, :tiedtke_bechtold_eqcape_stage1b)

"""
Combinations refused with atmosphere_convection = tiedtke_bechtold_eqcape_stage1 (frozen contract
tiedtke_bechtold_claude_v1/frozen_v4, b07062d2: DESIGN.md integration items 1 and 6, STAGE1_CHOICES_DRAFT.md r15 D01,
D02):
1. every prognostic cloud scheme, through the host selector `_uses_prognostic_cloud_condensate`:
   PrognosticCondensateConvection consumes the Betts-Miller process diagnostics and convective rain, and stage 1a
   has no Tiedtke-Bechtold condensate interface (item 6);
2. a saturation law other than liquid: D01 is liquid only and D02 takes the host q_sat, the same function as the
   host large-scale condensation, which holds only for the liquid host law;
3. moist-mass coupling: its per-layer source adapter supports only the net-column Betts-Miller host (also refused by
   the moist-mass check below);
4. a non-default value of any Betts-Miller or C08/C07 setting (`_TIEDTKE_BECHTOLD_INERT_CONVECTION_SETTINGS`): the
   scheme does not read them, so a changed value would look active while having no effect.
"""
function _validate_tiedtke_bechtold_stage1_options(config::ExperimentConfig)
    selected = "atmosphere_convection=$(config.atmosphere_convection)"
    _uses_prognostic_cloud_condensate(config.forcing.cloud_scheme) && throw(ArgumentError(
        "$selected cannot be combined with " *
        "cloud_scheme=$(config.forcing.cloud_scheme): prognostic cloud condensate consumes the Betts-Miller " *
        "convective diagnostics, and stage 1a has no Tiedtke-Bechtold condensate interface",
    ))
    config.atmosphere_saturation_law == :liquid || throw(ArgumentError(
        "$selected requires atmosphere_saturation_law=liquid " *
        "(stage 1a is liquid only and uses the host liquid saturation humidity)",
    ))
    config.atmosphere_moist_mass_coupling && throw(ArgumentError(
        "$selected cannot be combined with " *
        "atmosphere_moist_mass_coupling, which supports only the net-column Betts-Miller host",
    ))
    defaults = ExperimentConfig()
    for name in _TIEDTKE_BECHTOLD_INERT_CONVECTION_SETTINGS
        getfield(config, name) == getfield(defaults, name) || throw(ArgumentError(
            "$name is a Betts-Miller or C08/C07 setting that $selected " *
            "does not read; keep its default $(getfield(defaults, name))",
        ))
    end
    return nothing
end

function validate(config::ExperimentConfig; check_input_files::Bool = true)
    _validate_finite_float_fields(config, "experiment configuration")
    _validate_finite_float_fields(config.forcing, "forcing configuration")
    _validate_finite_float_fields(config.carbon, "carbon configuration")
    config.device in (:cpu, :gpu) || throw(ArgumentError("device must be cpu or gpu"))
    config.truncation >= 7 || throw(ArgumentError("truncation must be at least 7"))
    config.nlayers >= 2 || throw(ArgumentError("nlayers must be at least 2"))
    config.duration_days > 0 || throw(ArgumentError("duration_days must be positive"))
    0 <= config.analysis_start_day < config.duration_days || throw(
        ArgumentError("analysis_start_day must satisfy 0 <= start < duration_days"),
    )
    config.atmosphere_timestep_at_t31_minutes > 0 ||
        throw(ArgumentError("atmosphere_timestep_at_t31_minutes must be positive"))
    if isempty(config.atmosphere_land_sea_mask_path)
        isempty(config.atmosphere_land_sea_mask_sha256) || throw(ArgumentError(
            "atmosphere_land_sea_mask_sha256 requires atmosphere_land_sea_mask_path",
        ))
    else
        occursin(r"^[0-9a-f]{64}$", config.atmosphere_land_sea_mask_sha256) || throw(
            ArgumentError("atmosphere_land_sea_mask_path requires a lowercase SHA-256"),
        )
        !check_input_files || isfile(config.atmosphere_land_sea_mask_path) || throw(
            ArgumentError("land-sea mask file not found: $(config.atmosphere_land_sea_mask_path)"),
        )
    end
    config.atmosphere_hyperdiffusion_hours > 0 || throw(
        ArgumentError("atmosphere_hyperdiffusion_hours must be positive"),
    )
    config.atmosphere_divergence_hyperdiffusion_hours > 0 || throw(
        ArgumentError(
            "atmosphere_divergence_hyperdiffusion_hours must be positive",
        ),
    )
    config.atmosphere_vertical_diffusion in (
        :metric_bulk_richardson,
        :speedyweather_0_21_1_zero_operator_control,
        :holtslag_boville_k_profile_v1,
    ) || throw(ArgumentError(
        "atmosphere_vertical_diffusion must be metric_bulk_richardson, " *
        "speedyweather_0_21_1_zero_operator_control or holtslag_boville_k_profile_v1",
    ))
    config.atmosphere_vertical_advection in ATMOSPHERE_VERTICAL_ADVECTION_OPTIONS || throw(ArgumentError(
        "atmosphere_vertical_advection must be one of $(ATMOSPHERE_VERTICAL_ADVECTION_OPTIONS)",
    ))
    # The K-profile reads the persistent prescribed ocean and land flux inputs of the coupled model.
    config.atmosphere_vertical_diffusion != :holtslag_boville_k_profile_v1 ||
        (config.ocean_model == :oceananigans && config.land_model == :terrarium) || throw(ArgumentError(
            "atmosphere_vertical_diffusion=holtslag_boville_k_profile_v1 requires ocean_model=oceananigans and " *
            "land_model=terrarium (it reads their coupled surface flux inputs)",
        ))
    # Strength-screen parameters: finite scale in (0, 1], at least one mixed quantity (heat, humidity or momentum),
    # and non-default values only with the K-profile.
    0 < config.atmosphere_pbl_diffusivity_scale <= 1 || throw(ArgumentError(
        "atmosphere_pbl_diffusivity_scale must be in (0, 1]",
    ))
    (config.atmosphere_pbl_mix_heat || config.atmosphere_pbl_mix_humidity || config.atmosphere_pbl_mix_momentum) ||
        throw(ArgumentError(
            "atmosphere_pbl_mix_heat, atmosphere_pbl_mix_humidity and atmosphere_pbl_mix_momentum cannot all be false",
        ))
    config.atmosphere_vertical_diffusion == :holtslag_boville_k_profile_v1 ||
        (config.atmosphere_pbl_diffusivity_scale == 1 && config.atmosphere_pbl_mix_heat &&
         config.atmosphere_pbl_mix_humidity && !config.atmosphere_pbl_mix_momentum) || throw(ArgumentError(
            "atmosphere_pbl_diffusivity_scale, atmosphere_pbl_mix_heat, atmosphere_pbl_mix_humidity and " *
            "atmosphere_pbl_mix_momentum require atmosphere_vertical_diffusion=holtslag_boville_k_profile_v1",
        ))
    config.atmosphere_dissipative_heating in DISSIPATIVE_HEATING_MODES || throw(ArgumentError(
        "atmosphere_dissipative_heating must be one of $(join(DISSIPATIVE_HEATING_MODES, ", "))",
    ))
    config.atmosphere_large_scale_precipitation in (
        :upstream_observed,
        :net_column_conservative,
    ) || throw(ArgumentError(
        "atmosphere_large_scale_precipitation must be upstream_observed or " *
        "net_column_conservative",
    ))
    !config.atmosphere_large_scale_melt_cooling ||
        config.atmosphere_large_scale_precipitation == :net_column_conservative || throw(ArgumentError(
            "atmosphere_large_scale_melt_cooling requires atmosphere_large_scale_precipitation=net_column_conservative",
        ))
    seconds = config.atmosphere_large_scale_condensation_time_scale_seconds
    isnothing(seconds) || (isfinite(seconds) && seconds > 0) || throw(ArgumentError(
        "atmosphere_large_scale_condensation_time_scale_seconds must be unset (SpeedyWeather default) or positive",
    ))
    config.atmosphere_saturation_law in (:liquid, :mixed_phase) || throw(ArgumentError(
        "atmosphere_saturation_law must be liquid or mixed_phase",
    ))
    config.atmosphere_convection in (
        :betts_miller_constant_rh,
        :betts_miller_sigma_rh_v1,
        :finite_multiplume_c08_v1,
        :finite_multiplume_c07_v1,
        :tiedtke_bechtold_eqcape_stage1,
        :tiedtke_bechtold_eqcape_stage1b,
    ) || throw(ArgumentError(
        "atmosphere_convection must be betts_miller_constant_rh or " *
        "betts_miller_sigma_rh_v1 or finite_multiplume_c08_v1 or finite_multiplume_c07_v1 or " *
        "tiedtke_bechtold_eqcape_stage1 or tiedtke_bechtold_eqcape_stage1b",
    ))
    # Tiedtke-Bechtold stage 1a and stage 1B (tiedtke_bechtold_host.jl, tiedtke_bechtold_stage1b_host.jl): the same
    # refusals, before the scheme-specific checks below.
    _is_tiedtke_bechtold_convection(config.atmosphere_convection) &&
        _validate_tiedtke_bechtold_stage1_options(config)
    if config.atmosphere_convection in (:finite_multiplume_c08_v1, :finite_multiplume_c07_v1)
        config.device == :cpu || throw(ArgumentError(
            "finite multi-plume convection requires device=cpu",
        ))
        config.forcing.cloud_scheme != :prognostic_condensate || throw(ArgumentError(
            "finite multi-plume convection uses local condensate re-evaporation and requires a diagnostic cloud scheme",
        ))
        for name in (
            :atmosphere_c08_entrainment_scale,
            :atmosphere_c08_precipitation_conversion_m_inv,
            :atmosphere_c08_condensate_threshold_kg_kg,
        )
            value = getproperty(config, name)
            isfinite(value) && value >= 0 || throw(ArgumentError(
                "$name must be non-negative and finite",
            ))
        end
    end
    if config.atmosphere_convection == :finite_multiplume_c07_v1
        isfinite(config.atmosphere_c07_momentum_strength) &&
            isfinite(Float32(config.atmosphere_c07_momentum_strength)) &&
            config.atmosphere_c07_momentum_strength >= 0 || throw(ArgumentError(
                "atmosphere_c07_momentum_strength must be non-negative and finite",
            ))
        config.atmosphere_c07_maximum_subcycles > 0 || throw(ArgumentError(
            "atmosphere_c07_maximum_subcycles must be positive",
        ))
    end
    config.atmosphere_convection_timescale_seconds > 0 || throw(ArgumentError(
        "atmosphere_convection_timescale_seconds must be positive",
    ))
    if config.atmosphere_moist_mass_coupling
        # Supported host only: the Betts-Miller remainder is spread in sigma. Other convection schemes need their
        # own per-layer source adapter before they can be coupled.
        config.atmosphere_convection in (:betts_miller_constant_rh, :betts_miller_sigma_rh_v1) || throw(ArgumentError(
            "atmosphere_moist_mass_coupling requires atmosphere_convection=betts_miller_constant_rh or " *
            "betts_miller_sigma_rh_v1",
        ))
        config.atmosphere_large_scale_precipitation == :net_column_conservative || throw(ArgumentError(
            "atmosphere_moist_mass_coupling requires atmosphere_large_scale_precipitation=net_column_conservative",
        ))
        config.forcing.radiation in (:rrtmgp_clear_sky, :rrtmgp_all_sky) || throw(ArgumentError(
            "atmosphere_moist_mass_coupling requires radiation=rrtmgp_clear_sky or rrtmgp_all_sky",
        ))
        config.forcing.cloud_scheme != :prognostic_condensate || throw(ArgumentError(
            "atmosphere_moist_mass_coupling treats vapour as the only atmospheric water and requires a " *
            "diagnostic cloud scheme",
        ))
        config.atmosphere_vertical_diffusion == :speedyweather_0_21_1_zero_operator_control || throw(ArgumentError(
            "atmosphere_moist_mass_coupling requires atmosphere_vertical_diffusion=" *
            "speedyweather_0_21_1_zero_operator_control",
        ))
    end
    0 <= config.atmosphere_convection_upper_relative_humidity <= 1 || throw(
        ArgumentError(
            "atmosphere_convection_upper_relative_humidity must lie in [0, 1]",
        ),
    )
    0 <= config.atmosphere_convection_lower_relative_humidity <= 1 || throw(
        ArgumentError(
            "atmosphere_convection_lower_relative_humidity must lie in [0, 1]",
        ),
    )
    0 <= config.atmosphere_convection_transition_top_sigma <
        config.atmosphere_convection_transition_bottom_sigma <= 1 || throw(
        ArgumentError(
            "atmosphere convection transition sigmas must satisfy " *
            "0 <= top < bottom <= 1",
        ),
    )
    config.atmosphere_speed_limit_ms > 0 || throw(
        ArgumentError("atmosphere_speed_limit_ms must be positive"),
    )
    config.atmosphere_speed_limit_drag_per_m > 0 || throw(
        ArgumentError("atmosphere_speed_limit_drag_per_m must be positive"),
    )
    config.atmosphere_surface_speed_limit_ms > 0 || throw(
        ArgumentError("atmosphere_surface_speed_limit_ms must be positive"),
    )
    config.atmosphere_surface_speed_limit_drag_per_m > 0 || throw(
        ArgumentError(
            "atmosphere_surface_speed_limit_drag_per_m must be positive",
        ),
    )
    config.mixed_layer_depth_m > 0 || throw(ArgumentError("mixed_layer_depth_m must be positive"))
    config.ocean_model in (:slab, :oceananigans) ||
        throw(ArgumentError("ocean_model must be slab or oceananigans"))
    config.ocean_grid in (
        :idealized,
        :latitude_longitude_1degree,
        :tripolar_1degree,
    ) || throw(ArgumentError(
        "ocean_grid must be idealized, latitude_longitude_1degree, or tripolar_1degree",
    ))
    config.ocean_nlongitude >= 8 || throw(ArgumentError("ocean_nlongitude must be at least 8"))
    config.ocean_nlatitude >= 4 || throw(ArgumentError("ocean_nlatitude must be at least 4"))
    config.ocean_nlayers >= 1 || throw(ArgumentError("ocean_nlayers must be positive"))
    if config.ocean_grid == :latitude_longitude_1degree
        (config.ocean_nlongitude, config.ocean_nlatitude) == (360, 150) ||
            throw(ArgumentError(
                "latitude_longitude_1degree requires ocean dimensions 360x150",
            ))
    end
    if config.ocean_grid == :tripolar_1degree
        config.ocean_nlongitude % 4 == 0 || throw(
            ArgumentError("tripolar ocean_nlongitude must be divisible by 4"),
        )
        config.ocean_nlatitude >= 8 || throw(
            ArgumentError("tripolar ocean_nlatitude must be at least 8"),
        )
        config.ocean_nlayers >= 4 || throw(
            ArgumentError("tripolar ocean_nlayers must be at least 4"),
        )
    end
    config.ocean_depth_m > 0 || throw(ArgumentError("ocean_depth_m must be positive"))
    config.ocean_bathymetry_correction in (
        :none,
        :persian_gulf_1degree_v1,
        :shallow_culdesacs_1degree_v1,
        :shallow_culdesacs_hormuz_1degree_v2,
        :shallow_culdesacs_polar_boundary_1degree_v3,
        :shallow_culdesacs_global_40m_1degree_v4,
    ) || throw(ArgumentError(
        "ocean_bathymetry_correction must be none, " *
        "persian_gulf_1degree_v1, shallow_culdesacs_1degree_v1, " *
        "shallow_culdesacs_hormuz_1degree_v2, or " *
        "shallow_culdesacs_polar_boundary_1degree_v3, or " *
        "shallow_culdesacs_global_40m_1degree_v4",
    ))
    if config.ocean_bathymetry_correction != :none &&
       config.ocean_grid != :latitude_longitude_1degree
        throw(ArgumentError(
            "the configured ocean bathymetry correction requires " *
            "ocean_grid=latitude_longitude_1degree",
        ))
    end
    config.ocean_tripolar_wet_mask in (
        :interpolated_mean_elevation,
        :etopo_majority_area_polar,
    ) || throw(ArgumentError(
        "ocean_tripolar_wet_mask must be interpolated_mean_elevation or " *
        "etopo_majority_area_polar",
    ))
    if config.ocean_tripolar_wet_mask != :interpolated_mean_elevation
        config.ocean_grid == :tripolar_1degree || throw(ArgumentError(
            "ocean_tripolar_wet_mask=etopo_majority_area_polar requires " *
            "ocean_grid=tripolar_1degree",
        ))
        (config.ocean_nlongitude, config.ocean_nlatitude) == (360, 180) ||
            throw(ArgumentError(
                "ocean_tripolar_wet_mask=etopo_majority_area_polar is " *
                "qualified only for the 360x180 tripolar grid",
            ))
    end
    config.ocean_shortwave_scheme in (
        :two_color_default,
        :depth_aware_coastal,
    ) || throw(ArgumentError(
        "ocean_shortwave_scheme must be two_color_default or depth_aware_coastal",
    ))
    (config.ocean_river_mouth_mixing == :none ||
     _is_localized_estuary_mixing(config.ocean_river_mouth_mixing)) ||
        throw(ArgumentError(
            "ocean_river_mouth_mixing must be none, localized_estuary_v1, " *
            "localized_estuary_v2, localized_estuary_v3, localized_estuary_v4, " *
            "or localized_estuary_v5",
        ))
    config.ocean_river_mouth_vertical_diffusivity_m2s > 0 || throw(
        ArgumentError("ocean river-mouth vertical diffusivity must be positive"),
    )
    config.ocean_river_mouth_horizontal_diffusivity_m2s > 0 || throw(
        ArgumentError("ocean river-mouth horizontal diffusivity must be positive"),
    )
    config.ocean_river_mouth_mixing_depth_m > 0 || throw(
        ArgumentError("ocean river-mouth mixing depth must be positive"),
    )
    reference_freshwater_flux =
        config.ocean_river_mouth_reference_freshwater_mass_flux_kgm2s
    isfinite(reference_freshwater_flux) && reference_freshwater_flux >= 0 ||
        throw(ArgumentError(
            "ocean river-mouth reference freshwater mass flux must be finite " *
            "and nonnegative",
        ))
    if config.ocean_river_mouth_mixing == :localized_estuary_v5
        reference_freshwater_flux > 0 || throw(ArgumentError(
            "localized_estuary_v5 requires a positive ocean river-mouth " *
            "reference freshwater mass flux",
        ))
    else
        iszero(reference_freshwater_flux) || throw(ArgumentError(
            "ocean river-mouth reference freshwater mass flux is only active " *
            "for localized_estuary_v5",
        ))
    end
    if config.ocean_river_mouth_mixing != :none
        config.ocean_grid == :tripolar_1degree || throw(ArgumentError(
            "localized river-mouth mixing currently requires " *
            "ocean_grid=tripolar_1degree",
        ))
        config.ocean_dynamics || throw(ArgumentError(
            "localized river-mouth mixing requires ocean_dynamics=true",
        ))
        config.land_model == :terrarium || throw(ArgumentError(
            "localized river-mouth mixing requires land_model=terrarium",
        ))
    end
    0 <= config.ocean_polar_sponge_start_latitude_degrees <
         config.ocean_polar_sponge_stop_latitude_degrees <= 90 || throw(
        ArgumentError(
            "ocean polar sponge latitudes must satisfy 0 <= start < stop <= 90 degrees",
        ),
    )
    config.ocean_polar_sponge_timescale_hours > 0 || throw(
        ArgumentError("ocean_polar_sponge_timescale_hours must be positive"),
    )
    (config.ocean_initial_conditions == :analytic ||
     _is_ecco_initial_conditions(config.ocean_initial_conditions)) || throw(
        ArgumentError(
            "ocean_initial_conditions must be analytic, ecco_1993, " *
            "ecco_1993_full_state, ecco_monthly, or ecco_monthly_full_state",
        ),
    )
    1992 <= config.ecco_year <= 2017 || throw(ArgumentError(
        "ecco_year must be in 1992:2017",
    ))
    1 <= config.ecco_month <= 12 || throw(ArgumentError(
        "ecco_month must be in 1:12",
    ))
    if _is_ecco_initial_conditions(config.ocean_initial_conditions)
        config.ocean_model == :oceananigans || throw(ArgumentError(
            "ECCO ocean/ice initialization requires ocean_model=oceananigans",
        ))
        if config.ocean_initial_conditions in (:ecco_1993, :ecco_1993_full_state)
            (config.ecco_year, config.ecco_month) == (1993, 1) || throw(
                ArgumentError(
                    "legacy ECCO 1993 initialization requires ecco_year=1993 " *
                    "and ecco_month=1",
                ),
            )
            config.start_date == DateTime(1993, 1, 1) || throw(ArgumentError(
                "ECCO 1993-01 ocean/ice initialization requires " *
                "start_date=1993-01-01T00:00:00",
            ))
        else
            (year(config.start_date), month(config.start_date)) ==
                (config.ecco_year, config.ecco_month) || throw(ArgumentError(
                    "generic ECCO monthly initialization requires the model " *
                    "start_date to fall within the configured source month",
                ))
            isempty(config.ecco_initial_conditions_directory) && throw(
                ArgumentError(
                    "generic ECCO monthly initialization requires " *
                    "ecco_initial_conditions_directory",
                ),
            )
        end

        if check_input_files && !isempty(config.ecco_initial_conditions_directory)
            isdir(config.ecco_initial_conditions_directory) || throw(ArgumentError(
                "ECCO initial-condition directory not found: " *
                config.ecco_initial_conditions_directory,
            ))
            date_label = Dates.format(
                _ecco_initial_condition_date(config),
                dateformat"yyyy_mm",
            )
            variables = _is_full_state_ecco_initial_conditions(
                config.ocean_initial_conditions,
            ) ? ("THETA", "SALT", "EVEL", "NVEL", "SSH", "SIheff", "SIarea") :
                ("THETA", "SALT", "SIheff", "SIarea")
            missing_paths = String[]
            for variable in variables
                path = joinpath(
                    config.ecco_initial_conditions_directory,
                    "$(variable)_$(date_label).nc",
                )
                isfile(path) || push!(missing_paths, path)
            end
            isempty(missing_paths) || throw(ArgumentError(
                "ECCO initial-condition directory lacks required file(s): " *
                join(missing_paths, ", "),
            ))
        end
    elseif !isempty(config.ecco_initial_conditions_directory)
        throw(ArgumentError(
            "ecco_initial_conditions_directory requires an ECCO ocean initializer",
        ))
    end
    config.atmosphere_initial_conditions in (
        :analytic,
        :era5_monthly,
        :era5_instantaneous,
    ) || throw(
        ArgumentError(
            "atmosphere_initial_conditions must be analytic, era5_monthly, " *
            "or era5_instantaneous",
        ),
    )
    1 <= config.era5_month <= 12 || throw(ArgumentError("era5_month must be in 1:12"))
    if config.atmosphere_initial_conditions in (
        :era5_monthly,
        :era5_instantaneous,
    )
        isempty(config.era5_pressure_levels_path) && throw(
            ArgumentError("ERA5 initialization requires era5_pressure_levels_path"),
        )
        isempty(config.era5_single_levels_path) && throw(
            ArgumentError("ERA5 initialization requires era5_single_levels_path"),
        )
        !check_input_files || isfile(config.era5_pressure_levels_path) || throw(
            ArgumentError("ERA5 pressure-level file not found: $(config.era5_pressure_levels_path)"),
        )
        !check_input_files || isfile(config.era5_single_levels_path) || throw(
            ArgumentError("ERA5 single-level file not found: $(config.era5_single_levels_path)"),
        )
    end
    config.land_model in (:speedy_bucket, :terrarium) ||
        throw(ArgumentError("land_model must be speedy_bucket or terrarium"))
    config.terrarium_runoff_routing in (
        :equal_area_flux,
        :equal_column_fraction,
    ) || throw(ArgumentError(
        "terrarium_runoff_routing must be equal_area_flux or " *
        "equal_column_fraction",
    ))
    !config.terrarium_runoff_enthalpy || config.land_model == :terrarium || throw(ArgumentError(
        "terrarium_runoff_enthalpy requires land_model=terrarium",
    ))
    config.terrarium_unsat_conductivity in (:van_genuchten_released, :van_genuchten_mualem) || throw(ArgumentError(
        "terrarium_unsat_conductivity must be van_genuchten_released or van_genuchten_mualem",
    ))
    config.terrarium_surface_albedo in (:constant, :era5_spectral) ||
        throw(ArgumentError(
            "terrarium_surface_albedo must be constant or era5_spectral",
        ))
    config.terrarium_albedo_crossing_band in (:equal_halves, :visible, :near_infrared) ||
        throw(ArgumentError(
            "terrarium_albedo_crossing_band must be equal_halves, visible or near_infrared",
        ))
    if config.terrarium_surface_albedo == :era5_spectral
        config.land_model == :terrarium || throw(ArgumentError(
            "ERA5 spectral albedo requires land_model=terrarium",
        ))
        config.ocean_model == :oceananigans || throw(ArgumentError(
            "ERA5 spectral albedo requires ocean_model=oceananigans",
        ))
        isempty(config.terrarium_albedo_cycle_path) && throw(ArgumentError(
            "ERA5 spectral albedo requires terrarium_albedo_cycle_path",
        ))
        occursin(r"^[0-9a-f]{64}$", config.terrarium_albedo_cycle_sha256) ||
            throw(ArgumentError("ERA5 spectral albedo requires a lowercase SHA-256"))
        !check_input_files || isfile(config.terrarium_albedo_cycle_path) ||
            throw(ArgumentError(
                "seasonal albedo source not found: $(config.terrarium_albedo_cycle_path)",
            ))
    elseif !isempty(config.terrarium_albedo_cycle_path) ||
           !isempty(config.terrarium_albedo_cycle_sha256) ||
           config.terrarium_albedo_crossing_band != :equal_halves
        throw(ArgumentError(
            "seasonal albedo source settings require terrarium_surface_albedo=era5_spectral",
        ))
    end
    config.terrarium_initial_conditions in (
        :hydrostatic,
        :era5_instantaneous,
    ) || throw(ArgumentError(
        "terrarium_initial_conditions must be hydrostatic or era5_instantaneous",
    ))
    if config.terrarium_initial_conditions == :era5_instantaneous
        config.land_model == :terrarium || throw(ArgumentError(
            "terrarium_initial_conditions=era5_instantaneous requires land_model=terrarium",
        ))
        isempty(config.era5_land_state_path) && throw(ArgumentError(
            "ERA5 Terrarium initialization requires era5_land_state_path",
        ))
        !check_input_files || isfile(config.era5_land_state_path) || throw(ArgumentError(
            "ERA5 land-state file not found: $(config.era5_land_state_path)",
        ))
    end
    config.terrarium_evapotranspiration in (
        :bare_ground,
        :era5_prescribed_vegetation,
    ) || throw(ArgumentError(
        "terrarium_evapotranspiration must be bare_ground or " *
        "era5_prescribed_vegetation",
    ))
    if config.terrarium_evapotranspiration == :era5_prescribed_vegetation
        config.land_model == :terrarium || throw(ArgumentError(
            "ERA5 prescribed vegetation requires land_model=terrarium",
        ))
        config.terrarium_initial_conditions == :era5_instantaneous || throw(
            ArgumentError(
                "ERA5 prescribed vegetation requires " *
                "terrarium_initial_conditions=era5_instantaneous",
            ),
        )
    end
    config.terrarium_vegetation_cycle in (:off, :cover_lai) || throw(ArgumentError(
        "terrarium_vegetation_cycle must be off or cover_lai",
    ))
    if config.terrarium_vegetation_cycle == :cover_lai
        config.terrarium_evapotranspiration == :era5_prescribed_vegetation || throw(ArgumentError(
            "seasonal vegetation requires the existing ERA5-prescribed evapotranspiration scheme",
        ))
        isempty(config.terrarium_vegetation_cycle_path) && throw(ArgumentError("seasonal vegetation source path is required"))
        occursin(r"^[0-9a-f]{64}$", config.terrarium_vegetation_cycle_sha256) ||
            throw(ArgumentError("seasonal vegetation requires a SHA256 source identity"))
        !check_input_files || isfile(config.terrarium_vegetation_cycle_path) ||
            throw(ArgumentError("seasonal vegetation source file not found"))
    else
        isempty(config.terrarium_vegetation_cycle_path) && isempty(config.terrarium_vegetation_cycle_sha256) ||
            throw(ArgumentError("off vegetation cycle must not specify a source"))
    end
    0 < config.terrarium_min_leaf_conductance_ms <=
        config.terrarium_max_leaf_conductance_ms || throw(ArgumentError(
            "Terrarium leaf conductances must satisfy 0 < minimum <= maximum",
        ))
    config.terrarium_light_half_saturation_wm2 > 0 || throw(ArgumentError(
        "Terrarium light half-saturation must be positive",
    ))
    config.terrarium_vpd_scale_pa > 0 || throw(ArgumentError(
        "Terrarium VPD scale must be positive",
    ))
    config.terrarium_canopy_extinction_coefficient > 0 || throw(ArgumentError(
        "Terrarium canopy extinction coefficient must be positive",
    ))
    config.terrarium_root_a_m1 > 0 || throw(ArgumentError(
        "Terrarium root a parameter must be positive",
    ))
    config.terrarium_root_b_m1 > 0 || throw(ArgumentError(
        "Terrarium root b parameter must be positive",
    ))
    config.terrarium_soil_layers >= 2 ||
        throw(ArgumentError("terrarium_soil_layers must be at least 2"))
    config.terrarium_max_layer_thickness_m >= 0.05 ||
        throw(ArgumentError("terrarium_max_layer_thickness_m must be at least 0.05"))
    config.terrarium_timestep_seconds > 0 ||
        throw(ArgumentError("terrarium_timestep_seconds must be positive"))
    config.terrarium_precision in (:float32, :float64) ||
        throw(ArgumentError("terrarium_precision must be float32 or float64"))
    config.forcing.radiation in (
        :speedy_simplified,
        :rrtmgp_clear_sky,
        :rrtmgp_all_sky,
    ) || throw(ArgumentError(
        "radiation must be speedy_simplified, rrtmgp_clear_sky, or rrtmgp_all_sky",
    ))
    config.forcing.co2_ppm > 0 || throw(ArgumentError("co2_ppm must be positive"))
    config.forcing.aerosol_optical_depth_550nm >= 0 ||
        throw(ArgumentError("aerosol optical depth must be non-negative"))
    config.forcing.aerosol_species == "sulfate" ||
        throw(ArgumentError("the current prescribed-AOD adapter supports aerosol_species=sulfate"))
    rrtmgp_active = config.forcing.radiation in (
        :rrtmgp_clear_sky,
        :rrtmgp_all_sky,
    )
    config.carbon.mode in (:off, :tracer_only, :prescribed, :emissions_driven) || throw(ArgumentError(
        "carbon mode must be off, tracer_only, prescribed, or emissions_driven",
    ))
    isfinite(config.carbon.emissions_pgc_per_year) &&
        config.carbon.emissions_pgc_per_year >= 0 || throw(ArgumentError(
        "carbon emissions must be finite and nonnegative",
    ))
    config.carbon.mode == :emissions_driven ||
        iszero(config.carbon.emissions_pgc_per_year) || throw(ArgumentError(
        "nonzero carbon emissions require emissions_driven mode",
    ))
    config.carbon.atmospheric_co2_ppm > 0 || throw(ArgumentError(
        "carbon atmospheric CO2 must be positive",
    ))
    config.carbon.ocean_equilibrium_co2_ppm > 0 || throw(ArgumentError(
        "carbon ocean-equilibrium CO2 must be positive",
    ))
    config.carbon.alkalinity_at_salinity_35_umol_kg > 0 || throw(
        ArgumentError("carbon alkalinity must be positive"),
    )
    config.carbon.chemistry_salinity_floor > 0 || throw(ArgumentError(
        "carbon chemistry salinity floor must be positive",
    ))
    if config.carbon.mode == :off
        config.carbon == CarbonConfig() || throw(ArgumentError(
            "nondefault carbon settings require an active carbon mode",
        ))
    else
        config.carbon.mode != :tracer_only || config.device == :cpu || throw(ArgumentError(
            "carbon mode=tracer_only is CPU-only in Stage 0a",
        ))
        config.ocean_model == :oceananigans || throw(ArgumentError(
            "active carbon modes require ocean_model=oceananigans",
        ))
        rrtmgp_active || throw(ArgumentError(
            "active carbon modes require RRTMGP radiation",
        ))
        config.forcing.co2_ppm == config.carbon.atmospheric_co2_ppm || throw(
            ArgumentError(
                "forcing CO2 must equal the carbon controller CO2",
            ),
        )
        config.ocean_river_mouth_mixing in (
            :localized_estuary_v3,
            :localized_estuary_v4,
            :localized_estuary_v5,
        ) && throw(ArgumentError(
            "active carbon modes do not yet support salinity-only " *
            "localized-estuary mixing",
        ))
    end
    if !rrtmgp_active && config.forcing.co2_ppm != 420
        throw(ArgumentError(
            "CO2 perturbations require radiation=rrtmgp_clear_sky or rrtmgp_all_sky; " *
            "SpeedyWeather's simplified radiation does not consume co2_ppm",
        ))
    end
    for (name, value) in (("ch4_ppb", config.forcing.ch4_ppb), ("n2o_ppb", config.forcing.n2o_ppb))
        isnothing(value) && continue
        isfinite(value) && value > 0 ||
            throw(ArgumentError("$name must be finite and positive"))
        rrtmgp_active || throw(ArgumentError(
            "$name requires radiation=rrtmgp_clear_sky or rrtmgp_all_sky; " *
            "SpeedyWeather's simplified radiation does not consume it",
        ))
    end
    _validate_well_mixed_gas_options(config, rrtmgp_active, check_input_files)
    _validate_prescribed_ozone_options(config, rrtmgp_active, check_input_files)
    _validate_upper_radiative_cap_options(config, rrtmgp_active, check_input_files)
    _validate_cmip_aerosol_options(config, rrtmgp_active, check_input_files)
    if !rrtmgp_active && config.forcing.aerosol_optical_depth_550nm > 0
        throw(ArgumentError(
            "prescribed aerosol AOD requires radiation=rrtmgp_clear_sky or rrtmgp_all_sky",
        ))
    end
    config.forcing.radiation_every_n_steps > 0 ||
        throw(ArgumentError("radiation_every_n_steps must be positive"))
    if config.forcing.solar_distance_correction && !rrtmgp_active
        throw(ArgumentError("solar_distance_correction requires RRTMGP radiation"))
    end
    isfinite(config.forcing.solar_constant_w_m2) && config.forcing.solar_constant_w_m2 > 0 ||
        throw(ArgumentError("forcing.solar_constant_w_m2 must be positive and finite"))
    _validate_solar_constant_entry(config.forcing)
    if config.scored_outputs && !rrtmgp_active
        throw(ArgumentError("scored_outputs requires RRTMGP radiation for the top-of-atmosphere file"))
    end
    config.forcing.cloud_scheme in (
        :none,
        :diagnostic,
        :prognostic_condensate,
    ) || throw(ArgumentError(
        "cloud_scheme must be none, diagnostic, or prognostic_condensate",
    ))
    0 <= config.forcing.cloud_humidity_search_min_sigma <= 1 ||
        throw(ArgumentError("cloud humidity-search minimum sigma must be within [0, 1]"))
    if config.forcing.cloud_scheme == :none &&
       config.forcing.cloud_humidity_search_min_sigma != 0
        throw(ArgumentError(
            "cloud_humidity_search_min_sigma is active only with " *
            "an all-sky cloud scheme",
        ))
    end
    0 <= config.forcing.cloud_relative_humidity_min < 1 &&
        Float32(config.forcing.cloud_relative_humidity_min) < 1 ||
        throw(ArgumentError("cloud_relative_humidity_min must remain within [0, 1) in Float32"))
    if config.forcing.cloud_scheme == :none &&
       config.forcing.cloud_relative_humidity_min != 0.3
        throw(ArgumentError(
            "cloud_relative_humidity_min is active only with an all-sky cloud scheme",
        ))
    end
    config.forcing.cloud_liquid_water_path_gm2 >= 0 ||
        throw(ArgumentError("cloud liquid water path must be non-negative"))
    config.forcing.cloud_ice_water_path_gm2 >= 0 ||
        throw(ArgumentError("cloud ice water path must be non-negative"))
    0 <= config.forcing.cloud_condensate_retention_fraction <= 1 ||
        throw(ArgumentError(
            "cloud condensate retention fraction must be within [0, 1]",
        ))
    config.forcing.cloud_condensate_residence_time_hours > 0 ||
        throw(ArgumentError(
            "cloud condensate residence time must be positive",
        ))
    if config.forcing.cloud_scheme == :prognostic_condensate
        config.forcing.cloud_condensate_retention_fraction > 0 ||
            throw(ArgumentError(
                "prognostic_condensate requires a positive condensate retention fraction",
            ))
    elseif config.forcing.cloud_condensate_retention_fraction != 0
        throw(ArgumentError(
            "cloud_condensate_retention_fraction is active only with " *
            "cloud_scheme=prognostic_condensate",
        ))
    elseif config.forcing.cloud_condensate_residence_time_hours != 6
        throw(ArgumentError(
            "cloud_condensate_residence_time_hours is active only with " *
            "cloud_scheme=prognostic_condensate",
        ))
    end
    if config.forcing.cloud_scheme != :none && config.forcing.radiation != :rrtmgp_all_sky
        throw(ArgumentError("all-sky cloud schemes require radiation=rrtmgp_all_sky"))
    end
    if config.ocean_grid == :latitude_longitude_1degree && config.ocean_model != :oceananigans
        throw(ArgumentError("ocean_grid=latitude_longitude_1degree requires ocean_model=oceananigans"))
    end
    if config.ocean_grid == :tripolar_1degree && config.ocean_model != :oceananigans
        throw(ArgumentError("ocean_grid=tripolar_1degree requires ocean_model=oceananigans"))
    end
    if config.ocean_dynamics && config.ocean_model != :oceananigans
        throw(ArgumentError("ocean_dynamics=true requires ocean_model=oceananigans"))
    end
    if config.sea_ice_dynamics && !config.ocean_dynamics
        throw(ArgumentError("sea_ice_dynamics=true requires ocean_dynamics=true"))
    end
    config.sea_ice_momentum_substeps >= 1 || throw(ArgumentError(
        "sea_ice_momentum_substeps must be positive",
    ))
    h0 = config.sea_ice_lead_closing_thickness_m
    iszero(h0) || (isfinite(h0) && SEA_ICE_LEAD_CLOSING_RANGE_M[1] <= h0 <= SEA_ICE_LEAD_CLOSING_RANGE_M[2]) ||
        throw(ArgumentError(
            "sea_ice_lead_closing_thickness_m must be 0 or between $(SEA_ICE_LEAD_CLOSING_RANGE_M[1]) and " *
            "$(SEA_ICE_LEAD_CLOSING_RANGE_M[2]) m",
        ))
    h0_south = config.sea_ice_lead_closing_thickness_south_m
    if !isnothing(h0_south)
        iszero(h0_south) || (isfinite(h0_south) &&
            SEA_ICE_LEAD_CLOSING_RANGE_M[1] <= h0_south <= SEA_ICE_LEAD_CLOSING_RANGE_M[2]) ||
            throw(ArgumentError(
                "sea_ice_lead_closing_thickness_south_m must be 0 or between $(SEA_ICE_LEAD_CLOSING_RANGE_M[1]) " *
                "and $(SEA_ICE_LEAD_CLOSING_RANGE_M[2]) m",
            ))
        h0 != h0_south || throw(ArgumentError(
            "sea_ice_lead_closing_thickness_south_m equal to sea_ice_lead_closing_thickness_m is the global rule; " *
            "leave it unset",
        ))
    end
    !config.sea_ice_branch_observer || (config.ocean_model == :oceananigans && config.sea_ice_dynamics) ||
        throw(ArgumentError(
            "sea_ice_branch_observer requires ocean_model=oceananigans and sea_ice_dynamics=true, because it " *
            "observes the conservative sea-ice Runge-Kutta stage",
        ))
    config.sea_ice_pressure_formulation in (
        :replacement_pressure,
        :ice_strength,
    ) || throw(ArgumentError(
        "sea_ice_pressure_formulation must be replacement_pressure or " *
        "ice_strength",
    ))
    config.sea_ice_immersed_boundary_drag_coefficient >= 0 || throw(
        ArgumentError(
            "sea_ice_immersed_boundary_drag_coefficient must be non-negative",
        ),
    )
    return config
end

"""Check the prescribed CMIP aerosol options; with input checks, every given file is read and checked."""
function _validate_cmip_aerosol_options(config, rrtmgp_active, check_input_files)
    f = config.forcing
    f.aerosol_scheme in (:none, :cmip_prescribed) ||
        throw(ArgumentError("aerosol_scheme must be none or cmip_prescribed"))
    if f.aerosol_scheme == :none
        isempty(f.aerosol_cmip_background_path) && isempty(f.aerosol_cmip_plumes_path) && f.aerosol_cmip_year == 0 &&
            isempty(f.aerosol_cmip_stratospheric_path) ||
            throw(ArgumentError("aerosol_cmip_* settings require aerosol_scheme = cmip_prescribed"))
        return nothing
    end
    rrtmgp_active || throw(ArgumentError("aerosol_scheme = cmip_prescribed requires RRTMGP radiation"))
    f.aerosol_optical_depth_550nm == 0 ||
        throw(ArgumentError("aerosol_scheme = cmip_prescribed replaces aerosol_optical_depth_550nm; leave it at zero"))
    !isempty(f.aerosol_cmip_background_path) && !isempty(f.aerosol_cmip_plumes_path) ||
        throw(ArgumentError("aerosol_scheme = cmip_prescribed needs both aerosol_cmip_background_path and _plumes_path"))
    # MACv2-SP-1-0 (the CMIP6 historical file) has year weights for 1850-2016 only; the reader also checks the file.
    f.aerosol_cmip_year == 0 || 1850 <= f.aerosol_cmip_year <= 2016 ||
        throw(ArgumentError("aerosol_cmip_year must be 0 or within the MACv2-SP-1-0 years 1850-2016"))
    if f.aerosol_cmip_year == 0
        # Model-date mode: the whole run must lie inside the MACv2-SP years (Paul 14:5x).
        stop = config.start_date + Dates.Millisecond(round(Int64, config.duration_days * 86_400_000))
        1850 <= Dates.year(config.start_date) && Dates.year(stop) <= 2016 || throw(ArgumentError(
            "aerosol_scheme = cmip_prescribed with the model date needs the run $(config.start_date) to $stop " *
            "inside the MACv2-SP-1-0 years 1850-2016; set aerosol_cmip_year to hold a year"))
    end
    isempty(f.aerosol_cmip_stratospheric_path) || f.aerosol_cmip_year == 0 || throw(ArgumentError(
        "aerosol_cmip_stratospheric_path follows the model date; it cannot be combined with aerosol_cmip_year"))
    if check_input_files && !isempty(f.aerosol_cmip_stratospheric_path)
        # The whole run must lie between the file's first and last monthly midpoints.
        st = StratosphericAerosol(f.aerosol_cmip_stratospheric_path)
        stop = config.start_date + Dates.Millisecond(round(Int64, config.duration_days * 86_400_000))
        st.month_mid[1] <= config.start_date && stop <= st.month_mid[end] || throw(ArgumentError(
            "the run $(config.start_date) to $stop is outside the stratospheric aerosol months " *
            "($(st.month_mid[1]) to $(st.month_mid[end]))"))
    end
    if check_input_files
        last = MACv2SPParameters(f.aerosol_cmip_plumes_path).last_year
        year = f.aerosol_cmip_year > 0 ? f.aerosol_cmip_year :
            Dates.year(config.start_date + Dates.Millisecond(round(Int64, config.duration_days * 86_400_000)))
        year <= last || throw(ArgumentError("the MACv2-SP file has year weights only to $last, not $year"))
    end
    check_input_files || return nothing
    MACv2Background(f.aerosol_cmip_background_path)
    MACv2SPParameters(f.aerosol_cmip_plumes_path)
    return nothing
end

"""Check the prescribed-ozone options; with input checks, the file and the run's time span or fixed year."""
function _validate_prescribed_ozone_options(config, rrtmgp_active, check_input_files)
    path = config.forcing.ozone_path
    fixed_year = config.forcing.ozone_fixed_year
    if isempty(path)
        fixed_year == 0 || throw(ArgumentError("ozone_fixed_year requires ozone_path"))
        return nothing
    end
    rrtmgp_active || throw(ArgumentError("ozone_path requires radiation=rrtmgp_clear_sky or rrtmgp_all_sky"))
    fixed_year >= 0 || throw(ArgumentError("ozone_fixed_year must be zero or a positive year"))
    check_input_files || return nothing
    stop = config.start_date + Dates.Millisecond(round(Int64, config.duration_days * 86_400_000))
    _validate_ozone_time(PrescribedOzoneData(path), fixed_year, config.start_date, stop)
    return nothing
end

"""Check the time-varying well-mixed gas options; with input checks, the file and the run's time span."""
function _validate_well_mixed_gas_options(config, rrtmgp_active, check_input_files)
    path = config.forcing.well_mixed_gas_path
    fixed_year = config.forcing.well_mixed_gas_fixed_year
    if isempty(path)
        fixed_year == 0 || throw(ArgumentError("well_mixed_gas_fixed_year requires well_mixed_gas_path"))
        return nothing
    end
    rrtmgp_active || throw(ArgumentError(
        "well_mixed_gas_path requires radiation=rrtmgp_clear_sky or rrtmgp_all_sky"))
    config.carbon.mode == :off || throw(ArgumentError(
        "well_mixed_gas_path cannot be combined with an active carbon mode, which also sets CO2"))
    isnothing(config.forcing.ch4_ppb) && isnothing(config.forcing.n2o_ppb) || throw(ArgumentError(
        "well_mixed_gas_path replaces ch4_ppb and n2o_ppb; leave them unset"))
    fixed_year >= 0 || throw(ArgumentError("well_mixed_gas_fixed_year must be zero or a positive year"))
    check_input_files || return nothing
    schedule = WellMixedGasSchedule(path; fixed_year)
    fixed_year == 0 || return nothing
    lower, upper = _well_mixed_gas_span(schedule)
    stop = config.start_date + Dates.Millisecond(round(Int64, config.duration_days * 86_400_000))
    lower <= _decimal_year(config.start_date) && _decimal_year(stop) <= upper || throw(ArgumentError(
        "the run $(config.start_date) to $stop leaves the well-mixed gas schedule span $lower-$upper " *
        "(annual means are placed at mid-year and are not extrapolated)"))
    return nothing
end
