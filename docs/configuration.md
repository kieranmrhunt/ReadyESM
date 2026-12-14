# Configuration

This page lists the main entries of the standard configuration file, `config/production.yml`.

Edit the existing entries in the YAML file. Forcing options sit under
`forcing:`.

| Option | Standard value | Meaning |
| --- | --- | --- |
| `device` | `gpu` | Use `gpu` or `cpu`. |
| `truncation`, `nlayers` | `63`, `27` | Atmospheric horizontal truncation and vertical levels. `config/production_t31.yml` keeps the T31 setup. |
| `duration_days`, `analysis_start_day` | `730`, `365` | Run length and a recorded analysis-start day. The current runner saves `analysis_start_day` in the metadata. It does not use it to choose which days to average. It must be less than `duration_days`. |
| `atmosphere_hyperdiffusion_hours` | `4` | Time over which the model smooths small-scale noise in wind, temperature and humidity. A longer time gives weaker smoothing. |
| `atmosphere_divergence_hyperdiffusion_hours` | `4` | Time over which the model smooths the divergent part of the wind. v0.1.16 used 1 hour. A restart from a saved state with a different value stops with an error. |
| `atmosphere_vertical_advection` | `centered_full_temperature` | Transport full temperature vertically. Select `speedyweather_0_21_1_centered` for the older advection behaviour in a new run. Checkpoints from earlier releases cannot be restarted directly in v0.1.17. |
| `atmosphere_vertical_diffusion` | `holtslag_boville_k_profile_v1` | Mix momentum vertically in the atmospheric boundary layer. Requires Oceananigans and Terrarium. |
| `atmosphere_pbl_diffusivity_scale` | `1.0` | Multiply the boundary-layer mixing coefficient by a value greater than 0 and at most 1. |
| `atmosphere_pbl_mix_heat`, `atmosphere_pbl_mix_humidity`, `atmosphere_pbl_mix_momentum` | `false`, `false`, `true` | Select the fields mixed by the boundary-layer scheme. |
| `atmosphere_dissipative_heating` | `kinetic_energy_v1` | Return diagnosed wind-energy losses from drag, mixing and numerical smoothing as heat. The generic experiment default is `off`. |
| `atmosphere_convection` | `betts_miller_sigma_rh_v1` | Betts–Miller with a vertical humidity profile. Use `betts_miller_constant_rh` for the previous scheme. |
| `atmosphere_convection_upper_relative_humidity`, `atmosphere_convection_lower_relative_humidity` | `0.6`, `0.7` | Reference relative humidity above and below the transition. |
| `atmosphere_convection_transition_top_sigma`, `atmosphere_convection_transition_bottom_sigma` | `0.3`, `0.7` | Bounds of the linear transition in pressure fraction. |
| `atmosphere_convection_timescale_seconds` | `7200` | Betts–Miller adjustment time. |
| `atmosphere_saturation_law` | `mixed_phase` | Use the mixed liquid/ice saturation law. |
| `atmosphere_large_scale_condensation_time_scale_seconds` | `2700` | Time over which large-scale condensation removes humidity above its threshold. It is 6 time steps at T63. Unset uses 3 time steps at every grid, which is also 2700 s at T31. The T31 profile leaves it unset. |
| `sea_ice_dynamics` | `true` | Set to `false` to disable ice motion. |
| `sea_ice_lead_closing_thickness_m` | `0.5` | New ice closes open-water leads at an effective 0.5 m thickness in the standard setup. Values from 0.05 to 2 m are available. |
| `sea_ice_lead_closing_thickness_south_m` | unset | Optionally give the Southern Hemisphere a different lead-closing thickness. Unset applies 0.5 m globally. A value of 0 selects the older consolidation rule in the south. The two explicit values must differ. |
| `sea_ice_branch_observer` | `false` | Opt in to a read-only record of each sea-ice thermodynamic step. It does not change the model. `scripts/run_dynamic_esm.jl` writes the record to `sea_ice_branch_observer_v1/` in the output folder. |
| `atmosphere_moist_mass_coupling` | `false` | Let water-vapour sources change the air mass. Evaporation adds air and precipitation removes it, and the global mean surface pressure follows. Use it only with Betts–Miller convection, net-column large-scale precipitation and RRTMGP radiation. |
| `terrarium_runoff_enthalpy` | `false` | Route the heat carried by land runoff to the ocean. See the [runoff guide](bs08-runoff-enthalpy.md). |
| `terrarium_unsat_conductivity` | `van_genuchten_released` | Keep the established soil-water conductivity law, or opt in to the standard van Genuchten–Mualem law with `van_genuchten_mualem`. |
| `terrarium_surface_albedo` | `era5_spectral` | Use the packaged monthly land brightness from ERA5 for coupled runs. The generic experiment default is `constant`. See [seasonal albedo](seasonal-albedo.md). |
| `terrarium_vegetation_cycle` | `cover_lai` | Prescribe monthly ERA5 vegetation cover and leaf area index. Requires ERA5 Terrarium initialization and `era5_prescribed_vegetation`. The generic experiment default is `off`. See [seasonal vegetation](seasonal-vegetation.md). |
| `scored_outputs` | `true` | Write the four files that the release scores read. Compatible checkpoints include the scored accumulators. The [monthly runner](running.md#run-and-output) seals calendar months with checkpoint pairs. Requires RRTMGP. |
| `forcing.co2_ppm` | `420.0` | Constant CO₂ fallback when no gas file is set. The production gas file overrides this value. |
| `forcing.ch4_ppb`, `forcing.n2o_ppb` | not set | Constant CH₄ and N₂O fallbacks when no gas file is set. The production gas file supplies both. Keep forcing inputs unchanged on restart. |
| `forcing.solar_distance_correction` | `true` | Vary incoming sunlight with seasonal Earth–Sun distance. Requires RRTMGP. See the [solar guide](solar-forcing.md). |
| `forcing.solar_constant_w_m2` | `1360.7470703125` | CMIP6 piControl solar constant in W m⁻². Seasonal Earth–Sun distance still varies it. |
| `forcing.well_mixed_gas_path` | `data/forcing_1993/wmghg_cmip6_ssp245_1850-2100.nc` | Annual CO₂, CH₄, N₂O and halocarbon file packaged for this production run. It overrides constant gas settings and cannot be combined with active carbon mode. See [file forcing](file-forcing.md). |
| `forcing.well_mixed_gas_fixed_year` | `1993` | Hold the packaged gas file at its 1993 values. Set `0` in a transient run to follow the model date. Requires `well_mixed_gas_path`. |
| `forcing.ozone_path` | `data/forcing_1993/o3_cmip6_historical_199201-199512.nc` | Packaged monthly zonal ozone for the 1993–1994 production run. It replaces the analytic ozone profile. See [file forcing](file-forcing.md). |
| `forcing.ozone_fixed_year` | `0` | Follow the model date through the packaged historical ozone months. A nonzero value repeats the twelve months of that year. Requires `ozone_path`. |
| `forcing.upper_radiative_cap_path` | `data/upper_radiative_cap/era5_1993_sampled_monthly_upper_cap.csv` | Apply the sampled monthly upper-atmosphere temperature cap for radiation. See the [cap input record](../data/upper_radiative_cap/README.md). |
| `forcing.aerosol_scheme` | `cmip_prescribed` | Use the prepared MACv2 background, MACv2-SP plume and UOEXETER stratospheric inputs. See [input-data setup](running.md#prescribed-aerosols). |
| `forcing.aerosol_optical_depth_550nm` | `0.0` | Leave at zero with `cmip_prescribed`. The separate scalar sulfate setting is incompatible with that scheme. |
| `forcing.radiation_every_n_steps` | `4` | Number of atmosphere steps between radiation calculations. |

**Land brightness:** the fix that makes the radiation use the monthly values
passes its tests. In one July month it warmed the middle atmosphere at 30 to
60 degrees north and changed how much sunlight the planet absorbs. A 90-day
combined test is complete on a development copy of the code. Its effects on
the energy balance and on the upper air still need work. See the
[seasonal albedo guide](seasonal-albedo.md).

The standard setup uses the packaged gas file held at 1993 values, monthly
historical ozone, the sampled monthly upper-radiative cap and prescribed
aerosols. The [file forcing guide](file-forcing.md) describes the gas
and ozone formats, their time coverage and what a restart checks. The cap input is
[documented separately](../data/upper_radiative_cap/README.md). To use constant
gases and analytic ozone, clear both file paths in a separate configuration.
Optional [carbon exchange and emissions](carbon.md) requires a configuration
without the gas file. For constant CH₄/N₂O restart settings, see the
[trace-gas notes](validation-runoff-trace-gases.md#scope).
Land vegetation is prescribed. Optional [CPU multi-plume convection](finite-convection.md)
has separate configuration instructions.

For the optional moist-mass coupling, or to restore the v0.1.14 vertical
diffusion settings, use all five entries below. Heat and humidity mixing
are inactive with this operator. Keep the original settings on restart.

```yaml
atmosphere_vertical_diffusion: speedyweather_0_21_1_zero_operator_control
atmosphere_pbl_diffusivity_scale: 1.0
atmosphere_pbl_mix_heat: true
atmosphere_pbl_mix_humidity: true
atmosphere_pbl_mix_momentum: false
```

See [setup and tests](running.md), [known limitations](../NOTES.md) and
[version history](../HISTORY.md).
