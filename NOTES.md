# Notes

## Current model

- SpeedyWeather 0.21.1, T63/L27, ERA5 initial atmosphere.
- Production removes the extra `l = lmax + 1` row from the ERA5 spectral
  launch before the first grid transform. The generic option remains off.
- Full-temperature vertical advection, ported from SpeedyWeather PR #1286.
- K-profile boundary-layer momentum mixing at scale 1. Heat and humidity
  mixing are off in production.
- The v0.1.19 production profile returns diagnosed atmospheric wind-energy
  losses as heat, uses monthly ERA5 values for how much sunlight land
  reflects, and prescribes seasonal vegetation cover and leaf area. A 90-day
  test of the three changes
  together, from one start, is complete. A separate six-month continuous
  pair also found less cold error about 5.5 km above sea level between
  30 and 60°N, but the v0.1.19 air was still 0.83°C too cold there in June
  against ERA5. The
  frozen six-pair release rule rejected v0.1.19 because the top-of-atmosphere
  energy imbalance grew and January Antarctic sea ice moved away from daily
  observations. The upper air, which was already too warm in the 90-day
  test, became warmer. It is not yet known whether the six-month result
  repeats or whether energy stays in balance over many years. The land
  brightness input only approximates how snow reflects light of different
  colours. See [its provenance](data/era5_realistic_albedo_1993/README.md).
- Two-hour Betts–Miller convection with reference RH 0.6 above sigma 0.3,
  increasing to 0.7 at sigma 0.7, then constant below. Net-column rain diagnosis.
- Mixed liquid/ice saturation and net-column large-scale rain diagnosis:
  surface precipitation equals that scheme's net column water removal,
  while transport, filtering and coupling remain in separate ledgers. The
  inherited moist-adiabat and condensation derivative approximations remain.
  A fully phase-consistent thermodynamic closure is future work.
- RRTMGP all-sky radiation with diagnostic clouds. The production cloud
  humidity threshold and liquid/ice paths are set in `config/production.yml`.
  The current production profile holds the packaged CMIP6
  greenhouse-gas file at 1993 values, follows monthly historical ozone and
  applies a sampled monthly upper-atmosphere radiative cap. The constant
  420 ppm CO₂ value remains an inactive fallback while file forcing is set.
  Production also uses prescribed MACv2 background, MACv2-SP plume and
  UOEXETER stratospheric aerosols, with separate scalar sulfate AOD zero.
  Its solar constant is 1360.7 W m⁻² from the CMIP6 piControl input.
- Oceananigans on a 360 x 180 x 60 tripolar grid. v0.1.10 initializes
  ocean fields halfway between the December 1992 and January 1993 ECCO V4r4
  monthly means. Sea ice uses the January state.
  Main now separates the surface-height and grid-scale updates to fix stale
  neighbouring reads. See the [ordering tests](docs/validation-ocean-grid-ordering.md).
- ClimaSeaIce dynamics and thermodynamics. Ice and snow volume are advected
  directly and conservatively. Velocity and tracer halos are refreshed first.
  Production uses a 0.5 m effective thickness when new ice closes leads.
- Terrarium 0.1.6 `LandModel` with 16 soil layers and prescribed vegetation.
  Land state and water accounting use Float64. Atmosphere and ocean use Float32.
  Its new snow component is disabled for the current compatibility baseline,
  so snowfall follows the previously qualified liquid-input treatment.
- Terrarium runoff is accumulated at every native land step and transferred
  to unique physical ocean cells. Pending water and the held discharge are
  included in checkpoints.

ReadyESM carries small patches to Terrarium, SpeedyTransforms and ClimaSeaIce.
Their source and licences are included under `vendor/`.
The Oceananigans grid-ordering override is in `src/ordered_ocean_grid.jl`.

## Main known limitations

- The T63 production setup has regional losses relative to T31 in four
  six-month runs (March–June 1993, against ERA5 climatology). Northern
  midlatitude column water vapour error increases by 26%. Reflected sunlight
  error increases by 6% to 15% in all four extratropical bands. Tropical
  wind error at 200 hPa increases by 12%. At T63 the large-scale rain
  scheme removes about 20% more water than at T31. Lowering the liquid
  cloud water path to 67.5 g/m² reduced the tropical brightening at T63
  and darkened the midlatitudes. Several settings changed between T31
  and T63, so this comparison cannot isolate the effect of resolution.
- The T63 profile fixes the large-scale condensation time scale at 2700 s,
  the same time as at T31. In four paired members this setting removed 23%
  (north) and 45% (south) of the midlatitude column water loss. Global net
  downward radiation is now 0.23 W/m² more negative than at T31, against
  0.76 W/m² without the setting. The tropical reflected sunlight check
  passed by 0.34 W/m², which is still inside its noise margin of 0.37 W/m².
  Compared with the 1,350 s T63 runs, tropical column water error rose by
  0.22 kg/m². The large-scale share of moisture removal also rose, so
  the [condensation experiment](docs/validation-v0.1.24.md#what-the-condensation-experiment-showed)
  missed one of its criteria for improvement.
- In four paired January 1993 starts, correcting the timing of downward
  radiation in the surface temperature solve cooled the northern polar
  atmosphere at 500 hPa in every pair. The March–June mean change was
  −0.41 K, with the largest cooling in March (−0.90 K). The regional
  mean squared error against ERA5 increased by 1.81 K². These runs
  isolate the timing change from v0.1.22 with local boundary-layer heat
  mixing off. The cause of the cooling and its persistence in other
  years remain open.
- Over sea ice, the atmosphere uses SpeedyWeather's bulk surface drag while
  the ice receives a separate stress from the coupler. In a related six-month
  experiment, the stress received by high-concentration ice was about one
  third of the bulk stress slowing the air. The two components therefore do
  not exchange equal and opposite surface momentum in the selected setup.
  Which drag is more realistic has not been established (O-089).
- All four v0.1.23 comparison pairs start on 1 January 1993. The mean
  northern polar temperature error at 500 hPa, measured as root mean
  square error, rose from 2.23 K to 2.60 K. In the unperturbed pair,
  the nine-field ratio and southern polar wind error at 200 hPa exceeded
  the limits for review. The day-31 sea-ice area error also required
  review. See the [v0.1.23 validation record](docs/validation-v0.1.23.md).
  No July start was tested for this release.
- One January–June run of v0.1.22 has an overall error ratio of 1.106 across
  eight fields on the audited five-run mask. The ratio for v0.1.21 on the
  same mask is 1.179. The typical CMIP6 model scores 1.043. The northern
  midlatitude 500-hPa temperature ratio improves from 1.56 to 1.36. It does
  not meet the target of 1.10 or less. Nine 850-hPa cells leave the earlier
  common mask.
  Historical scores were recalculated. January–June net top-of-atmosphere
  bias is +1.005 W m⁻² and June alone +4.895 W m⁻² against ERA5. Day-31
  sea-ice area is 0.802 million km² below the pinned 31 January NSIDC
  daily area. The model sample is the following 00 UTC endpoint. The
  January–February native restart passed exact physical and 13-NetCDF audit
  with an exception for a count of aerosol writes kept separately by each
  process. None of these one-start checks establishes repeatability,
  equilibrium or long-term climate skill. See
  the [v0.1.22 validation record](docs/validation-v0.1.22.md).
- v0.1.21 meets its declared six-month radiation target but its eight-field
  Part C error ratio is 1.1788, 0.0185 worse than v0.1.20 on a common mask.
  Northern midlatitude 500-hPa air is too cold. The winter model top is
  roughly 20–35 K too cold. The January–February calendar restart is
  qualified with a process-local aerosol-write counter exception, not for
  arbitrary dates or multi-year runs. One observed start and four scored
  months do not establish repeatability, equilibrium or long-term climate
  skill. The [v0.1.21 validation record](docs/validation-v0.1.21.md) gives
  the source pins, score, radiation readout and restart audit.
- v0.1.20 has one scored January–June 1993 run from an observed starting
  state. Its eight-field error ratio improves on v0.1.19, but Southern
  midlatitude 500-hPa temperature and subtropical 850-hPa wind worsen.
  The comparison uses only locations with valid data for every model, which
  can make every model look slightly better. A paired January and July
  month test asked for more pairs before a decision. They were not run for
  this release. A one-step CPU-versus-GPU check found a larger difference
  than allowed in one land field. Long-term climate behaviour is not yet
  established. The clear-sky outgoing-longwave gap at the January start
  remains open. The proposed upper-atmosphere correction is a separate
  development experiment. The [v0.1.20 validation record](docs/validation-v0.1.20.md)
  gives the score, provenance and restart limits.
- v0.1.15 improves January/July climate scores and low-level
  winds, but increases monthly global ice-area bias by 0.19 and 0.33 million
  km². Two January members exceed the day-31 ice-area change allowance.
  Local ice accumulation remains, with mixed changes in July maxima.
  v0.1.19 includes a heat-return option. Its separate contribution to the
  energy imbalance and drift remains unresolved.
  See the [comparison](docs/validation-v0.1.15.md).

- v0.1.14 improves the initialized January/July climate scores and SST, but
  strengthens low-level winds. Tropical January SST becomes slightly too cold.
  July ice thickness increases locally near 72.4°S, 170.5°E, with daily peaks
  of 5.7–6.0 m area-equivalent thickness across three runs. Global ice area
  and volume decrease. See the [release comparison](docs/validation-v0.1.14.md).
- Earlier versions intermittently failed with GPU illegal access during
  sea-ice stepping. v0.1.6 and the v0.1.7 convection branch subsequently passed
  through day120 with native Float64 land and exact restored
  states. The GPU and driver also changed between failed and successful
  attempts. The cause of those illegal-access failures remains unresolved.
  See the [v0.1.5 record](docs/validation-v0.1.5.md) and
  [v0.1.7 record](docs/validation-v0.1.7.md).
- Initial ice-surface/radiation reconciliation can give excessively cold
  surface temperatures. Production keeps the qualified startup while a new
  solver and its later ice-interface non-convergence are investigated.
- The pre-fix v0.1.8 D experiment reaches day390, with +3.49 W/m² all-sky net
  TOA uptake over days360–384 versus +8.75 for the matched liquid/upstream control.
  D is also 1.36 K cooler and has 4.07 kg/m² less column water in that window.
  Temperature/water gaps grow between day 120 and day 384, though not
  monotonically. Ocean heat uptake remains 9.25 W/m² per global area,
  exceeding TOA uptake by 5.76 W/m² (control: 3.72). The 5.76 W/m² gap remains
  unexplained. A component-storage ledger is needed. These are transient
  single trajectories without equilibrium or calibration. Zero clear-sky
  flux is no independent equilibrium target.
- The analytic ozone profile has no latitude/season dependence. A preliminary
  fixed-column comparison gives about 460 DU versus 245–378 DU in the sampled
  ERA5 columns. Its upper-tropospheric radiative effect needs validation.
  v0.1.10 keeps the analytic ozone profile.
- Long-run GPU trajectory spread is unmeasured. The long D run has one
  trajectory. Short full-grid repeats with the ordered ocean update match
  exactly.
- Clouds are diagnosed from humidity. A prognostic system would carry cloud
  liquid, ice and overlap.
- Arctic ice can still converge into coastal cells. Direct volume transport
  fixes a real conservation error, but the remaining hotspot needs a coupled
  qualification and probably better coastal/ice-thickness physics.
- The pinned NumericalEarth air–ice flux kernel uses zero surface ice velocity
  when calculating relative wind, despite the evolving ice dynamics. This
  approximation needs review, including consistent vector mapping on the
  tripolar grid. Its role in weak-wind solver failures remains unknown.
- One-degree river mouths can retain very fresh surface lenses. Broad enhanced
  mixing was too intrusive. Production keeps native mixing while a narrowly
  loading-scaled closure is tested.
- Double-precision land's maximum cumulative water residual is 2.97e-9 mm
  through D's day 390, with native-precision checkpoint restoration.
  Century-scale closure and old-checkpoint conversion remain unqualified.
- Atmospheric water accounting is separate. v0.1.9 removes a frozen launch
  row that was a major source: in one fresh matched pair the days 5–30 residual
  rate changes from +0.01560 to -0.00081 kg/m²/day. This is a 30-day result.
  The older v0.1.8 D run retains the imprint and grows by 5.43 kg/m² over days
  90–384. Net-column process rain closes the scheme's column removal.
  Transport, filtering and coupling remain separate open terms.
- Optional moist-mass coupling reduces dry-air drift in one January month.
  It retains a roughly 0.2 kg/m² launch offset. The enthalpy carried by
  the coupled water source is recorded but not yet applied to the energy
  equations. The option stays off by default pending longer coupled tests.
- Forcing is concentration/AOD driven. The current scope excludes carbon-cycle,
  SO2 and aerosol-emissions modules. RRTMGP receives the packaged 1993
  greenhouse-gas amounts in the standard setup. Fixed 420 ppm CO₂ is an
  inactive fallback while the gas file is selected.
  Terrarium carries a default 380 ppm ambient input, but it is physically
  dormant in production: no photosynthesis model is constructed and the
  prescribed evapotranspiration has no CO2 term. A shared driver and assertion
  are still required before CO2-responsive vegetation is enabled.

## Decisions retained from development

- Both convection and large-scale precipitation use net column water removal
  to diagnose surface precipitation. Large-scale precipitation's inherited
  latent-heating and derivative approximations remain unchanged.
- SpeedyWeather's zero-adjacent-transport vertical-diffusion control is used.
  The tested metric bulk-Richardson replacement worsened the 30-day climate.
- A strong sigma-dependent convection profile improved radiation and water
  drift but worsened temperature drift. Production rejects this profile.
- No polar sponge, global depth correction, arbitrary ice-thickness cap or
  broad river-mouth diffusivity is applied.
- Atmosphere and ocean initial conditions are inserted directly. The atmosphere
  then receives the spectral consistency cleanup above. A multi-day incremental
  launch remains future work.

The internal development labbook and rejected experiment matrix are intentionally
not shipped in this repository.
