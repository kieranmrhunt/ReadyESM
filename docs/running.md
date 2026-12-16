# Setup and tests

Run the commands below from the repository directory after installing the
dependencies listed in the [README](../README.md#run).

## Input data

The standard configuration starts on 1 January 1993. It uses ERA5 for the
atmosphere and land, and ECCO V4r4 for the ocean and sea ice.
The production profile also reads the packaged monthly vegetation
cycle under `data/era5_seasonal_land_cycle_1993/` and the realistic albedo
candidate under `data/era5_realistic_albedo_1993/`. Their expected SHA-256
values are pinned in `config/production.yml`. See the [albedo provenance](../data/era5_realistic_albedo_1993/README.md).

### ERA5

Configure your Copernicus Climate Data Store credentials, then run:

```bash
python scripts/download_era5_initial_state.py --include-stratosphere
```

This writes pressure-level, single-level and land data under
`data/era5_initial_state`. The stratospheric levels are required by the
27-level atmosphere.

### ECCO

Download the December 1992 monthly files from NASA PO.DAAC. The preparation
script requires these four files and a published `.sha512` file alongside
each one:

| Collection | File |
| --- | --- |
| `ECCO_L4_TEMP_SALINITY_05DEG_MONTHLY_V4R4` | `OCEAN_TEMPERATURE_SALINITY_mon_mean_1992-12_ECCO_V4r4_latlon_0p50deg.nc` |
| `ECCO_L4_OCEAN_VEL_05DEG_MONTHLY_V4R4` | `OCEAN_VELOCITY_mon_mean_1992-12_ECCO_V4r4_latlon_0p50deg.nc` |
| `ECCO_L4_SSH_05DEG_MONTHLY_V4R4` | `SEA_SURFACE_HEIGHT_mon_mean_1992-12_ECCO_V4r4_latlon_0p50deg.nc` |
| `ECCO_L4_SEA_ICE_CONC_THICKNESS_05DEG_MONTHLY_V4R4` | `SEA_ICE_CONC_THICKNESS_mon_mean_1992-12_ECCO_V4r4_latlon_0p50deg.nc` |

The [preparation script](../scripts/prepare_ecco_monthly_bundle.jl) records
the PO.DAAC source URLs. Replace `/path/to/ecco-december-raw` below with the
directory containing the downloaded files.

```bash
julia --project=. scripts/prepare_ecco_monthly_bundle.jl \
    /path/to/ecco-december-raw data/ecco_v4r4_1992_12 1992-12
python -I scripts/download_ecco_january_mirror.py \
    data/ecco_january_mirror_1993_01
python -I scripts/prepare_calendar_centred_ecco.py \
    data/ecco_v4r4_1992_12 data/ecco_january_mirror_1993_01 \
    data/ecco_calendar_centred_1993_01
julia --project=. scripts/prepare_centered_ecco_velocity.jl \
    data/ecco_calendar_centred_1993_01
```

The January downloader uses the public
[NumericalEarthArtifacts mirror](https://github.com/NumericalEarth/NumericalEarthArtifacts/releases/tag/data-v1).
The prepared ocean state is the midpoint of the December and January
monthly means. Sea ice uses the January state.

The velocity preparation command creates the two centered EVEL/NVEL caches
required before model construction. It checks their readback and exact hashes
against [the qualified 13-file manifest](../config/ecco_calendar_centred_1993_01.sha256).
The first model build creates the remaining temperature, salinity, and sea
surface height caches. The run script accepts only the exact 8-file raw,
10-file velocity-prepared, or 13-file complete input set before construction,
and requires all 13 files with matching hashes before stepping. A cache whose
bytes differ from the manifest stops the run. The old EVEL/NVEL inpainting
caches are not valid for the centered velocity reader.

### Prescribed aerosols

The production configuration uses natural-background MACv2 aerosol,
MACv2-SP anthropogenic plumes and UOEXETER stratospheric aerosol. Download
and prepare the three model inputs using the exact source filenames, SHA-256
hashes and commands in the [aerosol data guide](../data/README_aerosol.md).
The source repository contains the preparation scripts under
`scripts/aerosol/`. It does not distribute the raw or prepared input files.
The 730-day production config and the [six-month configuration](../config/production_six_month.yml) both use the December 1992–January
1995 UOEXETER v7 file. The six-month file starts on 1 January 1993, runs
for 181 days and uses the same physical settings as the production file.
It starts scoring at day zero. Set its output directory to a fresh scratch
path for each comparison. Prepare the v7 aerosol file before running either
setup. Both profiles use the packaged 1993 CMIP6 gas values, monthly
historical ozone and the sampled monthly upper-radiative cap. The cloud
settings are recorded in `config/production.yml`.

## Run and output

```bash
julia --project=. scripts/run_dynamic_esm.jl config/production.yml
```

The supplied configuration requests 730 days. It records
`analysis_start_day: 365` in the output metadata, but the current runner
does not use that setting to select an averaging period. For a shorter
run, copy the file and set `analysis_start_day` below `duration_days`.
Also set a separate `name` and `output_dir`.

The runner writes NetCDF diagnostics, checks the simulated fields, then plots
the results. The [configuration guide](configuration.md) lists common
switches. The complete standard settings are in
[`config/production.yml`](../config/production.yml).

With `scored_outputs: true` the runner also writes the four files that the
release scores read: `monthly.nc` (temperature at 200, 500 and 850 hPa,
column water, surface pressure and precipitation), `wind.nc` (wind at the
same levels), `toa_monthly.nc` (top-of-atmosphere radiation) and
`eddy_6hourly.nc` (six-hourly wind, temperature and sea-level pressure for
storm statistics). Each file holds means or samples over the whole run, from
`start_date` for `duration_days`. The run length must be a whole number of
six-hour periods, and the atmosphere timestep must divide one hour.

The T63 production profile takes a 450 s step (eight precipitation samples
per hour). The T31 profile takes a 900 s step (four per hour). When scoring
a run, check that `flux_samples * timestep_seconds` in `monthly.nc` equals
the averaging period, `duration_seconds`. Both profiles sample atmospheric
state, winds and radiation hourly and the eddy fields every six hours.

Scored callback state is included in compatible checkpoints, but the
ordinary runner does not write a checkpoint during the run.

The experimental [monthly runner](../scripts/run_dynamic_esm_monthly.jl)
also seals each complete calendar month, including cloud profiles, and pairs
it with a checkpoint. Keep the source checkout clean by putting a copy of the
production config and the output on scratch. The output directory must not
already exist:

```bash
RUN_ROOT="/work/scratch-nopw2/$USER/readiesm_runs"
mkdir -p "$RUN_ROOT"
sed "s|^output_dir: .*|output_dir: $RUN_ROOT/v021_monthly_fresh|" \
  config/production.yml > "$RUN_ROOT/production_monthly_fresh.yml"
READYESM_EXPECTED_MODEL_SOURCE="$(git rev-parse HEAD)" \
  julia --project=. scripts/run_dynamic_esm_monthly.jl \
  "$RUN_ROOT/production_monthly_fresh.yml" fresh
```

To resume, keep the same source, start date, run length, timestep and
calendar-month window list, and choose another fresh output directory. The
month observer requires an exact match for its full window list, including
months after the checkpoint. Pass a committed month checkpoint directory from
the old run. The runner verifies the checkpoint and copies only the
completed months that its receipt lists. Later output remains untouched:

```bash
RUN_ROOT="/work/scratch-nopw2/$USER/readiesm_runs"
sed "s|^output_dir: .*|output_dir: $RUN_ROOT/v021_monthly_resume|" \
  config/production.yml > "$RUN_ROOT/production_monthly_resume.yml"
READYESM_EXPECTED_MODEL_SOURCE="$(git rev-parse HEAD)" \
  julia --project=. scripts/run_dynamic_esm_monthly.jl \
  "$RUN_ROOT/production_monthly_resume.yml" resume \
  "$RUN_ROOT/v021_monthly_fresh/checkpoints/1993-01"
```

The source-bound monthly runner passed a T7/L8 analytic CPU checkpoint-split
gate.

## Restart identity

Restart checkpoints record a hash of the model settings, the exact source
commit and the package versions. A normal restore requires all three to
match. Checkpoints made before this identity record was added have no record
to compare. To deliberately accept an older or mismatched checkpoint, pass
`allow_identity_mismatch=true` to `restore_dynamic_restart_state!`, or wrap an
`Oceananigans.run!(simulation; pickup=path)` call in
`with_dynamic_restart_identity_override() do ... end`. Use this only when you
intend to accept the mismatch.

An identity override does not convert a checkpoint to a new format.
v0.1.23 checks additional parameters in the K-profile record. This
includes the standard configuration, which uses K-profile momentum
mixing. To continue a v0.1.22 run that used this scheme, use its
original source and environment. See the
[v0.1.23 restart checks](validation-v0.1.23.md#source-and-tests).

## Tests

The CPU regression suite uses synthetic initial conditions. It needs neither
ERA5 credentials nor a GPU:

```bash
julia --project=. --startup-file=no test/runtests.jl
```

The extended CPU tests check the layered snow and sea-ice freezing solution,
then run both Tiedtke–Bechtold convection schemes through the coupled model
and restart checks. These tests also use synthetic inputs:

```bash
julia --project=. --startup-file=no test/extended_cpu.jl
```

When switching a production configuration to Tiedtke–Bechtold, set
`atmosphere_saturation_law: liquid` and remove the Betts–Miller overrides
`atmosphere_convection_timescale_seconds` and
`atmosphere_convection_upper_relative_humidity`. The configuration reader
rejects non-default values for settings unused by the selected scheme.

The Fourier graph-cache and conservative regridding tests need a CUDA GPU,
with no input downloads:

```bash
julia --project=. --startup-file=no test/cuda_graph_cache.jl
julia --project=. --startup-file=no test/csr_regridding_gpu.jl
```

With the production inputs and a CUDA GPU, run the coupled and restart checks
in separate Julia processes:

```bash
julia --project=. scripts/validate_coupled_smoke.jl artifacts/release-smoke
julia --project=. scripts/validate_coupled_restart.jl \
    artifacts/release-smoke/hour1_restart.jld2 artifacts/release-restart
julia --project=. scripts/compare_dynamic_restart_boundaries.jl \
    artifacts/release-restart artifacts/release-smoke/hour1_restart.jld2 \
    artifacts/release-restart/restored_boundary.jld2
```

These checks run one simulated hour, then restore the checkpoint and run a
second hour. They compare the restored state with the checkpoint and check
that the continuation remains finite.
