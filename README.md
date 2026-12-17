# ReadyESM

ReadyESM is a global climate model written in Julia. It couples SpeedyWeather
for the atmosphere, RRTMGP for radiation, Oceananigans for the ocean,
ClimaSeaIce for sea ice and Terrarium for land.

In the standard setup, the atmosphere has a grid spacing of about 200 km
(spectral resolution T63) and 27 levels. The ocean has a grid spacing of
about 1 degree and 60 levels. The land has 16 soil layers. ERA5 supplies the
initial atmosphere and land state. ECCO supplies the ocean and sea ice.

## Current version: v0.1.24

The standard atmosphere now uses spectral resolution T63. Earlier versions
used T31, with a grid spacing of about 400 km. The time step is 450 s.
Radiation is still calculated once per model hour.

Three settings change with the resolution. The liquid cloud water path is
67.5 g/m² instead of 75 g/m². Large-scale condensation removes excess
humidity over 2,700 s, which is the same time as at T31. A new land–sea
mask file removes three isolated land points that have no nearby land data.

The model now loads the land–sea mask once. Earlier versions loaded it
twice, which changed the land fraction at some coasts. This correction
also changes T31 results. The T31 setup is in `config/production_t31.yml`.

**Restart warning.** Start new runs with v0.1.24. To continue a v0.1.23
run, keep the v0.1.23 code and environment.

![Climate error ratios for six six-month runs and separate 31-day January and July runs from v0.1.1 to v0.1.19](docs/readyesm-skill-history-expanded.png)

Lower error ratios are better. Compare versions within each panel. The
upper panel shows one six-month run per version from 1 January 1993.
It compares eight fields for March to June with ERA5 and 55 CMIP6 models.
The typical CMIP6 model scores 1.043. The lower panel uses nine fields and
59 models. Some initial temperatures and humidities differ between versions.
The [v0.1.16 runs](docs/validation-v0.1.16.md) used v0.1.15 code with the
seasonal Earth–Sun distance correction enabled.

[PDF](docs/readyesm-skill-history-expanded.pdf) ·
[Scores and sources](docs/readyesm-skill-history-expanded.json) ·
[Plotting script](docs/plot-readyesm-skill-history-expanded.py)

Four runs from the same date give mean ratios of 1.136 for v0.1.23 and
1.092 for v0.1.24. The ratio fell in three of the four matched runs. The
mean decrease is 0.044, with a standard error of 0.015.

Temperature errors at 850 and 500 hPa fell in both midlatitude bands.
Rainfall errors fell in the midlatitude and polar bands. Column water vapour
errors rose in the northern midlatitudes. Reflected sunlight errors rose
outside the tropics. Wind errors at 200 hPa rose in the tropics.
See [known limitations](NOTES.md#main-known-limitations) and the
[validation record](docs/validation-v0.1.24.md).

![Nine maps of the ocean, sea ice, air, land and radiation on 1 July 1993](docs/readiesm-v0.1.24-six-month-maps.png)

See the [daily timelines](docs/readiesm-v0.1.24-six-month-timelines.png)
and [version history](HISTORY.md).

## Speed

Measured on 20 October 2026, before v0.1.14, on JASMIN with one NVIDIA
A100 40 GB and four CPU threads. Two fresh processes each timed three model
days after warm-up.

| Atmosphere | Ocean cells | Simulated years per day | Start-up |
| --- | --- | ---: | ---: |
| T15, 27 levels | 180×90×60 | 15.1 | 45–52 min |
| T31, 27 levels | 180×90×60 | 8.2 | 45–52 min |
| T31, 27 levels | 360×180×60 | 5.7 | 46–53 min |
| T63, 27 levels | 360×180×60 | 3.0 | 48–54 min |
| T127, 27 levels | 360×180×60 | 1.1 | 55–61 min |

The standard setup is T63 with 360×180×60 ocean cells. The T31 setup is
available in `config/production_t31.yml`. Start-up includes
loading, model construction, initialization and warm-up. See
[timing details](docs/performance.md) for all measured grids.

## Run

Use Julia 1.12 and Python 3.11 or newer. The standard configuration uses an
NVIDIA GPU with CUDA. The project asks for CUDA runtime 13.2. Make sure that
your NVIDIA driver supports it. CPU runs are also possible.

```bash
git clone https://github.com/kieranmrhunt/ReadyESM.git
cd ReadyESM
julia --project=. -e 'using Pkg' -e 'Pkg.instantiate()'
python -m pip install -r scripts/requirements.txt
```

Follow the [input-data setup](docs/running.md#input-data) to prepare ERA5,
ECCO and the prescribed aerosol inputs for 1 January 1993. The aerosol source
data are not in this repository. Their
[download hashes and preparation commands](data/README_aerosol.md) are in a
separate file. Then copy the standard configuration:

```bash
cp config/production.yml config/my_run.yml
```

For a 31-day run, change these entries in the copied file:

```yaml
name: my_run
duration_days: 31
analysis_start_day: 0
output_dir: artifacts/my_run
```

Start the model from the repository directory:

```bash
julia --project=. scripts/run_dynamic_esm.jl config/my_run.yml
```

The first model build and GPU compilation can take hours. The model writes
its results to the output directory in the configuration. To plot the final
day and the timelines:

```bash
python scripts/plot_readme.py artifacts/my_run/diagnostics.nc \
    artifacts/my_run/summary --version v0.1.24 --expected-days 31
```

The [configuration guide](docs/configuration.md) lists the main settings.
The [climate output guide](docs/climate-output.md) describes the monthly and
yearly output files.

Developed by Kieran Hunt with AI coding assistance from Claude and OpenAI Codex.

## Licence

ReadyESM is released under the European Union Public Licence v1.2
(EUPL-1.2). See [LICENSE](LICENSE). The bundled packages in `vendor/` keep
their own licences. The [third-party licences](THIRD_PARTY.md) list them.

The packaged seasonal land inputs contain modified Copernicus Climate Change
Service information 2026 from [ERA5 monthly averaged single-level data](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels-monthly-means)
(DOI [10.24381/cds.f17050d7](https://doi.org/10.24381/cds.f17050d7)),
licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Neither the European Commission nor ECMWF is responsible for any use that may
be made of the Copernicus information they contain. The
[realistic-albedo data record](data/era5_realistic_albedo_1993/README.md)
describes the modifications and source hashes.
