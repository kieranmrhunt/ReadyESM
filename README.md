# ReadyESM

ReadyESM is a global climate model written in Julia. It couples SpeedyWeather
for the atmosphere, RRTMGP for radiation, Oceananigans for the ocean,
ClimaSeaIce for sea ice and Terrarium for land.

In the standard setup, the atmosphere has a grid spacing of about 400 km
(spectral resolution T31) and 27 levels. The ocean has a grid spacing of
about 1 degree and 60 levels. The land has 16 soil layers. ERA5 supplies the
initial atmosphere and land state. ECCO supplies the ocean and sea ice.

## Current version: v0.1.22

![ReadyESM version skill: six-month scores for v0.1.19–v0.1.22 and separate 31-day January and July scores for v0.1.1–v0.1.19, excluding v0.1.16](docs/readyesm-skill-history-expanded.png)

The lower panel now shows the archived January and July 31-day scores for
v0.1.1–v0.1.19, retaining the v0.1.19 bars from the previous figure.
v0.1.16 is omitted because its standard run stopped at the first step; its
archived score is a solar-on proxy. The lower panel uses nine fields and a
59-model CMIP6 cohort, while the upper panel uses eight fields and 55
models. Scores across panels are not directly comparable. Some earlier runs
also started with different atmospheric temperature and humidity. See the
[PDF](docs/readyesm-skill-history-expanded.pdf),
[numeric record](docs/readyesm-skill-history-expanded.json) and the
[earlier figure](docs/readiesm-v0.1.22-skill-history.svg).

For the upper panel, each version ran once from the same observed state on
1 January 1993 for six months. The score compares March to June monthly
fields with ERA5 and with 55 CMIP6 models. Lower is better. The overall
error ratio is 1.106 for v0.1.22 and 1.179 for v0.1.21. The typical CMIP6
model scores 1.043.

The error ratio for northern midlatitude temperature at 500 hPa is 1.36. The
target for this release was 1.10 or less, so the target is not met. The
ratio was 1.56 in v0.1.21. One run from one start cannot show the long-term
climate of the model or the spread between runs.

![Nine maps of ocean, sea ice, air, land and radiation after 181 model days](docs/readiesm-v0.1.22-six-month-maps.png)

The model state on 1 July 1993, at the end of the same run. Ice volume per
unit area is ice concentration multiplied by ice thickness.

Two more figures show the same run: the
[daily timelines](docs/readiesm-v0.1.22-six-month-timelines.png) and the
[January maps](docs/readiesm-v0.1.22-january-monthly.png). The timelines
include the normal change from January to July. See
[version history](HISTORY.md), [known limitations](NOTES.md) and the
[validation record](docs/validation-v0.1.22.md) for the tests, score values
and source hashes. Figures for earlier versions are in `docs/`.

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

The standard setup is T31 with 360×180×60 ocean cells. Start-up includes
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
    artifacts/my_run/summary --version v0.1.22 --expected-days 31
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
