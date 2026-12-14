# ReadyESM

ReadyESM is a global climate model written in Julia. It couples SpeedyWeather
for the atmosphere, RRTMGP for radiation, Oceananigans for the ocean,
ClimaSeaIce for sea ice and Terrarium for land.

In the standard setup, the atmosphere has a grid spacing of about 200 km
(spectral resolution T63) and 27 levels. The ocean has a grid spacing of
about 1 degree and 60 levels. The land has 16 soil layers. ERA5 supplies the
initial atmosphere and land state. ECCO supplies the ocean and sea ice.

## Current version: v0.1.23

The ocean and sea ice now use the latest downward radiation from the
atmosphere to calculate surface temperature. The previous calculation used
radiation from one coupling step earlier. The production settings and the
frequency of radiation calculations stay the same.

**Restart warning.** v0.1.23 cannot read v0.1.22 checkpoints that use
the K-profile boundary-layer scheme. This includes the standard configuration.
Continue those runs with v0.1.22 or start a new run with v0.1.23.

![Climate error ratios for five six-month runs and separate 31-day January and July runs from v0.1.1 to v0.1.19](docs/readyesm-skill-history-expanded.png)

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

On the unperturbed January start, the overall error ratio rose from 1.1061
in v0.1.22 to 1.1537 in v0.1.23. This comparison includes 32 more cells at
850 hPa than the history chart. In the three other pairs, the ratio fell once and
rose twice.

Four paired runs from the same date give mean ratios of 1.127 and 1.136.
The mean increase of 0.009 is smaller than its standard error of 0.017.
These runs show no clear change in overall skill. They used the development
code for the timing correction. The release code repeated the unperturbed
run and gave the same model fields.

In all four pairs, the correction made the northern polar atmosphere at
500 hPa colder and increased its error. See
[known limitations](NOTES.md#main-known-limitations) and the
[validation record](docs/validation-v0.1.23.md).

![Nine maps of the ocean, sea ice, air, land and radiation on 1 July 1993](docs/readiesm-v0.1.23-six-month-maps.png)

The maps show the end of the 181-day run with the release code. Ice volume
per unit area is ice concentration multiplied by ice thickness. See the
[daily timelines](docs/readiesm-v0.1.23-six-month-timelines.png) and
[version history](HISTORY.md).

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
    artifacts/my_run/summary --version v0.1.23 --expected-days 31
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
