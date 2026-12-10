# v0.1.23 validation record

**The surface radiation timing test passed.** The four paired runs show
no clear change in overall error. All four show a larger temperature error
at 500 hPa over the northern polar region. This release keeps the timing
correction and records that limitation.

[Scores, differences and test records](v0.1.23-evidence.json) ·
[Regional errors for the history chart](scorecard-v0.1.23-partc.json) ·
[Known limitations](../NOTES.md#main-known-limitations)

## What changed

The ocean and sea ice now use the latest downward shortwave and longwave
radiation when they calculate surface temperature. The previous calculation
used values from one coupling step earlier. The radiation calculation
frequency and the [production settings](../config/production.yml) are
unchanged. The atmosphere uses T31 and 27 levels. K-profile mixing acts
on momentum. Heat and humidity mixing remain off.

**Start a new run with v0.1.23.** The K-profile checkpoint record changed
from version 1 to version 2. It now stores and checks every physical
parameter of the scheme. A v0.1.22 K-profile checkpoint cannot restart in
v0.1.23. To continue an existing run, keep its original code and environment.

## Source and tests

The tested [science commit](https://github.com/kieranmrhunt/ReadyESM/commit/1d8ee890814b115c1720445bdc9f0a167cb762c7)
is `1d8ee890814b115c1720445bdc9f0a167cb762c7`, tree
`9fb092376f61da2944e319e2f1a3498d9b182668`. It changes only the package
version and its entry in the dependency manifest on top of `4f24470`.
The release commit adds documentation, citation metadata, results and
plotting files to this source.

| Test | Job | Result |
| --- | --- | --- |
| Radiation timing | 12995589 | The sea-ice surface responded only to the current pulse. The v0.1.22 control responded only to the previous pulse. |
| CPU suite without private forcing | 12995681 | 43,119 assertions passed. Nine skipped. |
| CPU suite with prepared inputs | 12995682 | 43,176 assertions passed. The extended tests passed 4,074 more. The snow check reproduced 72 records. |
| Sea-ice observer | 12995684 | Two one-day runs matched on 68 fields at both endpoints and on eight output files. |
| Configuration and inputs | 12996410 | The six-month run passed its configuration and input checks. |
| CPU restart and output history | 12997721 | The 12-hour check passed. The reader also rejected nine damaged examples. |
| GPU device tests | 13017207 | The checks passed on a partition of an A100. |
| Full run on one A100 | 13215995 | 181 days, 17,376 steps of 900 seconds and six complete monthly records. |
| January–February restart | 13193211–13193214 | The final physical state and the checked values in 13 pairs of NetCDF files matched. |

The timing test changed the two radiation inputs by 37 and 71 W/m² at a
fixed instant. The maximum response across 128 active ice cells was
29.485 K for the selected pulse and zero for the other pulse. These
artificial pulses identify which input the calculation uses. The response
does not estimate a change in climate.

For the 59-day restart test, a fresh process read the checkpoint at
00 UTC on 1 February 1993. It advanced 2,688 steps to 00 UTC on 1 March.
The comparison covered both atmosphere time levels, land, ocean, sea ice,
albedos, radiation state and output histories. Output checks included 210
diagnostic variables. They allowed different creation times and verified
the matching ends of ten paths. Paired missing values compared equal.
The aerosol write count belongs to each process. The expected counts were
1,417 for the continuous run and 672 after restart. This test did not
compare every intermediate state or qualify other restart dates.

## Four pairs from one date

All eight runs started on 1 January 1993. Member 0 used the observed
initial state. The other members used matched temperature perturbations of
about 0.005 K root mean square. The control used v0.1.22 science code
`29b5aa20985719461bde114194c431cedba8a800`. The corrected runs used
development code `f8265669534cbb28e80c5952ab57db7641edb2ca`.

| Member | Control job | Corrected job | Control ratio | Corrected ratio | Change | Northern polar 500 hPa temperature RMSE change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 7054453 | 6687459 | 1.106031 | 1.153422 | +0.047391 | +0.342 K |
| 1 | 7074391 | 7413822 | 1.153957 | 1.119496 | −0.034462 | +0.677 K |
| 2 | 7227606 | 7482933 | 1.118200 | 1.140513 | +0.022312 | +0.212 K |
| 3 | 7230295 | 7488757 | 1.131376 | 1.132266 | +0.000890 | +0.242 K |
| Mean | | | **1.127391** | **1.136424** | **+0.009033** | **+0.368 K** |

Job 7551442 used the same cells for all eight runs. Subtract the control
from the corrected result in each pair. The sample standard deviation of
the four differences divided by two gives a standard error of 0.017334.
This measures variation between nearby initial states on one date. It does
not measure variation between years. The mean northern polar temperature
error rose from 2.232 to 2.600 K. The air was colder in each corrected run.

A source comparison found one change in the runtime code between the
corrected development runs and `4f24470`. It concerns the K-profile
checkpoint record. The continuous runs did not read a checkpoint.
Job 13215995 repeated corrected member 0 on the tested science commit.
Job 13473078 found equal scientific data in all 23 files. Of these, 22
matched byte for byte. The metadata in `diagnostics.nc` differed.
Members 1–3 were not repeated on the versioned source.

### Three results required review

The four-pair assessment raised no automatic harm flag. The review covered
the following results.

- With column water vapour included, member 0 increased the nine-field
  ratio by 0.04580. The review threshold was 0.04332. The four-pair mean
  change was +0.00753.
- In the southern polar region, the normalized error in zonal wind at
  200 hPa rose by 0.50754 in member 0. The review threshold was 0.46492.
  The other three errors fell. The mean change was −0.04942.
- Day-31 absolute sea-ice area error always requires review. It fell in
  two pairs and rose in two. The mean change was −0.0361 million km².
  The model sample is the following midnight. The reference is the
  31 January daily area.

## Why the one-start scores differ

The score uses the equal-weight mean of the March, April, May and June
fields. The calculation maps this mean to a 2.5° grid and compares it with
the 1985–2014 ERA5 climatology for the same months. The eight fields are
temperature at 850, 500 and 200 hPa, zonal wind at 850 and 200 hPa,
precipitation, outgoing longwave radiation and reflected shortwave radiation.

For each field, divide the root mean square error in each of six latitude
regions by the corresponding CMIP6 median error. Weight the regional
ratios by area and average the eight field scores. Lower is better. The
reference uses 55 models and 30 years per model. The ninth field, column
water vapour, has 51 models.

| Calculation | Cells at 850 hPa | v0.1.22 | Corrected | Job |
| --- | ---: | ---: | ---: | ---: |
| Versioned run alone | 8,535 | — | 1.153566 | 13455716 |
| Direct comparison of two versions | 8,514 | 1.106085 | 1.153696 | 13455716 |
| Member 0 on the eight-run grid | 8,488 | 1.106031 | 1.153422 | 7551442 |
| Five releases in the history chart | 8,482 | 1.106012 | 1.153480 | 14038040 |

Compare values in the same row. Each calculation keeps cells with finite
data in all the runs and reference samples it uses. At 850 hPa, ERA5
monthly surface pressure must also exceed 875 hPa. This check cannot
exclude every value below the terrain of an individual CMIP6 model. The
other fields retain all 10,368 cells.

The [history chart](readyesm-skill-history-expanded.pdf) recalculates
the v0.1.19 to v0.1.22 results with the additional v0.1.23 run. The
v0.1.21 experiment without the upper radiation cap still contributes to
cell selection. It has no bar. Ten cells leave the previous 850 hPa grid.
The typical CMIP6 model scores 1.043043 on this grid. The separate
31-day panel includes the [v0.1.16 results](validation-v0.1.16.md).
The startup failure applied to v0.1.0.

## Radiation, ocean and ice

For the unperturbed pair, the January–June global mean bias in net downward
radiation at the top of the atmosphere fell from +1.005 to +0.980 W/m².
This comparison weights months by their lengths and uses ERA5 for 1993.
The reflected shortwave bias fell from +4.019 to +3.720 W/m². The outgoing
longwave bias changed from −5.199 to −4.875 W/m². The clear-sky reflected
shortwave bias rose from +0.987 to +1.079 W/m². These are diagnostics.
No monthly radiation component was a release criterion.

The mean temperature of the top ocean layer differed by less than 0.141 K
at all 182 daily endpoints. Ice areas for both hemispheres were available
in both runs only on days 31, 59 and 181. At day 31 the northern and
southern ice areas each rose by about 1.62%. These checks cover one
January start. There was no paired July test for this release.

[Day-181 maps](readiesm-v0.1.23-six-month-maps.png) ·
[Daily timelines](readiesm-v0.1.23-six-month-timelines.png) ·
[Figure inputs and ranges](readiesm-v0.1.23-six-month-figures.json) ·
[Renderer](plot-v0.1.22-full.py)
