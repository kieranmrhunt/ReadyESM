# v0.1.24 validation record

**The T63 package passed its release checks.** Four six-month runs at T63 have a lower
mean error ratio than four runs of v0.1.23 at T31. Some regional errors
increased. This release records those losses as known limitations.

[Scores, differences and test records](v0.1.24-evidence.json) ·
[Regional errors for the history chart](scorecard-v0.1.24-partc.json) ·
[Known limitations](../NOTES.md#main-known-limitations)

## What changed

The [production settings](../config/production.yml) now use T63 with a
450 s time step. Radiation is calculated every eight steps, which is once
per model hour as before. The liquid cloud water path is 67.5 g/m². The
large-scale condensation time scale is 2,700 s. The T31 settings are in
[production_t31.yml](../config/production_t31.yml).

SpeedyWeather 0.21.1 counts the condensation time scale in time steps, with
a default of 3. At T63 this default removes excess humidity in 1,350 s.
The new setting `atmosphere_large_scale_condensation_time_scale_seconds`
converts a time in seconds with the built time step. The T31 settings leave
it unset, which keeps 3 steps of 900 s.

The model now loads the land–sea mask once. Earlier versions loaded the
mask a second time into the same field. The second load added to the land
fraction at some coasts. At T31 this added about 80,000 km² of land. The
correction changes T31 results.

The T63 settings name a land–sea mask file and its SHA-256. The file
removes three land points at Easter Island and Tristan da Cunha. At T63
these points make land columns that have no seasonal land data within 12°.
See the [mask record](../data/land_sea_mask_speckfree_v1/README.md).

**Start a new run with v0.1.24.** A T63 run cannot read a T31 checkpoint.
To continue a v0.1.23 run, keep its original code and environment.

## Source and tests

The tested runtime code is commit `4a683d0f354c37615d6378568f3fbbd2133786bb`.
The science commit `86b099eb1f575e73d7f813e8fb06172ac3087a93` adds two
documentation commits and the package version on top of it. The package
does not read its own version. The release commit adds documentation,
citation metadata, results and plotting files to this source.

| Test | Job | Result |
| --- | --- | --- |
| CPU suite | 16267531 | All 77 test files passed on `4a683d0`. Nine tests are skipped. |
| T63 CPU build | 16267532 | The model built at T63 and took 8 steps. The condensation time scale was 6 steps. |
| Four six-month runs on one A100 each | 16296011–16296014 | Each run reached 181 days and 34,752 steps of 450 s. All four passed their run checks. |
| Two-hour A100 restart | 17253058 | The checkpoints at one and two hours matched the continuous run. |

The restart test used commit `2942ab19545e97e8dafa36ec24e4c07d06708185`,
which has the same runtime code. The first process ran for two hours and
saved a checkpoint at one hour. A fresh process read that checkpoint and
ran to two hours. Both comparisons of the physical state passed exactly.
An independent byte check found no difference in the one-hour files. The
two-hour files differed only in three counters of elapsed computer time.
The model start matched the start of the six-month runs in all 68 checked
fields. This test did not cover a restart during a long run.

## Four runs from one date

All eight runs started on 1 January 1993. Member 0 used the observed
initial state. The other members used temperature perturbations of about
0.005 K root mean square. The two versions use the same random seeds, but
the perturbations differ because the grids differ. The v0.1.23 comparison
uses development commit `f8265669534cbb28e80c5952ab57db7641edb2ca`.
The [v0.1.23 repeat](validation-v0.1.23.md#four-pairs-from-one-date)
reproduced member 0 on the versioned source. Members 1–3 ran only on the
development commit.

| Member | v0.1.23 job | v0.1.24 job | v0.1.23 ratio | v0.1.24 ratio | Change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 6687459 | 16296011 | 1.153194 | 1.100450 | −0.052743 |
| 1 | 7413822 | 16296012 | 1.119366 | 1.050565 | −0.068801 |
| 2 | 7482933 | 16296013 | 1.140448 | 1.141862 | +0.001413 |
| 3 | 7488757 | 16296014 | 1.132138 | 1.076989 | −0.055150 |
| Mean | | | **1.136287** | **1.092466** | **−0.043820** |

These ratios use the cells that are valid in all twelve runs of the T63
test. Four of these runs used the older condensation time scale. The
sample standard deviation of the four changes divided by two is 0.015487.
This measures variation between nearby initial states on one date. It does
not measure variation between years. The nine-field mean fell from 1.117852
to 1.084950.

### What the condensation experiment showed

Within T63, increasing the time scale from 1,350 to 2,700 s reduced
midlatitude column water vapour errors in both hemispheres. The share of
moisture removal due to large-scale condensation rose from 22.62% to
22.81%. The experiment required that share to fall, so it missed one of
its three criteria for improvement. The eight-field mean changed from
1.085580 to 1.092466 (paired change +0.006886, standard error 0.016823).
The 2,700 s setting keeps the same physical time scale as T31.

### Regional changes

The table compares v0.1.24 with v0.1.23. It lists regional errors that
changed by at least 5% and by at least two standard errors. Each value is the mean of four runs. Temperature
and wind errors are in K and m/s. Column water vapour is in kg/m².
Precipitation is in mm/day. Radiation is in W/m².

| Field and region | v0.1.23 | v0.1.24 | Change |
| --- | ---: | ---: | ---: |
| 500 hPa temperature, southern midlatitudes | 2.936 | 1.803 | −38.6% |
| Outgoing longwave, southern midlatitudes | 5.562 | 3.764 | −32.3% |
| Precipitation, southern polar | 0.476 | 0.336 | −29.5% |
| 850 hPa wind, northern polar | 1.509 | 1.096 | −27.4% |
| 200 hPa wind, southern midlatitudes | 6.914 | 5.164 | −25.3% |
| 500 hPa temperature, northern polar | 2.600 | 1.999 | −23.1% |
| Precipitation, northern polar | 0.421 | 0.350 | −16.8% |
| 850 hPa temperature, northern midlatitudes | 1.379 | 1.158 | −16.0% |
| 500 hPa temperature, northern midlatitudes | 2.547 | 2.167 | −14.9% |
| 850 hPa temperature, southern midlatitudes | 0.846 | 0.723 | −14.5% |
| 200 hPa temperature, northern midlatitudes | 3.171 | 2.731 | −13.9% |
| Precipitation, northern midlatitudes | 0.820 | 0.727 | −11.4% |
| 200 hPa temperature, southern polar | 8.337 | 7.415 | −11.1% |
| Precipitation, southern midlatitudes | 0.741 | 0.671 | −9.6% |
| Column water vapour, southern polar | 0.624 | 0.568 | −9.0% |
| 200 hPa temperature, southern midlatitudes | 2.749 | 2.610 | −5.1% |
| Reflected sunlight, northern midlatitudes | 14.047 | 14.833 | +5.6% |
| Reflected sunlight, southern midlatitudes | 6.733 | 7.544 | +12.0% |
| 200 hPa wind, tropics | 4.514 | 5.058 | +12.1% |
| Reflected sunlight, northern polar | 13.898 | 15.705 | +13.0% |
| Reflected sunlight, southern polar | 4.069 | 4.670 | +14.8% |
| Column water vapour, northern midlatitudes | 2.119 | 2.661 | +25.6% |

## Why the one-start scores differ

The score uses the equal-weight mean of the March, April, May and June
fields. The calculation maps this mean to a 2.5° grid and compares it with
the 1985–2014 ERA5 climatology for the same months. The eight fields are
temperature at 850, 500 and 200 hPa and zonal wind at 850 and 200 hPa. The
others are precipitation, outgoing longwave and reflected shortwave radiation.

For each field, divide the root mean square error in each of six latitude
regions by the corresponding CMIP6 median error. Weight the regional
ratios by area and average the eight field scores. Lower is better. The
reference uses 55 models and 30 years per model. The ninth field, column
water vapour, has 51 models.

| Calculation | Cells at 850 hPa | v0.1.23 member 0 | v0.1.24 member 0 |
| --- | ---: | ---: | ---: |
| Twelve runs of the T63 test | 8,474 | 1.153194 | 1.100450 |
| Seven runs in the history chart | 8,466 | 1.153449 | 1.100430 |

Compare values in the same row. Each calculation keeps cells with finite
data in all the runs and reference samples it uses. At 850 hPa, ERA5
monthly surface pressure must also exceed 875 hPa. The other fields retain
all 10,368 cells.

The [history chart](readyesm-skill-history-expanded.pdf) recalculates the
v0.1.19 to v0.1.23 results with the v0.1.24 member 0 run. The v0.1.21
experiment without the upper radiation cap still contributes to cell
selection. It has no bar. Sixteen cells leave the previous 850 hPa grid.
Each earlier bar changed by less than 0.0001. The typical CMIP6 model scores
1.042680 on this grid.

## Radiation, ocean and ice

Two radiation checks compare the March–June means of the four v0.1.24 runs
with the four v0.1.23 runs. Global mean net downward radiation at the top of
the atmosphere was −1.306 W/m² for v0.1.23 and −1.537 W/m² for v0.1.24. The
check allowed values from −2.306 to −0.306 W/m². Tropical reflected sunlight
was 105.375 W/m² for v0.1.23 and 105.539 W/m² for v0.1.24. The check allowed
up to 105.875 W/m². The margin of 0.336 W/m² is smaller than the noise
allowance of 0.372 W/m².

On 1 July 1993 the largest ice volume per unit cell area in the
unperturbed run was 8.4 m of ice equivalent. This was in a coastal cell
off East Greenland (66.75°N, 33.7°W). The quantity is ice concentration
times thickness.
The T63 run with the older condensation time scale reached 9.7 m in
the same cell. The v0.1.23 global maximum was 4.5 m near Antarctica.

[Day-181 maps](readiesm-v0.1.24-six-month-maps.png) ·
[Daily timelines](readiesm-v0.1.24-six-month-timelines.png) ·
[Figure inputs and ranges](readiesm-v0.1.24-six-month-figures.json) ·
[Renderer](plot-v0.1.22-full.py)
