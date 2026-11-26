# v0.1.22 validation record

**Qualification: release with disclosed limits.** The named science, score
and tested restart runs passed terminal audits on the selected source.
Northern midlatitude 500-hPa temperature misses its declared target. This
record does not claim multi-start repeatability or long-term climate skill.

## Source and scope

The selected source is commit
`29b5aa20985719461bde114194c431cedba8a800`, tree
`e7920fdded879644983c9594683cd55a48372384`. Its direct parent is
`99b5ab4674ddfeb5f89d3e6593b11449e6f9eb36`. The child changes only the
ReadyESM version in `Project.toml` and its own `Manifest.toml` entry from
0.1.21 to 0.1.22. The parent includes the upper Betts–Miller relative
humidity target of 0.60, a small-positive-humidity repair, the sea-ice
replacement-pressure correction, and the historical restart-test setting.
The phase-1 downward-radiation timing change and W3b are outside this release.

The production profile retains packaged 1993 greenhouse-gas values, monthly
historical ozone, the sampled monthly upper radiative cap and the diagnostic
cloud threshold selected for v0.1.21. A code change does not qualify a
release by itself. The following exact-source checks determine this release.

| Gate | Evidence | Current state |
| --- | --- | --- |
| Full CPU suite, prepared inputs | Job `6942844`, exact source/tree, full-suite marker, independent terminal audit and result seal `a821b6006ebbc29f8751094b7d4847ad6f59bbc489e43bd32e3f05d99c58b49d` | Terminal audited PASS |
| Full CPU suite, asset-free checkout | Job `6942855`, exact source/tree, full-suite marker, independent terminal audit and result seal `3b35622e9ff987430ae75ffcfa409ca5c58ba993101172ad7aed33cfb0193cbf` | Terminal audited PASS |
| Production 0.5 m layered snow fixed point | Rerun `6987400`, 2340/2340 assertions, source/tree receipt and result seal `2e32b12d3a1836a54ec8e38e240143ccca6553bcc19b3e48d05156413a3c954d` | Terminal audited PASS; original `6943485` timed out during compilation |
| CUDA graph-cache regression | MIG job `6967876`, 35/35 assertions, exact-source receipt, unique test marker and result seal `ea3c3b395ade4f4807d26f1d9064d3dcbc935aecf6bbb9cf99b0ae36a8057d4e` | Terminal audited PASS |
| Deterministic CSR regridding regression | MIG job `6968015`, 176/176 assertions including production geometry, exact-source receipt and result seal `88186a9fe87ab47783c6e188dbe250fc31a35e875184f8065d5f144213c0ef3e` | Terminal audited PASS |
| January–June configuration preflight | Job `6980350`, source/tree and result seal `a2aef382017ce6428c266abb7de0efa389a53deab5657ded40fd3ad4f8ac8a87`; effective-config parity report `c9ab758920a3cb1828bd2f60ece169ac945ec5fe90cd614e9e5843caba564555` | Terminal audited PASS; 13 run-local paths normalized, config byte-identical to sealed parent |
| GitHub CPU regression on release science head | [Run `45811244357`](https://github.com/kieranmrhunt/ReadyESM/actions/runs/45811244357), branch `release/v0.1.22`, head `29b5aa20985719461bde114194c431cedba8a800` | Completed successfully 26 November 2026 at 14:18 UTC; final docs-only CI is checked separately before tagging |
| January–June A100 climate run | Job `7054453`, six windows, 17,376 steps, source/tree and result seal `5e23f0353c6edef3deca8b302ed07bc008856b4f11822a5b0d120f8c679887f6` | Terminal audited PASS; 181 days and six complete monthly windows |
| January–February native restart | Corrected packet manifest `ff9aa8c57e0831caf46ffa7dbcaebef8429825932c37341a38dd8ed92cf8d3ec`; control `7084946`, pickup `7084950`, comparison `7084958`; [independent v3 audit](v0.1.22-native-restart-audit.json) SHA-256 `4f359572d6aec517f3c2248b325fbabb65f9ebba47b3aa89a9e3824578bac087` | Terminal audited PASS for this tested pickup; seven exact physical groups, radiation state and 13 NetCDF pairs. Original auditor `7084961` failed on a process-local aerosol-write counter; v3 requires exact int32 values 1417/672. First control `7070637` failed before simulation because its launcher omitted an available Zstd artifact depot |
| Part C joint score | Job `7196332`, result seal `3f11dfe986ce8f05ff0f270b6a10a7bb4a8aeb6a4c5e3995787053167ab4f739`, score JSON `d3b899f21b59cdadf526e1d833fe7b89642d82b2b6615739f16515ba2751e2bc` | Terminal audited PASS; five runs, 55 CMIP6 models; nine 850-hPa cells removed from the published mask, so historical bars are recalculated |
| Release figures | Three exact-head README images and three scorecards, including the qualified development card; [53-file figure manifest](release_figure_manifest.json) | Rendered, visually checked and bound to audited source, score and restart receipts |
| Release metadata | `CITATION.cff` version 0.1.22 and 26 November 2026 publication date; docs-only descendant check | Prepared in isolated release-ready checkout; final CI and tag are external publication gates |

The prepared and asset-free full suites run `test/runtests.jl` independently.
The production snow fixed-point test and both GPU regressions are separate
gates because those tests are not in the full-suite dispatch. The GPU tests
need no production input downloads and use MIG devices, leaving A100 release
slots to the climate and restart runs. The corrected native restart packet
passed an independent static seal check and Claude's second read. Its
job-private depot remains first; the existing W3b artifact depot is second.
The corrected control finished `COMPLETED 0:0` and its 33-file result seal
passed an independent strict rehash. Its 31 January checkpoint receipt binds
the selected source, configuration and iteration 2976. The resumed job
completed `0:0`, reached 59 days / 5664 steps, has the same model
config-identity marker and an A100, and its receipt records
the control result seal plus the January checkpoint receipt/model digests;
independent rehash agrees with those values. Its own result seal rehashes.
The comparator `7084958` completed `0:0` and its 33-file result seal is
`e2ccc462bc0ae09757d04e0f750a5121752ce212bb9142cfce30ebdc77b80bc5`.
It found exact final physical state across atmosphere, previous atmosphere,
land, ocean, sea ice, direct and diffuse state, and exact radiation, scored
and monthly callback states at iteration 5664. The first independent terminal
auditor, Slurm job `7084961`, failed because it compared
`diagnostics.nc/cmip_aerosol_validated_writes` as continuous model state.
That int32 attribute counts validated writes within each process: 1417 in the
uninterrupted control and 672 in the resumed February process. The failed
audit remains in the record. The separately versioned
[v3 auditor](v0.1.22-native-restart-auditor.py)
requires those exact typed values and otherwise rechecks terminal Slurm,
source, packet, result seals, config, 12 scored/window NetCDF pairs, every
value, mask, schema and other attribute of all 210 diagnostic variables,
ten clone-local input-path suffixes, and all seven exact physical groups.
Only the wall-clock `created_at_utc` attribute is exempt. Its
[PASS receipt](v0.1.22-native-restart-audit.json) has SHA-256
`4f359572d6aec517f3c2248b325fbabb65f9ebba47b3aa89a9e3824578bac087`.
This qualifies the tested January–February pickup, not arbitrary dates,
multi-year restarts or climate repeatability.

## Climate comparison method

The release climate run starts on 1 January 1993 and stops on 1 July 1993.
It saves six complete monthly windows. The Part C comparison scores the
March–June monthly fields on a single five-run common-valid mask. The four
historical runs are v0.1.19 published, v0.1.20 reverted, v0.1.21 and the
v0.1.21 no-cap control. The no-cap run participates in mask selection but is
not a release bar. The frozen scorer uses 55 complete-case CMIP6 models.

The historical-mask audit found that the new five-run mask excludes nine
additional `t850` and `u850` cells. The historical bars were recalculated
on the new mask and are labelled as such. The audited eight-field overall
error ratio is 1.105999 for v0.1.22, 1.178925 for v0.1.21 on the same mask,
and 1.043019 for the typical CMIP6 model. This is an improvement of 0.072925
versus v0.1.21 on one observed start. The 30–60°N 500-hPa temperature
ratio improves from v0.1.21's 1.56 to 1.36 (RMSE 2.888 to 2.516 K), but
remains above the target of 1.10. The 850-hPa rule uses ERA5
surface pressure above 875 hPa and shared finite values. It does not exclude
each CMIP6 model's own below-ground values, so some 850-hPa comparisons may
be affected.

An earlier exploratory, source-bound pressure screen used 54 CMIP6 models
with available surface pressure. It mapped monthly mean pressure separately
to native temperature and staggered-wind grids and excluded cells at or below
87,500 Pa. On its shared v0.1.19–v0.1.21 mask, it removed 248 `t850` and 395
`u850` common cells. For v0.1.21, the 54-model ONR8 changed from 1.185911 to
1.184467; for v0.1.20 it changed from 1.167299 to 1.165613. This is audited
job `150695`, result-seal SHA-256
`d187dc26056e95f5c4f72849a1ccc20a6c820f1ebeca9db87e2fd300538fa102`.
It is a sensitivity of earlier versions, **not** a v0.1.22 score. Monthly
mean surface pressure is only a proxy for whether 850 hPa was above ground
at every sampled time. A literal pressure-defined score needs aligned
submonthly pressure, a fixed model cohort and one jointly recomputed mask
for every version compared.

The versioned run was also compared with parent-source job `6814616`.
The strict byte test matches 22 of 23 NetCDF files and all three
production/forcing configs. Only `diagnostics.nc` differs by file hash.
An independent normalized audit compared all 210 diagnostic variable arrays
as raw bytes, their attributes and dimensions. They match. The only changed
global attributes are ten run-local input paths and `created_at_utc`.
The [normalized identity report](readiesm-v0.1.22-normalized-science-identity.json)
records that scientific-data equality and the file-byte exception; it does
not claim that all 23 files are byte-identical. Two earlier pre-release runs,
`6629465` at source `5ffcd5fd` and
`6814616` at source `99b5ab4`, passed their own terminal and 33-file seal
checks. Their 18 January–June monthly NetCDF hashes match. Those runs use
different development commits and do not replace the exact-source release
run.

## Physical checks and limits

The [exact-source physical readout](v0.1.22-physical-readout.json)
passed its source and result-seal checks (report SHA-256
`0f41aff89bae444fe595ea11e27f1d748bf660e3b1bb13edda6dc9965cda9375`).
Against the pinned ERA5 monthly target, the January–June calendar-day-weighted
global net top-of-atmosphere bias is **+1.005 W m⁻²** and clear-sky outgoing
longwave bias is **−3.980 W m⁻²**. The March–June net bias is +1.551 W m⁻²;
June alone is +4.895 W m⁻². This is a seasonal and one-start diagnostic,
not equilibrium energy closure. The day-31 model sea-ice area is
16.099 million km², **0.802 million km² below** the pinned 31 January NSIDC
daily area of 16.901 million km². The model point is the 1 February 00 UTC
endpoint; the observation is a daily product, not an instantaneous value at
that endpoint or a January monthly mean.

The selected source solves ocean and sea-ice surface temperatures with the
previous coupling step's downward radiation. Its later net-flux assembly uses
current-step downward radiation. The phase-1 copy that could remove this lag
was tested separately and is reserved for further multi-start work. A single
observed start and four scored months do not establish run-to-run spread,
long-term climate skill, equilibrium or seasonal robustness. The limits in
[NOTES.md](../NOTES.md) remain in force unless this release qualifies them
separately.

The selected default also carries the O-089 sea-ice momentum mismatch: the
atmosphere uses bulk drag over ice while the ice model receives a different
coupler stress. In the related v0.1.23 STRESS experiment, the coupler-to-bulk
stress magnitude ratio over wet columns with ice concentration at least 0.8
was 0.381 in 60–90° N and 0.343 in 90–60° S during March–June. Those are
mechanism measurements on a separate experimental source and run, not an
exact-head v0.1.22 skill result. Neither side's drag has been shown to be
more realistic.

Two diagnostic-output defects remain open for later work. O-012 affects the
timestamps recorded for atmospheric diagnostic states in `diagnostics.nc`.
O-015 writes tripolar staggered ocean and sea-ice velocities as if they were
geographic zonal and meridional values on tracer centres. The Part C scorer
uses the separate `monthly.nc`, `wind.nc` and `toa_monthly.nc` scored files;
it does not consume those affected diagnostic fields. This release does not
qualify time-resolved atmospheric diagnostic-state timestamps or those
exported native ocean and ice velocity labels.
