# Phase 15R — independently reconstructed composite-veto replication

**Decision: NO-GO for the 10,000-source hunt.**

Coverage: 3120/3120 locked events; 0 missing; 0 error/unevaluable.

| Outcome | P13b | P15R | Scored / planned |
|---|---:|---:|---:|
| Ellis recovery | 54 | 50 | 360/360 |
| Synthetic non-Ellis flags | 3 | 2 | 2760/2760 |
| Ellis recoveries lost | — | 4 | — |

Ellis sensitivity among completed trials: 13.89%; one-sided 95% descriptive IID non-Ellis upper limit: 0.23%; any-flag source-level upper limit: 5.15%. These are conditional stress-replication summaries, not sky population rates.
Within-source paired delta 95% percentile bootstrap (complete 3-Ellis clusters, n=120): -2.22 to -0.28 percentage points.

## Locked gate

- PASS: complete
- PASS: zero errors unevaluable
- FAIL: zero synthetic flags
- FAIL: no ellis losses
- FAIL: fresh independent stable validation
- FAIL: survey rate bound established
- FAIL: original A resolved

## Retrospective carryover (not blind)

36/37 prior Phase 14 Ellis flags retained. 1 vetoed. No thresholds changed.

## Conventional survivors (synthetic, not real candidates)

| Source ID | Trial | Best conventional model | BIC margin |
|---|---|---|---:|
| 1240774201653591168 | multivisit_confound | smooth_asym | 7.748 |
| 6870643897628482560 | multivisit_replica | smooth_asym | 8.393 |

## Audit

- array_files: 3120
- arrays_reconstructed: 3120
- cv_tables: 174
- competitors: 171
- missing_arrays: 0

## Caveats and next step

The original Antigravity A and B remain inaccessible; user-reported A: 57/180 P15 Ellis, 59/180 P13b, 42/180 P12b; 1/840 false flag (multivisit_confound source 4700349128558770560 F41), no flags in other 780 controls. B: 1936/3120 partial with zero reported false flags/errors. No statistics were combined with this run. The original A multivisit witness remains unverified. Fresh Gaia catalogue access failed (archived logs). Replication uses archival, prior-injection-disjoint variable backgrounds, not fresh independent sky. P15R full-data BIC vetoes are not external validation; P13b AL CV remains independently fit. No discovery claim. Before a new independent hunt, recover the original A false event and B shards, characterize any remaining conventional failures and Ellis losses on development data only, then lock a fresh source-disjoint stable/variable calibration with credible source-level false-flag bounds. Do not tune on replacement B results.

## Data rights and provenance

Gaia epoch inputs are selected from the previously archived Phase 13 hunt (ESA Gaia archive; Gaia DPAC). Raw/derived selected cadence files, exact draw manifest, injection arrays, scores and prediction evidence are preserved with per-file and per-ZIP hashes. Synthetic injections are not real observed events.
