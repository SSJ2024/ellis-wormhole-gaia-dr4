# Phase 16 — predictive identifiability and visit-balanced abstention

**Technical gate: NO-GO. Survey scale decision: NO-GO.**

Locked transfer: 3600/3600 planned events, 0 missing, 0 errors/unevaluable. The 120 cadences comprise 80 previously uninjected archived variables (per local draw records) and 40 reused stable cadence transfers; all draws new.

| Outcome | P13b strict | P15R strict | Phase 16 | Scored/planned |
|---|---:|---:|---:|---:|
| Ellis recoveries | 71 | 68 | 63 | 360/360 |
| Conventional flags | 5 | 2 | 1 | 3240/3240 |

Descriptive IID one-sided 95% upper limit for conventional flags: 0.146%; source-cluster upper limit 3.892%. Neither is a survey population bound. Paired source bootstrap for P16 minus P15R strict Ellis recovery (complete 3-injection clusters, n=120): -2.778% to -0.278% percentage points.

## Development replay (not blind)
Both formerly surviving synthetic multivisit events abstain; 46/50 prior recovered Ellis flags retained. The F28 witness is better predicted by tied conventional model; F32 is ambiguous after removing the most supportive point-vs-Ellis visit. No truth parameters enter fits. Seven local regression tests passed, including held-out AL perturbation and exact CCD projection.

## Technical gate
- PASS: development two witnesses abstain
- PASS: complete
- PASS: zero errors unevaluable
- FAIL: zero conventional flags
- PASS: nonzero stable ellis
- PASS: nonzero variable ellis
- PASS: retain half

## Survey gate
- FAIL: technical pass
- FAIL: fresh independent stable and variable validation
- FAIL: source level rate bound
- FAIL: original A resolved

## Separate fresh-cadence pilot
Selected 90/90, eligible 80, scored 1120; see separate fresh ledger and coverage. No pooling with archive transfer.

## Integrity audit
- arrays: 3600
- arrays_reconstructed: 3600
- missing_arrays: 0
- p13b_cv_tables: 287
- p15r_competitors: 228
- p16_cv_tables: 70
- p16_folds: 350

## Limitations and next step
The new model is a bounded, toy conventional competitor. Equal-visit weighting is a conservative proxy, not a measured covariance model. The deletion stability statistic is not an independent significance interval. Initial Gaia catalogue joins aborted/failed; equivalent minimal-column retrieval selected the fresh pilot targets. Its acquisition and validation are reported separately in fresh/REPORT.md and fresh/RESULTS.json. Original Antigravity A/B artifacts and F41 witness remain unavailable. These results do not support a real 10,000-source search or a discovery claim. Any surviving control must become development evidence in a new version, never a reason to tune this locked validation. Before survey scale, acquire independent stable and variable sky sources, calibrate true source-level reliability using appropriate nuisance populations, and recover original A/B files. Data credit: ESA/Gaia/DPAC.

## Post-lock diagnosis and next development candidate
The locked archive has one canonical point survivor, `3096079956177547008/r4_point`. See [diagnostic report](diagnostics/REPORT.md) for oracle and failed broader optimization. A separately frozen Phase 17 all-boundary abstention development test has R01–R05 exploratory gate **PASS**, 24/195 Ellis and 0/715 conventional. This is secondary transfer, not independent blind confirmation, and does not replace the Phase 16 result. See [boundary development report](boundary_development/REPORT.md).
