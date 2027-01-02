# Phase 37 — Paired archived time-coverage sensitivity

## Scope and authorization

This is one bounded, preregistered injection experiment using the existing archived Phase 30 receipt archives and four Phase 31 fields. It tests whether the frozen Detector v5 recovers matched physical signals when their peaks fall in different parts of the archived 2015–2019 schedule.

- User authorization covers this archived-data physical sensitivity experiment and its one GitHub Actions execution.
- No sky service is queried, no new astronomical data are acquired, and no raw archive or historical result is edited.
- Phase 31 remains at 0/115 real-sky stars, 0/180 full-band curves, and 0/718 window bands. Phase 35B and every earlier seal remain unchanged. Injections are not searched stars.
- Detector v5, its configuration, production filters, AGIS fit, CCD clipping, ASAS-SN binning/error calibration, vetoes, and thresholds remain frozen. In particular, `delta_chi2_min = 25.0` is unchanged.
- This phase scores full-band curves only. It does not replay Phase 31's completed window jobs.
- No merge, tag, release, detector retuning, 10,000-star expansion, or later phase is authorized by this protocol.

## Archived inputs and source holdout

The raw observations are the exact Phase 30 Stage B Gaia DR4 and ASAS-SN V3 receipt ZIPs at `archives/v0.30.0/`. Their SHA-256 values are pinned in `phase37_prepare.py` and checked against the Phase 30 release manifest. Phase 30's timing-only `asassn_times.csv` is materialized from its checksummed tables archive in the ephemeral runner. The Phase 30 Stage A/Stage B, Phase 31 Stage B, Phase 31 simulation, and Phase 31 output SHA locks are verified before source selection or injection. Phase 31's simulation lock payload is restored from its checksummed v0.31.0 release archive solely for this integrity check.

The four Phase 31 fields are `G010m14`, `G010p14`, `G350m14`, and `G350p14`. They are disjoint from the 20 Phase 36 fields. Phase 31 already used these archival fields for its completed real-sky search; Phase 37 does not repeat that search. It injects signals into separate copies of those historical receipts to measure sensitivity under a materially different ASAS-SN + Gaia schedule.

Within each field, eligible sources are ranked by the ascending SHA-256 hex digest of ASCII `ellis-p37-timecoverage-v1:{field}:{gaia_source_id}`. The first ten are selected in field order. The selected cohort contains 40 unique sources and 61 unique full-band curves. Its ordered `field,gaia_source_id\n` key must hash to:

`9fd17f9e01df43ccd318d1d43abf7fa71fb9b05c88d7bd193cb1b547c40d5265`

Five sources per field receive `u0 ~ Uniform[0.10, 0.35]` and five receive `u0 ~ Uniform[1.15, 1.85]`, assigned by a deterministic hash-seeded permutation. The same source-level impact parameter, trajectory angle, and sign are used across its three physical scales and three epoch bins.

## Physical trials and schedule contrast

The controlled geometry is `D_S = 2 kpc`, `D_L = 1 kpc`, and transverse speed `v = 50 km/s`. For each throat radius, Phase 36's weak-field Ellis relation sets `R_E`, `theta_E`, `t_E`, and `pi_E` together:

| Throat radius | `theta_E` | `t_E` | `pi_E` |
|---:|---:|---:|---:|
| 10,000 km | 0.71265 mas | 24.679 d | 0.70160 |
| 100,000 km | 3.30784 mas | 114.548 d | 0.15116 |
| 1,000,000 km | 15.35364 mas | 531.683 d | 0.03257 |

Every selected source gets an early, middle, and late event with independent deterministic peak-time draws from these disjoint TCB intervals:

| Epoch label | `t0` interval, TCB days |
|:---|:---|
| early | `[1900, 2500)` |
| middle | `[2500, 3050)` |
| late | `[3050, 3500)` |

For each radius and epoch, a coherent Ellis signal and an ordinary point-lens control are injected with the same `theta_E`, `t_E`, `pi_E`, `t0`, `u0`, trajectory angle, and sign. Each source and epoch also gets one positive reference at `theta_E = 4 mas`, `t_E = 120 d`, `u0 ~ Uniform[0.10, 0.35]`, `pi_E ~ Uniform[0.05, 0.35]`, and `fs_ground = 1`. Its nuisance parameters are paired across the three epochs. The reference is a schedule check, not a newly searched source.

This yields 21 trials per source: 360 Ellis trials, 360 matched ordinary point-lens controls, and 120 positive-reference trials. Each trial is evaluated on all 61 locked full-band curves, for exactly 1,281 score jobs. Gaia AL centroid positions, Gaia G flux, and ASAS-SN flux/magnitude are changed in separate working copies before the unchanged production loading and detector path. Formal measurement errors and quality metadata are preserved.

## Locked scoring and recovery outcomes

The scorer calls the existing retry-aware Phase 31 worker, which calls `phase30_detector.screen_joint_v5` at the frozen configuration. The score stage receives only opaque trial IDs and blinded raw payloads. It does not receive or open `truth_hidden/`.

Before hidden truth is downloaded, the reduction workflow writes `SCORES_LOCK.sha256` for all expected blinded score rows. The unblind step requires every expected job exactly once and every job evaluated. The hidden truth is separately locked against the blind-input-lock digest.

The primary recovery outcome is trial-level: at least one passing full-band fit with `|fitted_t0 - true_t0| <= 0.5 * true_tE`. The fixed 60-day match is secondary. A matched ordinary point-lens control is a false flag if any full-band job passes the frozen detector, whether or not its fit time matches the injection.

The primary schedule contrast is the per-source average of the three physical-scale late-minus-early recovery differences. Paired early/middle, early/late, and middle/late rates are also reported at each physical scale and for the positive reference. Nominal exact paired McNemar p-values are shown for the three early-versus-late scale comparisons with Holm adjustment; these p-values assume independent sources and are sensitivity checks, not the primary uncertainty measure.

All primary intervals resample complete fields and retain every repeated outcome within the sampled field. There are only four independent field clusters, so these intervals are necessarily coarse. The ordinary-control dependence table collapses all nine control trials per source to an any-control-flag indicator, then reports beta-binomial zero-flag bounds under assumed within-field correlations `rho = 0, 0.01, 0.05, 0.10`. `rho` is not estimated from this sample.

## Run limits and deliverables

One request ID authorizes one completed science execution. A preflight failure before any score job starts may be repaired and the workflow re-triggered; once scoring starts, no score retry or follow-on science execution is allowed. The workflow has no manual dispatch, self-dispatch, automated retry loop, or next-phase trigger. The request ID is recorded as consumed after the completed run. It uploads separate blind-input, hidden-truth, preparation-audit, score, score-lock, and final-results artifacts with 90-day retention.

The PR will contain the protocol, implementation, tests, aggregate recovery/control tables, reproducibility hashes, figure, report, and run-artifact ledger. It will not commit row-level source IDs or granular fitted measurements. Detailed blinded scores and hidden truth remain in the separated Actions artifacts.

The findings describe recovery on 40 selected archival schedules in four fields. They do not establish wormhole abundance, survey readiness, or discovery. For the long-radius scenario, `t_E` exceeds one epoch bin, so the label names the injected peak epoch; the event can span adjacent bins.
