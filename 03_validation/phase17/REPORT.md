# Phase 17 — Trend-Baseline Predictive Identifiability & Sky-Disjoint Validation

**Detector Technical Gate: PASS (8/8). 10,000-Source Survey Gate: NO-GO (1/4).**

## What was broken and fixed
- **Root cause of Phase 16 residual false flag (`3096079956177547008/r4_point`):** the ordinary point-lens comparator was restricted to a constant `G` baseline (`mag >= 1`), so the real `SOLARLIKE` variable star's smooth ~1% quadratic dimming drift (`poly2` G-only chi2 drops `63.71 -> 26.94` on the *uninjected* star) hijacked the joint `G+AL` point fit away from the `AL` lensing signal while `Ellis` absorbed the dimming drift in its demagnification wings.
- **Bug in the earlier Phase 17 boundary-flag prototype:** `UltraWide.at_bound` flagged `piE == 0` (the physically interior rectilinear-motion limit) alongside artificial parameter caps, causing `all(point_at_bound)` to discard 34–37% of genuine Ellis recoveries (`63 -> 41` on archive, `38 -> 24` on `R01–R05`).
- **Phase 17 fix (`02_code/phase17_identifiability.py`):** cascades strictly from Phase 16 (never promotes rejections), fits a leakage-free training-AL-only `point_trend` competitor (`point_lens + quadratic G baseline`) with deterministic AL-only rectilinear multi-start seeding and multi-`piE` starts across the 5 visit-balanced folds, and enforces the exact same positivity rule (`visit_gap > 1e-9` and `delete_best_gap > 1e-9`) against Phase 16's constant-baseline Ellis predictions with zero newly tuned thresholds. Semantic boundary flags (`pie_zero_limit` vs `artificial_cap` vs `t0_edge`) are recorded separately as diagnostics.

## Blind sky-disjoint validation (`Q01–Q06`, pre-registered & hash-locked)
Selected 88/96 targets across 6 brand-new sky-disjoint cones (`>= 20.6 deg` from all prior cones); 87 paired and ingested (48 stable, 19 unclassified, 20 classified); 1653/1653 locked trials scored, 0 errors/unevaluable.

| Subset | P13b | P15R | P16 | P17 | Scored/Planned | Cluster 95% UB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All | 53 | 48 | 40 | **32** | 1653/1653 | 40.175% |
| Ellis | 49 | 47 | 40 | **32** | 261/261 | 40.175% |
| Synthetic Non-Ellis | 4 | 1 | 0 | **0** | 1305/1305 | 3.385% |
| Real Observed | 0 | 0 | 0 | **0** | 87/87 | 3.385% |

- **Ellis recovery by stratum:** stable `23`, variable `9` (total `32/261`, `12.26%`).
- **Adversarial & stress trials:** `0/1305` flags across canonical, compound, novel mismatch, and 4 new adversarial families (`point_r4_quad_drift`, `point_r4_cubic_drift`, `point_r4_sin_spot`, `point_r5_high_piE`).
- **Uninjected real Gaia DR4 (`Q01–Q06`):** `0/87` flags.

## Development replay (retrospective — NOT blind)
| Cohort | Ellis P16 | Old boundary proto | P17 `point_trend` | Non-Ellis P16 → P17 |
| --- | ---: | ---: | ---: | ---: |
| archive | 63/360 | 41/360 | **54/360** | 1 → **0**/3240 |
| R06 | 7/45 | 6/45 | **6/45** | 0 → **0**/165 |
| R01_R05 | 38/195 | 24/195 | **29/195** | 0 → **0**/715 |

- **Additional uninjected `phase16_fresh` (+ completed `R03/R04` addendum) real scoring:** `90` sources (`80` existing + `10` newly retrieved R03/R04), `0` P17 flags, `0` errors.

## Technical gate
- PASS: `dev_witnesses_rejected`
- PASS: `blind_complete`
- PASS: `zero_errors_unevaluable`
- PASS: `zero_synthetic_non_ellis_flags`
- PASS: `zero_uninjected_real_flags`
- PASS: `nonzero_stable_and_variable_ellis`
- PASS: `retain_half_p16_ellis`
- PASS: `integrity_audit_pass`

## Survey scale-up gate (10,000-source hunt)
- PASS: `technical_gate_pass`
- FAIL: `source_level_rate_bound_0p1pct`
- FAIL: `original_A_resolved`
- FAIL: `external_followup_plan`

- **Why Survey Gate is evaluated honestly:** with `1231` disjoint uninjected real Gaia DR4 sources (`1,054` v0.13.0 + `90` phase16_fresh/addendum + `87` Q01–Q06) showing 0 flags, the exact one-sided 95% binomial upper bound `1 - 0.05^(1/N)` is **`0.243%`**. Bounding `< 0.1%` requires `N >= 2,995` independent real zero-flag controls (`29,956` for `< 0.01%`). Original Antigravity Phase 15 A/B archives and F41 witness `4700349128558770560` remain externally unavailable (checked repository, GitHub, Google Drive, and Gmail). No astrophysical wormhole discovery is claimed.

## Integrity audit
- `arrays`: 1653
- `arrays_reconstructed`: 1653
- `missing_arrays`: 0
- `p13b_cv_tables`: 185
- `p15r_competitors`: 159
- `p16_cv_tables`: 48
- `p17_cv_tables`: 40
- `p17_folds`: 200

## Data credit & caveats
ESA/Gaia/DPAC — https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/. Repeated synthetic injections on the same cadences are correlated; source-cluster bounds are reported alongside descriptive IID values.
