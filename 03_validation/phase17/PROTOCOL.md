# Phase 17 — Trend-Baseline Predictive Identifiability & Sky-Disjoint Validation

Parent `main`: `ebe843c` (`v0.16.0`). All Phase 1–16 frozen modules, protocols,
archives, and NO-GO verdicts remain strictly immutable and unchanged.

## Missing historical evidence (recorded honestly)
The original Antigravity Phase 15 A/B archives and witness
`4700349128558770560` (F41) were checked across the repository, GitHub
releases/PRs/issues, Google Drive, and Gmail on 2026-12-28 and remain
externally unavailable. Do not claim F41 has been tested or resolved.

## Root cause diagnosed from Phase 16 (development evidence)
1. Locked Phase 16 residual false flag `3096079956177547008/r4_point` is an
   ordinary point lens (`tE = 10.30 d`, `u0 = -1.85`, `piE = 1.82`,
   `thetaE = 9.82 mas`, max injected G ratio `1.0004`, AL blips `0.57–0.82 mas`)
   injected onto a real `SOLARLIKE` variable star exhibiting a smooth ~1%
   quadratic dimming drift in G (`poly2` G-only `chi2` drops from `63.71` to
   `26.94` on the *uninjected* star).
2. Because `P13b`/`P15R`/`P16` constrain the `point` competitor to a constant
   `G` baseline (`mag >= 1`), `point` cannot absorb the smooth dimming drift,
   whereas `ellis` absorbs it via its `u ~ 1.5–2.5` demagnification wings
   (`q_g_improvement = 38.75`, fitted `ellis_mag` in `[0.9882, 0.9998]`). A
   65,536-sample Sobol `point` search with constant `G` baseline therefore
   chased the bright edge at `t=1915` instead of the AL signal at `t=2859–3011`.
3. Separately, the earlier Phase 17 boundary-flag prototype
   (`03_validation/phase16/boundary_development/PROTOCOL.md`) conflated the
   physically interior rectilinear-motion limit `piE == 0` with artificial
   parameter caps, discarding 34–37% of genuine Ellis recoveries (`63 -> 41` on
   archive, `38 -> 24` on `R01–R05`).

## Frozen Phase 17 detector rule (frozen BEFORE acquiring/scoring `Q01–Q06`)
Start from the unchanged strict Phase 16 decision (`p13b_strict_screened` AND
`p15r_strict_screened` AND `p16_screened`). Never promote any rejection.

For each P16-screened event, fit a **`point_trend`** competitor: ordinary
point-lens lensing in both `G` and `AL` plus a smooth quadratic `G` stellar
baseline (`b0 + b1*tn + b2*tn^2`, where `tn` maps `[min(tp), max(tp)]` to
`[-1, +1]`), using identical physical bounds to Phase 13 `UltraWide`
(`tE in [5, 3000] d`, `|u0| in [0.02, 3.0]`, `piE in [0, 3.0]`,
`thetaE in [0, 100] mas`, `source_fraction in [0.2, 1.0]`).

- Conditional visit-balanced 5-fold cross-validation: all observed AGIS `G` is
  conditioned on; each fold accepts ONLY training-fold `AL` values for grid
  ranking, initialization, optimization, `thetaE`, and linear astrometric
  nuisance projection. Held-out `AL` never enters fitting.
- Optimizer starts: warm starts from P16's training-only fold parameters at
  `(piE_0, 0.05, 1.0)` plus the top 4 diverse basins from a deterministic
  **AL-only** rectilinear grid (`GRID_DURS`, `GRID_IMPS`, both impact signs)
  so smooth `G` variability never blinds the optimizer to `AL`-supported point
  lenses.
- Equal-visit proxy weighting `sqrt(n_transits_in_visit)` matches Phase 16; raw
  `AL` uncertainties are retained for held-out squared pulls.
- Decision rule (exact same Phase 16 criterion, zero newly tuned thresholds):
  sum of per-visit mean `(point_trend_sq_pull - ellis_sq_pull)` AND its value
  after removing the single most supportive visit must both exceed `EPS = 1e-9`
  against P16's constant-baseline `ellis` fold predictions. Otherwise status is
  `ambiguous`.
- Semantic boundary classification (`classify_point_bound`) is recorded as
  diagnostic metadata, separating `pie_zero_limit` (`piE == 0`) from
  `artificial_cap` (`tE`, `|u0|`, `piE_hi`, `thetaE_hi`) and `t0_edge`. It is
  NOT used as a blunt rejection rule.
- Errors, missing folds, nonfinite outputs, and rank-deficient folds never pass
  silently (`p17_status = 'error' | 'unevaluable'`).

## Pre-registered blind validation cohort (`Q01–Q06`)
Six brand-new 2-degree sky cones, all `>= 20.6 deg` from every prior cone
(`F1–F36`, `R01–R06`, `pilot`, `dev_ac`, `bulge`, `near_Iz`) and `>= 25 deg`
from one another, spanning disk, mid-latitude, and halo:

- `Q01`: `(240.0, -65.0)` — low-lat (`l=321.2, b=-9.1`)
- `Q02`: `(100.0, 0.0)` — low-lat (`l=211.6, b=-2.5`)
- `Q03`: `(70.0, 5.0)` — mid-lat (`l=191.8, b=-26.2`)
- `Q04`: `(330.0, 20.0)` — mid-lat (`l=77.0, b=-27.2`)
- `Q05`: `(190.0, 5.0)` — high-lat (`l=295.4, b=+67.7`)
- `Q06`: `(200.0, 60.0)` — high-lat (`l=116.4, b=+56.8`)

Target selection per cone (minimal-column equivalent ADQL query, no `LEFT JOIN
ap_xp` to avoid TAP aborts, exact same selection filters and `random_index`
ordering as Phase 13b/16): 8 `stable`, 4 `unclassified` variable, 4
`classified` variable (non-`MICROLENSING`) = `96` targets total. Preserve all
selection outcomes, DataLink failures, and ingest statuses. Never substitute
targets based on scores.

SHA-256 keyed RNG namespace: `phase17-blind-draws-20261228-v1`.
Each paired, ingested, previously unseen `Q01–Q06` source receives **19 frozen
trials**:
- `observed` (uninjected real Gaia DR4 source; checks real false-flag rate)
- `r4_ellis`, `r5_ellis`, `r6_ellis` (3 Ellis signal decades)
- `r4_point`, `r5_point`, `r6_point` (3 matched canonical point lenses)
- `point_r4_quad_drift` (adversarial: `r4_point` + smooth quadratic G drift, ±0.5–3%)
- `point_r4_cubic_drift` (adversarial OOD: `r4_point` + smooth cubic G drift, ±0.5–3%)
- `point_r4_sin_spot` (adversarial OOD: `r4_point` + slow sinusoidal spot modulation, `P in [200, 1800] d`, amp 0.5–3%)
- `point_r5_high_piE` (adversarial: short high-parallax point lens, `tE in [7, 25] d`, `|u0| in [1.0, 2.0]`, `piE in [1.2, 2.8]`, `thetaE in [2, 20] mas`)
- `point_r5_scan3` (compound: point lens + 3rd AL scan harmonic)
- `eclipse_blend` (canonical)
- `multivisit_confound` (canonical)
- `multivisit_replica` (extra)
- `asym_multivisit`, `asym_multivisit_scan`, `multivisit_common_visit`, `photocentre_blend` (novel stress)

All draws, protocol, and detector modules are SHA-256 locked in
`03_validation/phase17/blind/LOCK.sha256` strictly BEFORE scoring begins.

## Development replay (explicitly NOT blind)
Separately report retrospective Phase 17 replay on Phase 14 (`F28`), Phase 15R
witnesses (`1240774201653591168`, `6870643897628482560`), Phase 16 archive
(`3,600` trials), Phase 16 fresh `R06` (`210`), Phase 16 fresh `R01–R05` (`910`),
and uninjected scoring on `phase16_fresh` (`80` existing + `10` completed
`R03/R04` addendum = `90` real Gaia DR4 sources). Never pool retrospective
replays with the fresh `Q01–Q06` blind cohort.

## Pre-registered Gates

### Technical Gate (`PASS` requires ALL conditions)
1. `unit_tests_pass`: Phase 10, 12, 13, 15, 16, 17-boundary, and 17 tests pass.
2. `dev_witnesses_rejected`: Phase 14 `F28`, both Phase 15R multivisit witnesses,
   and Phase 16 `3096079956177547008/r4_point` all rejected / abstain.
3. `blind_complete`: 100% of locked eligible `Q01–Q06` trials scored (`0` missing).
4. `zero_errors_unevaluable`: `0` errors and `0` unevaluable trials in `Q01–Q06`.
5. `zero_synthetic_non_ellis_flags`: `0` Phase 17 flags on all synthetic
   non-Ellis trials in `Q01–Q06` (including all 4 new adversarial families).
6. `zero_uninjected_real_flags`: `0` unconfirmed Phase 17 flags on `Q01–Q06`
   `observed` trials (or independent physical investigation documented).
7. `nonzero_stable_and_variable_ellis`: `> 0` Ellis recoveries in both
   `stable` and variable (`classified`/`unclassified`) strata of `Q01–Q06`.
8. `retain_half_p16_ellis`: Phase 17 retains `>= 50%` of Phase 16's Ellis
   recoveries on `Q01–Q06` (and strictly beats the old `piE == 0`-penalized
   boundary prototype on development archive).
9. `integrity_audit_pass`: 100% of `.npz` injection arrays independently
   reconstructed (`rtol=1e-8, atol=1e-8`) and 100% of fold predictions and
   squared-pull gaps independently verified.

### Survey Scale-Up Gate (`GO` for 10,000-source hunt requires ALL conditions)
1. `technical_gate_pass`: Technical Gate is `PASS`.
2. `source_level_rate_bound_0p1pct`: `>= 2,995` independent, exchangeable,
   real/fresh zero-flag source controls establishing exact one-sided 95%
   binomial upper bound `1 - 0.05^(1/N) < 0.001` (0.1%). Repeated injections
   on the same cadence do NOT count as independent sources.
3. `original_A_resolved`: Original Antigravity Phase 15 A/B archives and F41
   witness `4700349128558770560` recovered, verified, and tested.
4. `external_followup_plan`: Matched OGLE/MOA/KMTNet/Rubin crossmatch protocol
   established for any real candidate before discovery claims.

## Data credit & redistribution
ESA/Gaia/DPAC — https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/
No confirmed astrophysical wormhole or survey-wide exclusion is claimed.
