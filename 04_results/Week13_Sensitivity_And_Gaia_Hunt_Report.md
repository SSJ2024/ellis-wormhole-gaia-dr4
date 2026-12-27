# Week 13 Report | Sensitivity Upgrade, Blind Validation (F13–F24), and Scaled Real Gaia DR4 Hunt (F25–F32)

> **Status:** Complete locally on branch `phase11-complete-and-phase12-prep` (not pushed or released).
> **Locks verified:** Phase 12 (`22` modules, `PROTOCOL.md` SHA-256 `9fbf9f67…`), Phase 12b (`24` modules, `ADDENDUM_P12B.md` SHA-256 `beedf029…`), and Phase 13 (`27` modules, `PROTOCOL.md` SHA-256 `923a7ccadfecb9594e3bffbb3c604f532e4a367afd0703d41374d96dec29ec9e`) all remain byte-identical and hashed strictly prior to F19–F24 holdout and F25–F32 hunt scoring.

## Executive Summary

1. **Sensitivity improved by `+57.1%` relative (`+8.82 pp`, paired cluster-bootstrap 95% CI `[+5.79, +12.12] pp`) with `0 / 1,331` non-Ellis false positives** across `1,694` untouched Galactic-prior blind validation events spanning `121` fresh Gaia DR4 cadences (`F13–F18` + `F19–F24`).
2. **Pre-registered `Go` criterion passed on fresh disjoint `F19–F24`:** `P13` recovered `29/144` (`20.14%`) vs. `P12b`'s `20/144` (`13.89%`; `+6.25 pp`, 95% CI `[+1.39, +11.81] pp`), with `0/528` non-Ellis false positives, `0` errors, and `0` unevaluable rows.
3. **Real Gaia DR4 hunt (`F25–F32`) + re-scoring (`1,054` unique real sources across `F1–F32`, `pilot`, `bulge`, `near_Iz`):** `0` candidates survived locked `P13` (`18` `P13_UW+Orbit` triggers all cleanly rejected; `0` errors, `0` unevaluable). No wormhole discovery is claimed, and no survey-wide exclusion is claimed.

---

## 1. Phase 13 Design (Tuned Strictly on Reused Phase 11 Development Data)

Diagnosing the Phase 11 Ellis attrition funnel (`368` Ellis, `2,128` non-Ellis) identified four bottlenecks addressed in new `02_code/phase13_{fitter,competitors,detector}.py` modules without altering any frozen Phase 1–12b file:

| Change | Physics / Statistical Rationale | Phase 11 Dev Effect (`p13q` pre-UW) |
|---|---|---|
| **UltraWide fitter** (`tE ∈ [5, 3000] d`, `θE ∈ [0, 100] mas`, `πE ∈ [0, 3]`) | Recovers high-`θE` and long-duration `10⁶–10⁷ km` wormholes previously clamped at `1000 d / 40 mas` | Unlocked `4` large-`θE` (`46–106 mas`) + `1` `tE=1363 d` Ellis events |
| **AGIS-only `quality_absolute_pass`** (`χ²/n ≤ 2.0`) | Drops full-sample `absolute_pass` so a single bad non-AGIS transit cannot veto a clean event, while still blocking distorted blends | Killed `2/2` non-Ellis survivors of `morph+cv5w+lovo+l2vo` |
| **`g_improvement ≥ 9` only** (drops `al_imp ≥ 9`, `ΔAL ≥ −9`) | Recovers weak-AL `10⁵–10⁶ km` wormholes with strong photometric signal; relies on CV + scan + smooth + LOVO + L2VO for astrometric integrity | Major driver of `10⁵–10⁶ km` `21 → 38` jump |
| **Warm-started 5-fold visit CV** (`null_gap ≥ 9, point_gap ≥ −9`) + drop redundant `cv5w_ablate` | Eliminates brittle 2-fold peak-drop collapse; `visit_pass + LOVO + L2VO` directly enforce visit ablation | Rescued `2969217308132908928`, `2613691906916330624`, `2036865047305638656`, etc. |
| **Scaled `scan_harmonic` (`k=2,3`, `max_width=600 d`) + fast vectorized scaled `smooth` (`max_width=250 d`)** | Fixes unscaled Powell coordinates in `scan_harmonic_fit` (mirroring Phase 12b's smooth fix); exact same `BIC ≥ 0` gate | `0 / 2,128` non-Ellis FP; `76 / 368` Ellis (`+38.2%` vs. P12b before UltraWide) |

---

## 2. Untouched Blind Validation (`F13–F18` and Fresh Disjoint `F19–F24`)

Both cohorts used `gaiadr4.ap_xp` GSP-Phot/FLAME source distance and radius posteriors, sightline-weighted Galactic disk+bulge lens priors, latitude-dependent transverse velocities, 3 throat-radius decades (`10⁴–10⁷ km`, 3 matched Ellis/point pairs), and 8 nuisance families including DPAC-like 3rd-AL-harmonic `scan_correlated_h3` (`14` events per complete stable cadence). Neither cohort was inspected during Phase 13 development.

| Cohort | Tier | Ellis Recall | Non-Ellis FP | 95% Zero-FP Upper Bound (Event / Cluster) |
|---|---|---:|---:|---:|
| `F13–F18` (`73` cadences, `1,022` events) | Wide+Orbit | `75/219` (`34.25%`) | `119/803` (`14.82%`) | — |
| `F13–F18` | P9 | `42/219` (`19.18%`) | `2/803` (`0.25%`) | — |
| `F13–F18` | P10 | `39/219` (`17.81%`) | `1/803` (`0.12%`) | — |
| `F13–F18` | P12b (locked) | `36/219` (`16.44%`) | `0/803` (`0.00%`) | `0.37%` / `4.02%` |
| **`F13–F18`** | **P13 (locked)** | **`59/219` (`26.94%`)** | **`0/803` (`0.00%`)** | **`0.37%` / `4.02%`** |
| `F19–F24` (`48` `F21–F23` cadences, `672` events) | Wide+Orbit | `44/144` (`30.56%`) | `56/528` (`10.61%`) | — |
| `F19–F24` | P9 | `22/144` (`15.28%`) | `2/528` (`0.38%`) | — |
| `F19–F24` | P10 | `21/144` (`14.58%`) | `2/528` (`0.38%`) | — |
| `F19–F24` | P12b (locked) | `20/144` (`13.89%`) | `0/528` (`0.00%`) | `0.57%` / `6.05%` |
| **`F19–F24` (Go/No-Go)** | **P13 (locked)** | **`29/144` (`20.14%`)** | **`0/528` (`0.00%`)** | **`0.57%` / `6.05%`** |
| **Combined (`121` cadences, `1,694` events)** | **P12b (locked)** | **`56/363` (`15.43%`)** | **`0/1,331` (`0.00%`)** | **`0.225%` / `2.45%`** |
| **Combined (`121` cadences, `1,694` events)** | **P13 (locked)** | **`88/363` (`24.24%`)** | **`0/1,331` (`0.00%`)** | **`0.225%` / `2.45%`** |

### Paired Source-Cluster Bootstrap (`P13 − P12b`, `10,000` Resamples)

| Cohort | Comparison | Clusters | Δ Rate (pp) | 95% CI (pp) | P(Δ > 0) |
|---|---|---:|---:|---:|---:|
| `F13–F18` | All Ellis | 73 | **`+10.50`** | `[+6.85, +14.61]` | `1.0000` |
| `F19–F24` | All Ellis | 48 | **`+6.25`** | `[+1.39, +11.81]` | `0.9899` |
| **Combined** | **All Ellis** | **121** | **`+8.82`** | **`[+5.79, +12.12]`** | **`1.0000`** |
| Combined | `10⁴–10⁵ km` | 121 | `+1.65` | `[−1.65, +4.96]` | `0.7766` |
| Combined | `10⁵–10⁶ km` | 121 | **`+14.88`** | `[+8.26, +22.31]` | `1.0000` |
| Combined | `10⁶–10⁷ km` | 121 | **`+9.92`** | `[+4.96, +15.70]` | `1.0000` |

### Non-Ellis Breakdown Across Combined `1,331` Blind Trials

| Family | N | Wide+Orbit | P13_UW+Orbit | P9 | P10 | P12 | P12b | **P13** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `double_visit_artifact` | 121 | 24 | 23 | 0 | 0 | 0 | 0 | **0** |
| `eccentric_binary` | 121 | 0 | 0 | 0 | 0 | 0 | 0 | **0** |
| `eclipse_blend` | 121 | 0 | 0 | 0 | 0 | 0 | 0 | **0** |
| `multivisit_confound` | 121 | 52 | 52 | 2 | 1 | 1 | 0 | **0** |
| `point` | 363 | 0 | 0 | 0 | 0 | 0 | 0 | **0** |
| `scan_correlated` | 121 | 39 | 41 | 2 | 2 | 0 | 0 | **0** |
| `scan_correlated_h3` | 121 | 31 | 34 | 0 | 0 | 0 | 0 | **0** |
| `variable_blend_point` | 121 | 8 | 15 | 0 | 0 | 0 | 0 | **0** |
| `visit_artifact` | 121 | 21 | 21 | 0 | 0 | 0 | 0 | **0** |

*Trade-off audit:* Zero `P12b` Ellis were lost on `F13–F18` (`0`). On `F19–F24`, `2` `P12b` Ellis were missed by `P13` (`4267966382806781824/r4_0_ellis`: `cv5w_null_gap = −0.95`; `4288966681253910656/r5_0_ellis`: marginal `l2vo_min_delta = 14.43` vs. `15.0`), outweighed by `+11` newly recovered Ellis events on `F19–F24` and `+23` on `F13–F18`.

![Phase 13 Blind Holdout Comparison](Phase13_Blind_Holdout_Comparison.png)

---

## 3. Galactic-Prior Selection Function (`n = 121` Fresh Cadences / Decade)

| Throat Radius Decade | Physically Visible | In `Wide` Bounds | In `UltraWide` Bounds | `P12b` Efficiency (`|vis`) | **`P13` Efficiency (`|vis`)** |
|---|---:|---:|---:|---:|---:|
| `10⁴–10⁵ km` | `61/121` | `120/121` | `120/121` | `2/121` (`1.65%`, `3.28%`) | **`4/121` (`3.31%`, `6.56%`)** |
| `10⁵–10⁶ km` | `100/121` | `106/121` | **`120/121`** | `33/121` (`27.27%`, `31.00%`) | **`51/121` (`42.15%`, `48.00%`)** |
| `10⁶–10⁷ km` | `114/121` | `40/121` | **`90/121` (`2.25×`)** | `21/121` (`17.36%`, `18.42%`) | **`33/121` (`27.27%`, `28.95%`)** |

![Phase 13 Selection Function](Phase13_Selection_Function.png)

---

## 4. Real Gaia DR4 Hunt (`F25–F32`) and Cross-Cohort Re-Scoring (`1,054` Unique Sources)

Because ESA anonymous TAP enforced a hard 60s execution cap on upfront `JOIN all_source_flags` queries and experienced intermittent HTTP 503 overload waves, `F25–F32` (`8` cones spanning `|b| = 12.8°–64.2°`, all `≥ 15.1°` from `F1–F24` and prior cones) were acquired via a two-stage query (`gaia_source` → `all_source_flags WHERE source_id IN (...)`). Missing/aborted cells and ingestion failures are reported explicitly and never counted as negatives.

| Cohort | Selected / Requested | Pairs | Ingested / Scored | Orig | Wide+Orbit | P13_UW+Orbit | P12b | **P13** | Errors / Uneval |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`F25–F32` Hunt** (`18/24` cells) | `274/400` | `274` | `268` (`154` uncl., `50` cls., `64` stb.) | `6` | `6` | `7` | `0` | **`0`** | `0 / 0` |
| **`F20–F24` Holdout** (`12/18` cells) | `136/216` | `136` | `133` (`46` uncl., `39` cls., `48` stb.) | `4` | `1` | `3` | `0` | **`0`** | `0 / 0` |
| `phase12` (`F13–F18` re-scored) | `188/216` | `172` | `170` | — | — | `3` | — | **`0`** | `0 / 0` |
| `phase11` (`F9–F12` re-scored) | `187/196` | `165` | `165` | — | — | `1` | — | **`0`** | `0 / 0` |
| `phase10` (re-scored) | — | — | `68` | — | — | `0` | — | **`0`** | `0 / 0` |
| `phase9` (re-scored) | — | — | `27` | — | — | `0` | — | **`0`** | `0 / 0` |
| `phase8` (re-scored) | — | — | `30` | — | — | `0` | — | **`0`** | `0 / 0` |
| `phase7` (re-scored) | — | — | `60` | — | — | `3` | — | **`0`** | `0 / 0` |
| `holdout` (re-scored) | — | — | `88` | — | — | `0` | — | **`0`** | `0 / 0` |
| `pilot` (re-scored) | — | — | `45` | — | — | `1` | — | **`0`** | `0 / 0` |
| **Total Unique Scored under `P13`** | — | — | **`1,054`** | — | — | **`18`** | — | **`0`** | **`0 / 0`** |

*Real-source attrition details:* `F20–F24` had `6` aborted catalogue cells (`F19_*`, `F20_stable`, `F24_stable`, `F24_unclassified`), `2 too_few_transits`, `1 AssertionError`; `F25–F32` had `6` transient 503/timeout catalogue cells (`F25_unclassified/classified`, `F26_unclassified/classified`, `F30_classified`, `F31_unclassified`), `3 too_few_transits`, `3 AssertionError`; `phase12` excluded `2 too_few_transits` (`3089372935251242752`, `3095656369325529600`).

### Dispositions of All `10` Fresh `F20–F32` `P13_UW+Orbit` Real Triggers
- **Bound-pinned `tE = 5.0 d, θE = 100.0 mas` (`failed_full_pre`):** `5947217717022014464` (`F25` stable, `g_imp=0.55`), `5441901002020520960` (`F29` unclassified, `g_imp=−16.5`).
- **Classified `SOLARLIKE` (`failed_full_pre`):** `6051618643870144896` (`F21` classified).
- **Single-visit spikes (`failed_visit`):** `5441741534175391872` (`F29` stable, `tE=5.0 d`), `3485309954331127808` (`F20` unclassified, `tE=5.0 d`).
- **Pure-photometry `θE = 0` or catastrophic CV (`failed_cv`):** `5442020195952487040` (`F29`, `θE=0, cv=0.00`), `5442394747161860608` (`F29`, `θE=0, cv=−0.38`), `6870533259269976576` (`F28`, `cv=−134.3`), `5442341459506260480` (`F29`, `cv=−3,759.5`).
- **High reduced χ² (`failed_quality_pre`):** `3485536664179572992` (`F20` unclassified, `χ²_G/n=2.35, χ²_AL/n=2.87`).

![Phase 13 Real Gaia Funnel](Phase13_Real_Gaia_Funnel.png)

---

## 5. Caveats & Next Steps

- **Statistical ceiling:** `0 / 1,331` non-Ellis blind flags gives a descriptive one-sided 95% upper bound of **`0.225%` per event** (`2.45%` per complete cluster across `121` clusters). Establishing `< 0.1%` requires `2,995` independent zero-flag trials (`29,956` for `< 0.01%`).
- **Incomplete cone coverage & selection limits:** The `1,054` real Gaia DR4 sources are small targeted cones (`G ∈ [15, 19]`, `|b|` mainly `≥ 5°`) — NOT a survey-wide search of the dense Galactic bulge/plane (`|b| < 5°`), where anonymous ESA TAP hit 60s caps and 503 waves. No Ellis wormhole limit or discovery claim follows from `0 / 1,054`.
- **Two-stage `F25–F32` query lacks `ap_xp` columns** (unneeded for real scoring; add `ap_xp WHERE source_id IN (...)` if reusing `F25–F32` stable cadences for future Galactic-prior injections).
- **Recommended next step:** Use authenticated ESA Gaia archive access (higher UWS execution limits) to run locked `P13` across `10⁴+` unclassified `VARIABLE/POSSIBLE` sources in the Galactic bulge/plane (`|b| < 5°`), alongside `≥ 3,000` independent non-Ellis simulation trials (including realistic real-data empirical DPAC systematics) to drive the 95% FP upper bound below `0.1%`.
