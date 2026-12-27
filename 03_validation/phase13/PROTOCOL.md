# Phase 13 Protocol | Sensitivity-Improved Ellis Wormhole Detector (Locked Prior to F19–F24)

> **STATUS: LOCKED (27 December 2026) — FROZEN AND SHA-256 HASHED PRIOR TO ANY F19–F24 HOLDOUT OR F25–F32 REAL GAIA DR4 HUNT QUERY OR SCORING.**
> All frozen Phase 1–12b modules, protocols, and checksums remain **byte-identical**. Both locked `p12b_screened` and locked `p13_screened` will be evaluated blindly side-by-side on the exact same draws in fresh disjoint cones `F19–F24`.

## Motivation (Development-Only Findings on Completed Phase 11 — NOT Independent Rates)
On Phase 11 (`368` Ellis, `2,128` non-Ellis, reused strictly as development data):
- **UltraWide bounds:** `56/368` Ellis had `true_tE > 1000 d` and `22/368` had `true_thetaE > 40 mas`; raising bounds to `tE ∈ [5, 3000] d` and `θE ∈ [0, 100] mas` recovered `4` large-`θE` (`46–106 mas`) Ellis events and `1` `tE = 1363 d` event that previously failed `wide` bounds.
- **AGIS-only absolute `χ²/n` + G-channel + 5-fold warm-start CV + scaled scan/smooth (`p13q`):**
  - Across all `242/242` `quality_absolute_pass=True` `wide_after_orbit` Phase 11 events (no UltraWide yet):
    - **P10:** Ellis `56/368` (`10⁵–10⁶ km`: `21`, `10⁶–10⁷ km`: `35`), non-Ellis `18/2,128`.
    - **P12b:** Ellis `55/368` (`14.95%`), non-Ellis `0/2,128`.
    - **P13q:** Ellis **`76/368` (`20.65%`, `+38.2%` vs P12b; `10⁵–10⁶ km`: `38` — `+81.0%`, `10⁶–10⁷ km`: `38`)**, non-Ellis **`0/2,128`**.
  - Two prior P10 Ellis dropped marginally (`4057309992298324736/r6_0_ellis`: `smooth_bic = −0.91`; `4534782636130735488/r6_0_ellis`: `cv5w_null_gap = 7.92`).
  - Two non-Ellis that passed `morph + cv5w + lovo + l2vo` failed `quality_absolute_pass`, confirming AGIS reduced `χ²/n ≤ 2.0` must be retained.

## Locked Phase 13 Rules (`02_code/phase13_{fitter,competitors,detector}.py`)
1. **UltraWide Fitter (`UltraWide`):** `tE ∈ [5, 3000] d` (`DUR_UW = [7, 15, 30, 60, 110, 200, 350, 500, 750, 1000, 1500, 2500, 3000]`), `θE ∈ [0, 100] mas`, `πE ∈ [0, 3]`, `frac ∈ [0.2, 1.0]`, warm-started from `old` (+ `wide` when available), `max_nfev=160`, `n_seeds=3` (+ opposite sign of top 2).
2. **Pre-Screen Gates:**
   - `p13_uw_ellis_flag`: `delta ≥ 15.0` AND `ellis_improvement ≥ 25.0`.
   - `p13_uw_robust_flag`: leave-1-transit-out refit preserves `delta ≥ 15.0` AND `ellis_improvement ≥ 25.0`.
   - `p13_uw_final_flag`: `Dips` competitor `dip_chi2 − ellis_chi2 ≥ 15.0`.
   - `p13_uw_after_orbit`: `Orbit` competitor `orbit_chi2 − ellis_chi2 ≥ 15.0`.
   - `p13_conv_pass`: `conv_bic ≥ ellis_bic` (`k = 13`).
   - `p13_q_initial`: AGIS-only UltraWide refit satisfies `delta ≥ 15.0` AND `ellis_improvement ≥ 25.0`.
   - `p13_q_abs_pass`: AGIS-only `g_chi2/n ≤ 2.0` AND `al_chi2/n ≤ 2.0` (full-sample `absolute_pass` dropped).
   - `p13_g_ch_pass`: `g_improvement ≥ 9.0` AND `quality_g_improvement ≥ 9.0` (`al_improvement ≥ 9` and `delta_al ≥ −9` dropped).
   - `p13_visit_pass`: removing top in-sample AGIS `gap` visit preserves `delta ≥ 15.0` AND `ellis_improvement ≥ 25.0`.
3. **Warm-Started 5-Fold Visit Cross-Fit (`p13_cv_pass`):**
   - Round-robin across sorted unique AGIS visits into `K = min(5, n_visits)` folds (`train_al` ≈ 80%, all quality `G` allowed), warm-started from full AGIS UltraWide optimum.
   - Pass iff `p13_cv_null_gap ≥ 9.0` AND `p13_cv_point_gap ≥ −9.0`. Redundant `influence_ablation_pass` removed.
4. **Scaled Scan-Harmonic & Smooth Morphology Competitors (`BIC ≥ 0.0`):**
   - `scan_harmonic_scaled_fit` for `k_al ∈ {2, 3}`, normalized `(t0 − t_mid)/50, log(w) − log(60)`, Nelder-Mead → Powell, `max_width = 600.0 d`: `min(bic_minus_ellis) ≥ 0.0`.
   - `smooth_decoupled_scaled_fast` (`dip_multipliers = (1.5, 2.0)`, `max_width = 250.0 d`, identical model family to Phase 12b): `bic_minus_ellis ≥ 0.0`.
5. **Warm-Started UltraWide Leverage-Aware Visit Ablations:**
   - `LOVO` (`max_candidates = 6`) and `L2VO` (`max_visits = 4`, up to 6 pairs with `cf_runnerup_ellis_pull` fallback) nominated from `cv5w` out-of-sample predictions + AGIS in-sample evidence.
   - Every evaluable subset refit must satisfy `delta ≥ 15.0` AND `ellis_improvement ≥ 25.0`. Unevaluable subsets set `p13_status = 'unevaluable'` and are never counted as negatives.

## Pre-Registered Blind Validation & Go/No-Go Criteria (F19–F24 → F25–F32)
1. **Fresh disjoint holdout (`F19–F24`):** six `2°` cones (`≥ 17.3°` from all `F1–F18`, `pilot`, `dev`, `bulge`, `near_Iz`), `LEFT JOIN gaiadr4.ap_xp`, Galactic priors across `10⁴–10⁷ km` (3 matched Ellis/point pairs + 8 nuisance families including `scan_correlated_h3` = 14 events per complete stable cadence).
2. **Go Criteria to run the scaled real Gaia DR4 hunt (`F25–F32`) under `p13_screened`:**
   - `P13` Ellis recall on `F19–F24` strictly exceeds `P12b` Ellis recall (paired cluster-bootstrap point estimate `> 0`; report exact 95% CI).
   - `P13` produces **`0` non-Ellis false positives** across all `F19–F24` blind non-Ellis trials (including `scan_correlated_h3`).
   - `0` error/crash states (`p13_status == 'error'`); any `unevaluable` rows counted separately.
3. **Fallback / No-Retune Discipline:** If `P13` produces any false positive on `F19–F24`, DO NOT retune silently on `F19–F24`; report the honest outcome and either fall back to locked `P12b` for `F25–F32` or declare No-Go for `P13`.
4. **Statistical Honesty:** Zero flags across `N` independent trials supports only a descriptive one-sided 95% upper bound `1 − 0.05^(1/N)` — never a claim of wormhole discovery or survey-wide exclusion.
