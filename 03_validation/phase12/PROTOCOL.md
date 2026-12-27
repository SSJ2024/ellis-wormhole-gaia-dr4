# Phase 12 | Locked Protocol — Multi-Competitor Nuisance Rejection & Physical Selection Function

> **STATUS: LOCKED (27 December 2026) — HASHED PRIOR TO PHASE 12 HOLDOUT ACQUISITION & SCORING.**
> Do NOT modify `02_code/phase12_competitors.py`, `02_code/phase12_detector.py`, or any threshold below once `protocol_sha256.txt` and `frozen_code.json` are generated. All numbers cited in §1 are **development-only (retrospective)** from completed Phase 11 (`2,048/2,048` calibration + `448/448` transfer); Phase 12 independent validation MUST use fresh, disjoint Gaia DR4 sky cones (`F13–F18`).

## 1. Scientific Motivation (From Completed Phase 11 Development Run)
All 18 surviving Phase 10 false flags in completed Phase 11 (`2,048/2,048` calibration across 64 clusters + `448/448` transfer across 56 clusters, `verification.json` passed) originated from four failure modes (zero survivors in `point`, `aperiodic_blend`, `eclipse_blend`, `eccentric_binary`, and `variable_blend_point`):
1. **`multivisit_confound`** (8/192 calibration, P9: 9 → P10: 8; 0/56 transfer): smooth bump + dips in G with a time-offset AL centroid.
2. **`visit_artifact`** (4/192 calibration, P9: 10 → P10: 4): single-visit cross-fit gain nomination missed high-leverage corrupted visits in all 4 survivors (`nominated_matches_corruption = False`); oracle removal dropped `wide_delta` to `0.21–7.96`.
3. **`scan_correlated`** (4/192 calibration, P9: 5 → P10: 4; 1/56 transfer, P9: 2 → P10: 1): 2nd-harmonic AL scan competitor beat Ellis on all 5 survivors (`Δχ² = −16.21` to `−277.20`).
4. **`double_visit_artifact`** (1/192 calibration, P9: 2 → P10: 1; `4533354924589336448/double_visit_artifact_0`): P10 nominated only one of the two corrupted visits (`51` of `40;51`); oracle removal of both drops `wide_delta` to `0.35`.

Development evaluation across all 88 P9 flags / 74 P10 flags ([`DEV_EVAL_REPORT.md`](DEV_EVAL_REPORT.md), [`dev_eval_scores.csv`](dev_eval_scores.csv), [`l2vo_eval_scores.csv`](l2vo_eval_scores.csv) — **NOT** an independent validation rate):
- Locked Phase 12 rule (`LOVO + L2VO + Scan BIC >= 0 + Smooth BIC >= 0`):
  - **True Ellis retained:** **55 / 56 (98.2%)** of P10 Ellis flags (54/56 in initial L2VO batch + `2975388763821074432/r6_1_ellis` verified with unanimous-visit runner-up pair `(0;1)` at `delta = 16.41`, `ellis_improvement = 204.4`). Only 1 Ellis event dropped (`transfer 1518562314012995328 r5_0_ellis`, `l2vo_min_delta = 11.60`, `−1.79%` relative to P10 / `−0.27 pp` across all 368 Ellis trials).
  - **Non-Ellis survivors:** **18 → 3 (−83.3%)**:
    - `visit_artifact`: **4 → 0** (100% eliminated; `cf_top_ellis_pull` caught 4/4)
    - `double_visit_artifact`: **1 → 0** (100% eliminated; exact pair `40;51` dropped `delta` to `0.35`, `improvement` to `2.8`)
    - `scan_correlated`: **5 → 0** (100% eliminated; Ellis min `ΔBIC = +87.94` vs scan max `−21.90`)
    - `multivisit_confound`: **8 → 3** (62.5% eliminated; remaining 3 at `smooth_ΔBIC = +19.45, +19.47, +227.40`, intentionally NOT over-tuned on Phase 11)

All Phase 1–11 tiers (`old_final_flag`, `wide_after_orbit`, `predictive_screened`, `conditional_predictive`, `influence_screened`) remain **unchanged** and preserved alongside `p12_screened`.

## 2. Locked Phase 12 Nested Gate (`p12_screened`)
Implemented in [`02_code/phase12_detector.py`](../../02_code/phase12_detector.py) and [`02_code/phase12_competitors.py`](../../02_code/phase12_competitors.py). Applied **only** as an additional tier nested within `influence_screened` (Phase 10):

1. **Multi-criterion Leave-One-Visit-Out (LOVO) leverage refit (`p12_lovo_pass`)**:
   - `LOVO_MAX_CANDIDATES = 6` distinct AGIS-quality visits nominated deterministically from:
     - `cf_top_gain`: max cross-fit `null − ellis` gain (Phase 10 pick)
     - `cf_abs_gain`: max cross-fit `|null − ellis|` gain (high-leverage saboteurs)
     - `cf_top_ellis_pull`: max cross-fit `ellis_sq_pull`
     - `is_top_gap`: max in-sample `point − ellis` gap
     - `is_top_ellis_chi2`: max in-sample `g_e + al_e`
     - `is_top_al_resid`: max in-sample `al_e`
   - Full AGIS-subset refit removing each nominated visit individually (`min_n = 25`, rank 5).
   - Require `lovo_status == 'evaluated'` and EVERY evaluable removal to preserve `delta >= 15.0` and `ellis_improvement >= 25.0`.

2. **Leave-Two-Visits-Out (L2VO) leverage refit (`p12_l2vo_pass`)**:
   - `L2VO_MAX_VISITS = 4` top distinct nominated visits → up to `C(4, 2) = 6` unordered pairs.
   - **Unanimous-visit fallback:** if all nomination criteria agree on a single visit and ≥ 2 visits exist in `conditional_predictions.csv`, append the runner-up visit ranked by descending cross-fit `ellis_sq_pull` (ties broken by ascending visit ID; tagged `cf_runnerup_ellis_pull`) so L2VO is never silently bypassed.
   - Full AGIS-subset refit removing each pair (`min_n = 25`, rank 5).
   - Require `l2vo_status == 'evaluated'` and EVERY evaluable pair removal to preserve `delta >= 15.0` and `ellis_improvement >= 25.0`.

3. **Scan-angle harmonic competitor (`p12_scan_pass`)**:
   - `SCAN_HARMONICS = (2, 3)`: fit 2nd-harmonic G + `k_al ∈ {2, 3}` AL harmonic Gaussian-enveloped models (12 parameters vs 13 for `wide_ellis`, `N = 2 * len(s.p)`).
   - Require `min(scan2_bic_minus_ellis, scan3_bic_minus_ellis) >= 0.0` (`SCAN_BIC_MIN = 0.0`).

4. **Smooth decoupled morphology competitor (`p12_smooth_pass`)**:
   - `SMOOTH_DIP_MULTIPLIERS = (1.5, 2.0)`: fit Gaussian central bump + optional symmetric side dips (`±1.5w`, `±2.0w`) + delayed Gaussian AL centroid (`delay ∈ [-2w, +2w]`, 11–13 parameters vs 13 for `wide_ellis`, `N = 2 * len(s.p)`).
   - Require `smooth_bic_minus_ellis >= 0.0` (`SMOOTH_BIC_MIN = 0.0`).

5. **Unevaluable handling & logged diagnostics**:
   - If either LOVO or L2VO has zero evaluable refits, set `p12_status = 'unevaluable'` and `p12_screened = False`; report unevaluable counts separately (never as negatives).
   - Log `delta_g`, `delta_al`, `wide_ellis_tE`, `wide_ellis_thetaE`, `wide_ellis_at_bound`, `g_chi2_per_obs`, and `al_chi2_per_obs` alongside all Phase 12 tiers. No ad-hoc `tE >= 12 d` hard cutoff.

## 3. Independent Validation Cohort (Phase 12 Holdout — Not Yet Executed)
- **Strict holdout rule:** Phase 11 cadences and trials are **development-only**. Phase 12 validation MUST use **fresh, disjoint Gaia DR4 sky cones** never selected or scored in Phases 1–11 (e.g., `F13–F18`, at least 60–120 new stable + 30–60 classified-variable + unclassified targets).
- **Physical selection function catch-up (from Phases 1–9 manuscript §9.2):**
  - Replace toy uniform priors with justified Galactic priors (`D_L`, `D_S`, `v_⊥`, blending, stellar radius distribution) and query Gaia DR4 **GSP-Phot / FLAME / external distance & radius estimates with uncertainties** (no bare inverse-parallax distances at low S/N).
  - Include realistic **scan-angle 3rd-harmonic AL + 2nd-harmonic G** nuisances (DPAC-like), **multi-visit correlated bursts**, **binary-lens / caustic-like** approximations where feasible, and **non-co-centred variable blends**.
  - Report conditional efficiency `ε(log10 R, t_E, u_0, G, AGIS fraction, n_transits)` separating: (a) physical visibility, (b) fitter-bound exclusion, (c) convergence, (d) gate passage, and (e) prediction/LOVO/L2VO evaluability.
- **Outstanding control gaps:** Retry missing cells from the original 360-control plan (178 selected / 169 scored through Phase 9) and Phase 11 `F10 classified` (0/9) using separate acquisition manifests; never silently substitute stars or count missing cells as negatives.

## 4. Predeclared Statistical Estimands & Stopping Criteria
- Paired source-cluster bootstrap (10,000 fixed-seed draws) for `P12 − P10` and `P12 − P9` on both Ellis recall and non-Ellis false-flag rate.
- **Sensitivity-loss budget:** `P12 − P10` Ellis recall loss `<= 5 pp` relative (and `<= 2 pp` absolute across all physical Ellis draws), with 95% cluster CI reported.
- Event-level and complete-cluster Clopper–Pearson intervals strictly labeled descriptive/conditional.
- **Go/No-Go for Phase 13 (1,000–3,000 target pilot search):** Only advance after fresh holdout confirms reduced nuisance flags across the 4 targeted families within the sensitivity-loss budget and yields a follow-up-compatible false-alert budget. Note: bounding an independent false-alarm rate below `0.1%` at 95% confidence with zero flags requires `N >= 2,995` independent trials (`29,956` for `0.01%`).

## 5. Reproducibility & Freeze Record
- Locked module checksums: [`03_validation/phase12/frozen_code.json`](frozen_code.json) (includes `phase12_competitors.py`, `phase12_detector.py`, and all 20 inherited Phase 1–11 modules).
- Locked protocol checksum: [`03_validation/phase12/protocol_sha256.txt`](protocol_sha256.txt).
- Preserve all raw/derived Gaia products, draw CSVs, compressed injection arrays, per-visit LOVO & per-pair L2VO detail tables, score shards, and audit JSONs under a versioned release archive (`v0.12.0`).
