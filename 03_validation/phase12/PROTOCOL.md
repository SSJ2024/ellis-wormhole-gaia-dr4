# Phase 12 | Proposed Protocol — Multi-Competitor Nuisance Rejection & Physical Selection Function

> **STATUS: DRAFT (NOT YET LOCKED / NOT HASHED).**
> Do NOT acquire new Phase 12 prospective Gaia DR4 sources or claim prospective validation until thresholds are finalized, frozen, and SHA-256 hashed (`protocol_sha256.txt`) prior to running any Phase 12 holdout scoring. Any numbers explored on Phase 11 conditional flags are **development-only (retrospective)**.

## 1. Scientific Motivation (From Completed Phase 11)
All 18 surviving Phase 10 false flags in the **completed** Phase 11 run (`2,048/2,048` calibration across 64 clusters + `448/448` transfer across 56 clusters, `verification.json` passed) originated from four failure modes (zero survivors in `point`, `aperiodic_blend`, `eclipse_blend`, `eccentric_binary`, and `variable_blend_point`):
1. **`multivisit_confound`** (8/192 calibration, P9: 9 → P10: 8; 0/56 transfer): smooth bump + dips in G with a time-offset AL centroid.
2. **`visit_artifact`** (4/192 calibration, P9: 10 → P10: 4): single-visit cross-fit gain nomination missed high-leverage corrupted visits in all 4 survivors (`nominated_matches_corruption = False`); oracle removal dropped `wide_delta` to `0.21–7.96`.
3. **`scan_correlated`** (4/192 calibration, P9: 5 → P10: 4; 1/56 transfer, P9: 2 → P10: 1): 2nd-harmonic AL scan competitor beat Ellis on all 5 survivors (`Δχ² = −16.21` to `−277.20`).
4. **`double_visit_artifact`** (1/192 calibration, P9: 2 → P10: 1; `4533354924589336448/double_visit_artifact_0`): P10 nominated only one of the two corrupted visits (`51` of `40;51`); oracle removal of both drops `wide_delta` to `0.35`.

Retrospective development evaluation ([`DEV_EVAL_REPORT.md`](DEV_EVAL_REPORT.md), [`dev_eval_scores.csv`](dev_eval_scores.csv), all 88 P9 flags / 74 P10 flags — **NOT** an independent validation rate):
- Combined `LOVO + Scan BIC >= 0 + Smooth BIC >= 0` retained **56/56 (100.0%)** true Ellis P10 flags and cut non-Ellis P10 survivors from **18 → 4 (−77.8%)**: `visit_artifact` **4 → 0**, `scan_correlated` **5 → 0**, `multivisit_confound` **8 → 3**, `double_visit_artifact` **1 → 1**.
- Observed margins on the 56 true Ellis P10 flags vs caught nuisance survivors:
  - `lovo_min_delta`: Ellis min **`+16.37`** vs `visit_artifact` max **`+7.96`** (`cf_top_ellis_pull` caught all 4/4).
  - `scan_best_bic_minus_ellis`: Ellis min **`+87.94`** (median `+2,979`) vs `scan_correlated` max **`−21.90`** (>109-point separation).
  - `smooth_bic_minus_ellis`: Ellis min **`+10.90`** (median `+246.5`) vs 3 surviving `multivisit_confound` (`+19.45, +19.47, +227.40`) and 1 `double_visit_artifact` (`+2.35`).
- Follow-up ideas before locking Phase 12: evaluate **leave-two-visits-out (L2VO)** on the top-2 nominated leverage visits (targeting `double_visit_artifact`) and check whether a slightly more flexible smooth morphology model (e.g., variable dip spacing / separate G & AL widths) improves `multivisit_confound` separation without hurting Ellis recall.

All Phase 1–11 tiers (`old_final_flag`, `wide_after_orbit`, `predictive_screened`, `conditional_predictive`, `influence_screened`) remain **unchanged** and preserved alongside any new Phase 12 prioritization tier.

## 2. Proposed Phase 12 Nested Gate (`p12_screened`)
Applied **only** as an additional tier nested within `influence_screened` (Phase 10), keeping every prior label intact:

1. **Multi-criterion Leave-One-Visit-Out (LOVO) leverage refit (`lovo_pass`)** (`02_code/phase12_competitors.py:lovo_leverage_screen`):
   - Nominate up to 6 distinct visits from the AGIS-quality subset using purely data-driven criteria:
     - `cf_top_gain`: max cross-fit `null − ellis` gain (Phase 10 pick)
     - `cf_abs_gain`: max cross-fit `|null − ellis|` gain (high-leverage saboteurs)
     - `cf_top_ellis_pull`: max cross-fit `ellis_sq_pull`
     - `is_top_gap`: max in-sample `point − ellis` gap
     - `is_top_ellis_chi2`: max in-sample `g_e + al_e`
     - `is_top_al_resid`: max in-sample `al_e`
   - Perform full AGIS-subset refits removing each nominated visit individually (`min_n = 25`, rank 5).
   - Require every evaluable removal to preserve `delta >= 15` and `ellis_improvement >= 25`. Record unevaluable subsets separately (never as negatives).

2. **Scan-angle harmonic competitor (`scan_pass`)** (`02_code/phase12_competitors.py:scan_harmonic_fit`):
   - Fit 2nd-harmonic G + `k_al ∈ {2, 3}` AL harmonic Gaussian-enveloped models (12 parameters vs 13 for `wide_ellis`).
   - Proposed rule (to be finalized after Phase 12 development check and locked before holdout): require `min(scan2_bic_minus_ellis, scan3_bic_minus_ellis) >= τ_scan` (candidate default `τ_scan = 0.0`, or raw `Δχ²` margin to be justified on dev trade-off between Ellis recall loss and scan rejection).

3. **Smooth decoupled morphology competitor (`smooth_pass`)** (`02_code/phase12_competitors.py:smooth_decoupled_fit`):
   - Fit Gaussian central bump + optional symmetric side dips (`±1.5w`, `±2.0w`) + delayed Gaussian AL centroid (`delay ∈ [-2w, +2w]`, 11–13 parameters).
   - Proposed rule (to be finalized on dev and locked before holdout): require `smooth_bic_minus_ellis >= τ_smooth` (candidate default `τ_smooth = 0.0`, checking recall impact on true Ellis events carefully before freezing).

4. **Optional channel-coherence / non-parametric diagnostics (logged, NOT hard cuts unless pre-registered):**
   - Log `delta_g`, `delta_al`, `wide_ellis_tE`, `wide_ellis_thetaE`, `wide_ellis_at_bound`, and `g_chi2_per_obs` / `al_chi2_per_obs` alongside all Phase 12 tiers. Do NOT add an ad-hoc `tE >= 12 d` hard cutoff (which would blind the survey to genuine short-duration Ellis throats).

## 3. Independent Validation Cohort (To Freeze Before Execution)
- **Strict holdout rule:** Phase 11 cadences and trials are **development-only** for tuning `τ_scan` and `τ_smooth`. Phase 12 validation MUST use **fresh, disjoint Gaia DR4 sky cones** never selected or scored in Phases 1–11 (e.g., F13–F18, at least 60–120 new stable + 30–60 classified-variable + unclassified targets).
- **Physical selection function catch-up (from Phases 1–9 manuscript §9.2):**
  - Replace toy uniform priors with justified Galactic priors (`D_L`, `D_S`, `v_⊥`, blending, stellar radius distribution) and query Gaia DR4 **GSP-Phot / FLAME / external distance & radius estimates with uncertainties** (no bare inverse-parallax distances at low S/N).
  - Include realistic **scan-angle 3rd-harmonic AL + 2nd-harmonic G** nuisances (DPAC-like), **multi-visit correlated bursts**, **binary-lens / caustic-like** approximations where feasible, and **non-co-centred variable blends**.
  - Report conditional efficiency `ε(log10 R, t_E, u_0, G, AGIS fraction, n_transits)` separating: (a) physical visibility, (b) fitter-bound exclusion, (c) convergence, (d) gate passage, and (e) prediction/LOVO evaluability.
- **Outstanding control gaps:** Retry missing cells from the original 360-control plan (178 selected / 169 scored through Phase 9) and Phase 11 `F10 classified` (0/9) using separate acquisition manifests; never silently substitute stars or count missing cells as negatives.

## 4. Predeclared Statistical Estimands & Stopping Criteria
- Paired source-cluster bootstrap (10,000 fixed-seed draws) for `P12 − P10` and `P12 − P9` on both Ellis recall and non-Ellis false-flag rate.
- Require sensitivity-loss budget to be declared upfront (e.g., `P12 − P10` Ellis recall drop `<= 5 pp` point estimate with 95% cluster CI reported).
- Event-level and complete-cluster Clopper–Pearson intervals strictly labeled descriptive/conditional.
- **Go/No-Go for Phase 13 (1,000–3,000 target pilot search):** Only advance after fresh holdout shows substantial nuisance reduction across all 3 failure modes and an explicit per-source false-alert budget compatible with follow-up vetting. Note: bounding an independent false-alarm rate below `0.1%` at 95% confidence with zero flags requires `N >= 2,995` independent trials (`29,956` for `0.01%`).

## 5. Reproducibility & Archiving Requirements
Before running any Phase 12 holdout scoring:
1. Freeze `02_code/phase12_*.py` and record SHA-256 hashes in `03_validation/phase12/frozen_code.json`.
2. Finalize this protocol, remove DRAFT banner, and write `03_validation/phase12/protocol_sha256.txt`.
3. Preserve all raw/derived Gaia products, draw CSVs, compressed injection arrays, per-visit LOVO tables, score shards, and audit JSONs under a versioned release archive (`v0.12.0`).
