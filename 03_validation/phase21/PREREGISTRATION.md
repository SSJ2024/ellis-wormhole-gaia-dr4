# Phase 21 Pre-Registration — Detector v3 (Dimming-Aware, Anti-Dead-Gradient Joint Detector)

- **Status:** FROZEN PRIOR TO BLIND VALIDATION LOCK & REAL-SAMPLE EVALUATION
- **Timestamp (UTC):** 2026-12-29T03:40:00Z
- **Namespace:** `phase21-fresh-blind-20261229-v3`
- **Config file:** `03_validation/phase21/phase21_config.json`
- **Prior frozen phases:** Phases 1–20 (`v0.20.0`, commit `118e967`, PRs #12–#13) remain strictly unmodified.
- **v0.20.0 release asset check:** Attempted uploading `archives/v0.20.0/SHA256SUMS_v0.20.0.txt` to release `v0.20.0`; failed with `HTTP 401: Bad credentials` on `uploads.github.com` (same remote proxy limitation documented in Phase 20). All 36 v0.20.0 archive files remain intact in-repo under `archives/v0.20.0/`.

## 1. Phase 20 Blind-Miss Audit Summary (`03_validation/phase21/audit/`)

Per-injection exact oracle-vs-fitter audit across **all 448 Phase 20 blind Ellis trials** (all **SIMULATED injections on real Gaia DR4 + OGLE-IV + KMTNet cadences**, NOT real-sky detections) plus summary noise diagnostics on **real-sky** `BWSB G <= 18.0` (`N = 613`) and `DEV` background controls:

- **Primary root causes across all 4 Phase 20 blind Ellis suites (`378` misses out of `448` trials):**
  - **`orig_p19_benchmark_64` (`25/64` hit, `39` misses; `th10: 20/32`, `th4: 5/32`):**
    - `al_snr_agis_excess_noise`: **14/39 (35.9%)** (`10` at `th4`, `4` at `th10`)
    - `al_snr_intrinsic_small_thetaE_or_u0`: **5/39 (12.8%)** (`5` at `th4`)
    - `cv_*` (`marginal_al_snr` 4, `model_or_fold_instability` 3, `single_visit` 1): **8/39 (20.5%)**
    - `trend_degeneracy_equal_freedom`: **4/39 (10.3%)**
    - `al_noise_fluctuation_down`: **3/39 (7.7%)**
    - `trend_bic_anti_drift_veto` **1**, `al_joint_param_or_chirality_loss` **1**, `lovo_single_visit_al_concentration` **1**, `failed_ground_single_night` **1**, `competitor_confusion` **1**
  - **`fresh_benchmark` (`34/96` hit, `62` misses; `th10: 26/48`, `th4: 8/48`):**
    - `al_snr_agis_excess_noise`: **17/62 (27.4%)** (`9` at `th4`, `8` at `th10`)
    - `al_snr_intrinsic_small_thetaE_or_u0`: **11/62 (17.7%)** (`10` at `th4`, `1` at `th10`)
    - `cv_*` (`model_or_fold_instability` 9, `marginal_al_snr` 5): **14/62 (22.6%)**
    - `lovo_*` (`noise_or_refit` 4, `single_visit` 1): **5/62 (8.1%)**
    - `residual_gof_background_or_fit`: **5/62 (8.1%)**
    - `al_noise_fluctuation_down`: **3/62 (4.8%)**
    - `al_joint_param_or_chirality_loss`: **2/62 (3.2%)**, `sampling_cadence_missing_wing` **2**, `low_ellis_vs_point_dchi2` **1**, `fit_failure_optimizer` **1**, `trend_degeneracy_equal_freedom` **1**
  - **`fresh_sensitivity_grid` (`9/192` hit, `183` misses):**
    - `fit_failure_optimizer`: **53/183 (29.0%)** (`51/53` also had `snr2_al_cal < 9`, `34/53` at short `tE = 15–30 d`; `16/53` had `fit_gap_total > 15`, max `+814.3`)
    - `al_snr_intrinsic_small_thetaE_or_u0`: **51/183 (27.9%)**
    - `peak_ratio_gate_dimming_dominated`: **20/183 (10.9%)** + `peak_ratio_gate_gaia_dimming`: **7/183 (3.8%)** = **27/183 (14.8%)**
    - `phot_snr_gaia_low`: **12/183 (6.6%)**, `cv_*` **9**, `al_snr_agis_excess_noise` **8**, `trend_eq` **7**, `al_noise_fluctuation_down` **4**, `low_ellis_vs_point` **3**, `lovo` **2**, `missing_wing` **2**, `phot_gaia_other` **2**, `gof` **1**, `no_gaia_visit` **1**, `trend_bic` **1**
  - **`fresh_signal_in_overlap` (`2/96` hit = `2.08%`, `94` misses — Phase 20 non-improvement vs P19 `6/180 = 3.33%`):**
    - `peak_ratio_gate_dimming_dominated`: **26/94 (27.7%)** — in total **43/44** `failed_ground_brightening` misses ALREADY passed `dchi2_ground_null >= 16.0` AND `dchi2_phot_null >= 50.0` (`40/44` even passed `dchi2_ground_null >= 50.0`, `12/44` passed `dchi2_AL_null >= 9.0`, and `10/44` passed `dchi2_joint_point >= 25.0`!), rejected solely by `peak_ratio_ground < 1.010` on dimming-dominated wide-`|u0|` (`med |u0| = 1.43`) Ellis curves!
    - `fit_failure_optimizer`: **25/94 (26.6%)** (`17` failed `ground_brightening`, `6` `gaia_brightening`, `2` `al_wobble`; `21/25` had `snr2_al_cal < 9`, `3` had `fit_gap_total > 15`)
    - `al_snr_intrinsic_small_thetaE_or_u0`: **20/94 (21.3%)**, `al_snr_agis_excess_noise` **5**, `trend_eq` **5**, `gof` **3**, `cv_*` **3**, `competitor` **2**, others **5**
- **Two critical engineering/physics defects uncovered by the audit:**
  1. **Sign error in photometric excursion gate for wide-`|u0|` Ellis wormholes:** Weak-field Ellis magnification hits a **4.22% dimming minimum at `u = 1.671`** (`lens.checks()`). Requiring positive *brightening* (`max(ratio) >= 1.010` ground, `>= 1.005` Gaia G) and core `u < 1.2` discards the defining physical dimming trough on moderate/high-`|u0|` Galactic-prior events (`43/44` overlap ground-gate misses; `27/192` grid misses).
  2. **`ReLU` `thetaE = 0` dead-gradient trap & chirality lock-in (`20.3%–36.5%` sign flips):** In `fit_physical_v2`, clipping `thetaE = max(0, (k_vec . ya) / ||k_vec||^2)` creates an identically zero astrometric gradient wrt `phi` whenever a seed or opposite-chirality (`-u0`) warm start enters `k_vec . ya <= 0`. Severe proof: `4057348196018425856 p20_bench_th10` (`or_dchi2_al_lin = 98.5`, full `dchi2_AL = 67.9`) collapsed to `thetaE = 0.000` in **5/5 CV folds**; `4057372316535019776 sens_bench_th4` (`dchi2_AL = 25.7`) also collapsed to `thetaE = 0.000` in **5/5 CV folds**.
- **Noise-model covariance audit (real-sky `DEV`, `N = 76` with `e_agis > 0`):** Diagonal `hypot(sigma_formal, 0.15, e_agis)` is strictly better calibrated (`med red_chi2_AL = 1.174`, `e_ag > 0.4: 1.206`) than block-GLS (`1.330`, `e_ag > 0.4: 1.913`) and uncalibrated raw errors (`2.166`, `e_ag > 0.5: 10.482`). Real-sky `BWSB G <= 18.0` (`N = 613`): `med raw red_chi2_AL = 2.007` -> `cal = 1.050`, `trim = 0.571` (vs standard Normal 90%-trimmed `0.583`). **Therefore `agis_source_excess_noise` MUST be retained** (removing it would fabricate false astrometric wobbles).

## 2. Detector v3 Changes (`02_code/phase21_models.py`, `02_code/phase21_detector.py`)

**ZERO significance-threshold loosening.** Every Phase 20 statistical threshold and anti-confound safeguard is **strictly unchanged**: `dchi2_phot_null >= 50.0`, `dchi2_ground_null >= 16.0`, `dchi2_G_null >= 9.0`, `dchi2_AL_null >= 9.0`, `thetaE >= 0.3 mas`, FWER `dchi2_joint_point >= max(25.0, 2 ln(884/0.01)) = 25.0`, global 90%-trimmed `red_chi2 <= 2.5`, localized in-event `red_chi2 <= 2.5`, equal-freedom `ellis_trend vs point_trend >= 25.0`, anti-drift `BIC >= 10.0`, survey non-contradiction `>= -4.0`, single-night ground deletion `> 0.0`, all 7 competitors (`BIC_ref >= 10.0`), zero-leakage 5-fold bimodal conditional AL CV (`cv_eps = 1e-9`), and LOVO (`lovo_al_null_min = 6.25`, `lovo_joint_point_min = 15.0`).

Targeted fixes (each mapped 1-to-1 to measured dominant causes):
1. **Symmetric photometric excursion gate (`excursion_mode = "abs_excursion"`):** Replaces `max(ratio) - 1 >= eps` with `max(|ratio - 1|) >= eps` (`0.010` ground, `0.005` Gaia G) while keeping all `dchi2` floors, trend/drift vetoes, competitor tests, and `dchi2_AL_null >= 9.0` untouched.
2. **Trough-aware wing coverage (`wing_core_mode = "core_or_trough"`):** Uses `u_core_eff = min(2.3, max(1.2, 1.3 * |u0|))` and flank ceiling `wing_hi_u = 4.0` so wide-`|u0|` dimming troughs around `u = 1.671` are not falsely rejected for lacking `u < 1.2`.
3. **Anti-dead-gradient `fit_physical_v3` (applied symmetrically to ALL models & competitors):**
   - Fast vectorized 8-angle `phi` orientation scan (`_best_al_phi_for_state`) on warm starts, cross-seeds, and opposite-chirality (`-u0`) flips (breaks `ReLU` `thetaE = 0` dead gradient).
   - Dual-chirality (`±u0`) + nonzero-`piE` seeding on top seed, deduplicated starts, and expanded `10 x 7` template bank (`tE in [5, 1500] d`, `|u0| in [0.08, 2.30]`, `240` ground / `160` Gaia epochs, `n_grid_seeds = 8`, `max_nfev = 140`).
   - Post-convergence `thetaE == 0` recovery pass (respecting `allow_sign_flip_recovery = False` on `*_opp` CV fits so the discrete `±u0` Boltzmann mixture stays exact and strictly matches `score_cv_tab`).
4. **Hardened zero-leakage CV (`conditional_al_cv_v3`):** `cv_n_grid_seeds = 4`, `cv_max_nfev = 100`, `phi`-re-solved `opp` branch, exact zero-leakage (`train_al_mask` + `train_al_override` only; verified invariant under `wa[~mask] += 5000.0`).

## 3. DEV-Only Calibration Check (Zero BLIND / Discovery Exposure)

- 5 completed heavy `DEV` BWSB shards (`103` trials, `0` errors):
  - Non-Ellis (`adversarial` `0/40`, `canonical_in_overlap` `0/15`, `compound` `0/5`): **`0/60` (0.00%)**
  - `sensitivity_benchmark`: `1/4` (`25.0%`), `sensitivity_grid`: `1/24` (`4.17%`), `signal_in_overlap`: `1/15` (`6.67%`; **0** `failed_ground_brightening`, recovering `u0 = -0.958, thetaE = 3.41 mas` with `dchi2_joint_point = 1,506.9`!)
  - Paired vs `dev_v2_default` (`N = 59`): `sens_u0_060` turned `failed_abs_chi2_cal -> PASS_ALL_GATES`, `sens_u0_090` shifted `PASS -> failed_channel_noncontradiction`, `sens_u0_120` cleared Gates 1–7 (`failed_ground_brightening -> failed_competitor_spline_null`).
- Real `DEV` OCVS variable-star controls: **`0/15` FP (0.00%)** in `53.7 s`.

## 4. Locked Blind Validation Design (`1,243` Trials, `LOCK.sha256`)

`max_fresh = 48` **completely untouched** `BLIND`-split `bwsb_g18` sources (**zero overlap** with Phase 19's `60` blind cadences AND Phase 20's `48` blind cadences; stratified 50% KMTNet + 50% OGLE-only from the `308` remaining untouched `BLIND` sources) + ALL `219` real `BLIND` OCVS variable controls + original `64` Phase 19 benchmark `.npz` arrays verbatim = **`1,243` hash-locked trials**:
- `orig_p19_benchmark_64`: `64` (verbatim Phase 19 `.npz` arrays; exact comparability vs P19 `8/64` and P20 `25/64`)
- `fresh_benchmark`: `96` (`48 x 2`: `th4 = 4.0 mas`, `th10 = 10.0 mas`, `tE = 120 d`, `|u0| = 0.35`)
- `fresh_sensitivity_grid`: `192` (`48 x 4` over `tE x |u0| x thetaE`)
- `fresh_signal_in_overlap`: `96` (`48 x 2` Galactic prior)
- `explicit_null_all` (`N = 795`): `explicit_null_ocvs` (`219` real), `explicit_null_canonical` (`96` point lens), `explicit_null_adversarial` (`384` across 8 families), `explicit_null_pure` (`96`: real bg + synthetic white)

### A. Pre-Registered Validation Gate (Required to Unlock Real-Sample Scoring)
ALL must hold:
1. `errors_unevaluable == 0` across all `1,243` validation trials.
2. `explicit_null_ocvs` false positives `== 0 / 219`.
3. `explicit_null_pure` false positives `== 0 / 96`.
4. Overall explicit-null FPR `<= 0.005` (`<= 3 / 795`).
5. Non-regression & improvement over Phase 19: `orig_p19_benchmark_64 >= 25 / 64` (`>= 39.06%`, matching or beating Phase 20) **AND** `fresh_benchmark >= 30.0%`.
6. Cryptographic `LOCK.sha256` verified `True`, `1,243/1,243` `.npz` arrays reconstructed (`max_abs_err < 1e-8`), `100%` of Stage-3 CV tables verified.

### B. Pre-Registered Go/No-Go Criterion for Survey Readiness (Fixed Before Blind Outcomes!)
Detector v3 is declared **SURVEY-READY = YES** **if and only if ALL** of the following hold simultaneously on the locked blind validation:
- **Sensitivity targets:**
  1. `fresh_benchmark` overall sensitivity **`>= 50.0%`** (`>= 48 / 96`), **AND**
  2. `fresh_benchmark` small-`thetaE` (`4.0 mas`) sensitivity **`>= 30.0%`** (`>= 15 / 48`), **AND**
  3. Realistic Galactic-prior `fresh_signal_in_overlap` sensitivity **`>= 10.0%`** (`>= 10 / 96`).
- **Null ceilings:**
  1. `explicit_null_ocvs == 0 / 219`, **AND**
  2. `explicit_null_pure == 0 / 96`, **AND**
  3. Overall explicit-null FPR **`<= 0.002`** (`<= 1 / 795`), **AND**
  4. `errors_unevaluable == 0`.

Otherwise, **SURVEY-READY = NO**, reported in one plain line with the exact deciding numbers, the single biggest remaining bottleneck, and the concrete next step.

## 5. Exact Real-Sample Scoring Plan (Scored Once If Validation Gate Passes)

Identical definitions to Phase 20:
- Primary sample: `BWSB G <= 18.0` (`N = 613`).
- Extended sample: `BWSB G <= 18.5` (`N = 884`, includes the `613` primary sources).
- Explicit comparison tag: Phase 19 top-10 `bwsb_g18` near-misses (`p19_top10_nearmiss`).
- Report exact survivor counts at every gate stage (`G1`–`G10` funnel).
- Multiple-testing correction: exact FWER `dchi2_min = max(25.0, 2 ln(884 / 0.01)) = 25.0` (`alpha_FWER = 0.01`), 1-sided `chi2_1` `p_raw`, Bonferroni `p_bonferroni_g185`, and Benjamini-Hochberg `q_bh_fdr_g185`.
- **Claim discipline:** Claim NO detection unless a real source survives ALL gates (`G1`–`G10`) AND corrected significance (`p_bonferroni_g185 <= 0.01` / `q_bh_fdr_g185 <= 0.05` and `dchi2_joint_point >= 25.0`); even then, label it a **candidate**, never a confirmed wormhole, pending independent multi-survey follow-up.
