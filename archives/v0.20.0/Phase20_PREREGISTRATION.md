# Phase 20 Pre-Registration — Detector v2 (Calibrated-Noise Matched-Filter Joint Detector)

- **Status:** FROZEN PRIOR TO BLIND VALIDATION LOCK & REAL-CANDIDATE EVALUATION
- **Timestamp (UTC):** 2026-12-29T01:20:00Z
- **Namespace:** `phase20-fresh-blind-20261229-v1`
- **Config file:** `03_validation/phase20/phase20_config.json`
- **Prior frozen phases:** Phases 1–19 (`v0.19.0`, commit `24e3bdd`) remain strictly unmodified.

## 1. Repository Verification vs. Phase 19 Context (Task 1 Prelude)
Verified directly against `v0.19.0` (`archives/v0.19.0/`, `02_code/phase19_*.py`, PR #11):
- **Explicit null `0/613` above threshold:** CONFIRMED (`0/613` primary `BWSB G <= 18.0`, `0/884` extended `G <= 18.5`).
- **Blind benchmark `8/64` (`12.50%`):** CONFIRMED (`sens_bench_th10`: `6/32`, `sens_bench_th4`: `2/32`; `56` misses). Also confirmed: `signal_in_overlap` `6/180` (`3.33%`), `sensitivity_grid` `10/384` (`2.60%`), `signal_all_prior` `0/180` (`0.00%`).
- **Discrepancy — "10 retained candidates at SNR 3–5":** NOT present in `v0.19.0`. The repository contains **0** retained candidates, `25` `near_miss` rows in `bwsb_g18` (`14` with `dchi2_joint_point >= 25.0`), and `41` `near_miss` rows in `bwsb_g185` (`20` with `dchi2_joint_point >= 25.0`), all rejected. For Task 4 comparability, we tag the top 10 `bwsb_g18` `near_miss` rows by `dchi2_joint_point` (`p19_top10_nearmiss`) while scoring the full `884` sample.
- **Discrepancy — "`red_chi2` capped at `1e6`":** NOT present in `v0.19.0`. Across all `808` blind Ellis injections, all `1,942` validation rows, and all `884` discovery rows, `max(red_chi2) < 1e4` (`any_red_chi2_capped_1e6 = 0`). The actual cap rejecting 29/56 benchmark misses is the uncalibrated goodness-of-fit threshold `abs_red_chi2 <= 2.5`.
- **MOA-II & Rubin:** CONFIRMED (`MOA-II`: `UNAVAILABLE_EXTERNAL_ENDPOINTS`, 8 probed bulk 2014–2019 endpoints; `Rubin`: `1` match `<= 2"` = `OGLE-BLG-CEP-168` Cepheid control, `0` microlensing matches, 2025–2026 LSSTCam ~6 yr post-Gaia DR4; DP1/DP2 imaging requires RSP credentials).
- **Release assets note:** GitHub release `v0.19.0` has `assets: []`; all 37 archive files are stored inside `archives/v0.19.0/` and verified against `SHA256SUMS_v0.19.0.txt` (`ALL OK`).

## 2. Summary of Task 1 Miss Audit (`03_validation/phase20/audit/`)
Full per-injection oracle-vs-fitter audit across all `64` benchmark trials (`56` misses) and all `808` blind Ellis trials (`phase19_benchmark_56_misses.csv`, `phase19_all_ellis_audit.csv`):
- **`sensitivity_benchmark` (`56` misses):**
  - `red_chi2_noise_model`: **29/56 (51.8%)** — `39/64` fitted and `39/64` *oracle* true-parameter evaluations exceed `red_chi2 <= 2.5`! Root cause: `phase19_ephem.py` saved Gaia DR4 `agis_source_excess_noise` in `astrometry_ccd.csv` (nonzero on `76.7%` of `BWSB` sources, median `0.226 mas`) but discarded it when constructing `astrometry_transit.csv` (`Spearman r(oracle_red_chi2_AL, agis_excess_noise) = 0.78`), and Gaia `G` shows inter-visit crowding/variability scatter (median `red_chi2_G = 2.52` vs short-timescale `p2p_mad = 0.93`).
  - `snr_amplitude`: **14/56 (25.0%)** — `13` on `sens_bench_th4`, `1` on `sens_bench_th10`; `7/14` already had `dchi2_AL_null = 10.3–13.6` (below `16.0`) with `dchi2_joint_point = 282–14,371`.
  - `sampling_cadence`: **6/56 (10.7%)** — incl. `failed_wing_coverage` (`3`) where ground-only left/right wing was absent despite `dchi2_joint_point = 1,019–5,595`, `failed_ground_brightening` (`2`: `GD1121` `45.3`, `GD1166` `38.2` despite `dchi2_G = 350–14,686`), and `failed_ground_single_night` (`1`).
  - `colour_achromaticity`: **4/56 (7.1%)** — brittle per-substream conjunction `failed_channel_noncontradiction` (e.g., `4061036816993891200` `dchi2_KMT_pt_trend_eq = -36.6` while combined `dchi2_ground_pt_trend_eq = +100.8` and `dchi2_KMT_point = +95.7`).
  - `thresholding_cv_veto`: **3/56 (5.4%)** — single-visit dominance in `cv_null` / `cv_point_trend` (`delete_best_gap < 0`). **Retained** as an essential anti-glitch safeguard.
  - `fit_failure_optimizer`: **0/56 (0.0%)** on benchmark, but **108/744 (14.5%)** across the wider suites (`49/384` `sensitivity_grid`, `33/180` `signal_in_overlap`, `26/180` `signal_all_prior`), with `ellis_chi2 - oracle_chi2` up to **`+5,512`**.

## 3. Detector v2 Design (`02_code/phase20_models.py`, `02_code/phase20_detector.py`)
NO Phase 1–19 files modified. Every change directly targets a proven audit failure cause:
1. **Model-agnostic Gaia error calibration (applied identically to null, point, ellis, trend, and all 7 competitors):**
   - **Gaia AL:** add Gaia DR4's published `agis_source_excess_noise` in quadrature to `hypot(sigma_formal, 0.15 mas)`. Full-series AL MAD inflation is disabled (`use_gaia_al_mad = false`) so genuine lensing wobbles do not self-attenuate.
   - **Gaia G:** rescale by peak-immune lower-tail Normal quantile factor `k_G = clip(max(1.0, (q35 - q10) / 0.89623), 1.0, 6.0)` on standardized residuals `(f_G - median) / sf_G`, capturing inter-visit crowding scatter and continuous variability while remaining immune to positive lensing peaks covering up to ~35% of the Gaia span.
   - **Ground (OGLE-IV, KMTNet):** unchanged Phase 19 Skowron/`p2p_mad` calibration.
2. **Robust global + localized in-event goodness-of-fit (replaces uncalibrated global `red_chi2 <= 2.5`):**
   - Keep `abs_red_chi2_max = 2.5` (no threshold inflation!) evaluated on calibrated, 90%-trimmed errors (`use_trimmed_gof = true, gof_trim_frac = 0.10`) so 1–2 unrelated outlier transits (e.g., `4041360339216133760`: median `|r|=0.63` with two `8–10σ` outliers) do not kill genuine events.
   - Add localized **in-event** check (`in_red_chi2_cal <= 2.5` inside `|t - t0| <= 2 tE`), ensuring binaries, eclipses, and flares with systematic residuals inside the event window are rejected.
   - Log raw uncapped `raw_red_chi2_*` alongside calibrated `red_chi2_*`, `trim_red_chi2_*`, and `in_red_chi2_*`, asserting finiteness (no `1e6` cap or silent NaN pass).
3. **Exact linear baseline-subtracted matched-filter template bank (`fit_physical_v2`):**
   - 9×6 log-spaced `(tE, u0)` template bank (`tE ∈ [7, 1500] d`, `|u0| ∈ [0.08, 1.80]`), up to 220 ground / 160 Gaia epochs preserving top high-`|z|` excursions.
   - Exact linear `(f_s, f_b)` matched-filter `Δχ²_MF = max(0, m_perp · y)² / ||m_perp||²` across every template + diverse multi-channel seed allocation (joint + photometry-only + AL-only + opposite chirality + nonzero `piE`), plus 32× faster `CubicSpline` Ellis solver (`<1e-9` accuracy; exact `lens.ellis` used on final detail evaluation).
4. **Joint photometric & astrometric confirmation gates + survey-level non-contradiction:**
   - Gate 1+2: `dchi2_phot_null >= 50.0`, `dchi2_ground_null >= 16.0`, `peak_ratio_ground >= 1.010`, `dchi2_G_null >= 9.0`, `peak_ratio_G >= 1.005`.
   - Gate 3: `dchi2_AL_null >= 9.0` (3σ calibrated astrometric confirmation) and `thetaE >= 0.3 mas`.
   - Gate 4 (Multiple-testing correction): exact Bonferroni/FWER threshold `delta_chi2_min = max(25.0, 2 ln(N_search / 0.01)) = 25.0` for `N_search = 884` (`α_FWER = 0.01`). Discovery scores also record exact 1-sided `chi2_1` `p_raw`, Bonferroni `p_bonferroni_g185`, and Benjamini-Hochberg `q_bh_fdr_g185`.
   - Gate 6: `wing_mode = "joint_all"` (core + left + right wing across ground + Gaia G combined).
   - Gate 7: `require_equal_freedom_trend = true`, `require_trend_bic_vs_const_ellis = true`, `comp_bic_min = 10.0`, `noncontra_scope = "survey"` (`ground`, `Gaia_G`, `Gaia_AL` >= `-4.0` instead of brittle individual KMTNet sub-stream conjunction), `ground_single_night_del_min = 0.0`.
   - Gate 8: all 7 full-sample competitors + zero-leakage 5-fold visit-balanced bimodal conditional Gaia AL CV (`cv_eps = 1e-9`) + LOVO refit (`lovo_al_null_min = 6.25`, `lovo_joint_point_min = 15.0`).

## 4. Frozen DEV-Only Check (Zero BLIND / Discovery Exposure)
Partial `DEV` (`split == 'DEV'`, 10 completed shards, 192 trials, 0 errors; no post-DEV threshold tweaks beyond the peak-immune lower-tail `G` quantile fix and `agis_excess_noise`-only AL fix diagnosed on the first 2 DEV shards):
- Non-Ellis (`adversarial`, `canonical_in_overlap`, `compound`): **`0 / 120` (0.00%)**
- `signal_in_overlap`: **`2 / 30` (6.67%)** (vs P19 blind `3.33%`)
- `sensitivity_benchmark`: **`1 / 6` (16.67%)** (vs P19 blind `12.50%`)
- `sensitivity_grid`: **`1 / 36` (2.78%)** (vs P19 blind `2.60%`)

## 5. Locked Validation Plan & Hard PASS/FAIL Gate (Task 3)
`max_fresh = 48` **completely untouched** `BLIND`-split `bwsb_g18` sources (zero overlap with Phase 19's 60 blind cadences or `DEV`, stratified 50% KMTNet + 50% OGLE-only) + ALL `219` `BLIND` real OCVS variable controls + original `64` Phase 19 benchmark `.npz` arrays verbatim = **`1,243` hash-locked trials (`LOCK.sha256`)**:
- **(a) Fresh blind Ellis (`384` trials):** `fresh_benchmark` (`96`), `fresh_sensitivity_grid` (`192`), `fresh_signal_in_overlap` (`96`).
- **(b) Explicit null (`795` trials, `>= 613`):** `explicit_null_ocvs` (`219` real), `explicit_null_canonical` (`96`), `explicit_null_adversarial` (`384`), `explicit_null_pure` (`96`: real background residual + synthetic white noise).
- **(c) Original 64 benchmark (`orig_p19_benchmark_64`, `64` trials):** verbatim Phase 19 `.npz` arrays.

### Pre-Registered PASS/FAIL Gate (ALL Required to Run Discovery — Zero Post-Hoc Tuning)
1. `errors_unevaluable == 0` across all `1,243` validation trials.
2. `explicit_null_ocvs` false positives `== 0 / 219`.
3. `explicit_null_pure` false positives `== 0 / 96`.
4. Overall explicit null FPR `<= 0.005` (`<= 3 / 795`).
5. Strictly improved blind sensitivity over Phase 19 (`8/64 = 12.50%`): `orig_p19_benchmark_64 >= 12 / 64` (`>= 18.75%`) **AND** `fresh_benchmark >= 15.0%`.
6. Cryptographic lock `LOCK.sha256` verified `True`, `1,243 / 1,243` `.npz` arrays reconstructed (`max_abs_err < 1e-8`), `100%` of Stage-3 CV tables verified.

**Hard stop rule:** If ANY gate condition fails, Detector v2 is rejected, **Task 4 discovery search is NOT run**, and the failure is published honestly. If all pass, Detector v2 runs **once** on the `884` searched sample (`613` primary `BWSB G <= 18.0` + `271` extended `18 < G <= 18.5`, explicitly tagging the Phase 19 top-10 near-misses), with zero threshold adjustments afterward.
