# Phase 20 Report — Blind-Miss Audit, Pre-Registered Detector v2 & Re-Validation

- **Pre-registration commit:** `e7ab7eb7b8ee5b92bc8fabb47da49893f8c15d4e` (frozen prior to blind lock & evaluation)
- **Pre-registered validation gate:** **PASS**
- **Checks:** `{"zero_errors": true, "ocvs_zero_fp": true, "pure_null_zero_fp": true, "explicit_null_fpr_le_005": true, "orig64_ge_12": true, "fresh_bench_ge_15pct": true, "audit_ok": true}`
- **Integrity audit:** `LOCK.sha256` verified = `True`, `.npz` reconstructed = `1243/1243` (missing=`0`, max `|err|` = `0.00e+00`), CV tables verified = `113`.

## 1. Repository Verification vs. Prompt Context (`v0.19.0`)
- Explicit null `0/613` (`BWSB G <= 18.0`; `0/884` at `G <= 18.5`): **CONFIRMED**.
- Blind `sensitivity_benchmark` `8/64` (`12.50%`, `56` misses): **CONFIRMED**.
- MOA-II `UNAVAILABLE_EXTERNAL_ENDPOINTS` & Rubin `0` microlensing matches (`1` Cepheid control, ~6 yr post-Gaia DR4): **CONFIRMED**.
- **Discrepancy noted:** `v0.19.0` has **0 retained candidates** (not 10 at SNR 3–5); it has `25` `near_miss` rows in `bwsb_g18` (`14` with `dchi2_joint_point >= 25`) and `41` in `bwsb_g185` (`20` with `>= 25`).
- **Discrepancy noted:** **No `1e6` cap on `red_chi2`** exists in `v0.19.0` (`any_red_chi2_capped_1e6 = 0`); the cap rejecting `29/56` benchmark misses is uncalibrated `abs_red_chi2 <= 2.5`.
- **Release asset note:** GitHub release `v0.19.0` had `assets: []` (all archive files were committed in-repo under `archives/v0.19.0/` and verified `SHA256SUMS OK`).

## 2. Task 1 — Per-Injection Audit of the 56 Blind Misses
- Primary causes (`sensitivity_benchmark`, 56 misses): `{"red_chi2_noise_model": 29, "snr_amplitude": 14, "sampling_cadence": 6, "colour_achromaticity": 4, "thresholding_cv_veto": 3}`
- Key root cause: `phase19_ephem.py` saved Gaia DR4 `agis_source_excess_noise` (nonzero on `76.7%` of `BWSB` sources, median `0.226 mas`) but discarded it from transit `sigma`, giving `Spearman r(oracle_red_chi2_AL, agis_excess_noise) = 0.78`. `39/64` fitted and `39/64` *oracle* true-parameter fits exceeded `red_chi2 <= 2.5`.
- Across wider suites (`744` Ellis trials), optimizer/template-bank misses accounted for `108` misses (`49` grid, `33` overlap, `26` all_prior; `ellis_chi2 - oracle_chi2` up to `+5,512`).

## 3. Task 3 — Hash-Locked Blind Validation (`1,243` Trials)
- **`orig_p19_benchmark_64` (verbatim P19 `.npz`):** **25/64** (`39.06%`; 95% CI `[27.10%, 52.07%]`; vs P19 `8/64` = `12.50%`) — paired: both hit=`6`, gained=`19`, lost=`2`, both miss=`37`.
- **`fresh_benchmark` (untouched BLIND cadences):** **34/96** (`35.42%`; 95% CI `[25.92%, 45.84%]`).
- **`fresh_sensitivity_grid` (tE x |u0| x θE):** **9/192** (`4.69%`; vs P19 `10/384` = `2.60%`).
- **`fresh_signal_in_overlap` (Galactic prior):** **2/96** (`2.08%`; vs P19 `6/180` = `3.33%`).
- **`explicit_null_all` (`N=795 >= 613`):** **0/795** (`0.000%`; 95% UB IID `0.376%`, source-cluster `1.116%`).
  - `explicit_null_ocvs` (real variables): `0/219`
  - `explicit_null_canonical` (point lens): `0/96`
  - `explicit_null_adversarial` (8 families): `0/384`
  - `explicit_null_pure` (bg + white): `0/96`

### Rejection Breakdown (Validation)
- `orig_p19_benchmark_64`: `{"PASS_ALL_GATES": 25, "failed_al_wobble": 23, "failed_cv_null": 6, "failed_point_trend_equal": 4, "failed_cv_point": 2, "failed_point_trend_bic": 1, "failed_lovo": 1, "failed_ground_single_night": 1, "failed_competitor_double_point_proxy": 1}`
- `fresh_benchmark`: `{"PASS_ALL_GATES": 34, "failed_al_wobble": 34, "failed_cv_point": 6, "failed_cv_null": 5, "failed_lovo": 5, "failed_in_event_chi2": 3, "failed_cv_point_trend": 2, "failed_abs_chi2_cal": 2, "failed_wing_coverage": 2, "failed_joint_point": 1, "failed_point_trend_equal": 1, "failed_cv_smooth": 1}`
- `fresh_sensitivity_grid`: `{"failed_al_wobble": 77, "failed_ground_brightening": 43, "failed_gaia_brightening": 38, "PASS_ALL_GATES": 9, "failed_point_trend_equal": 7, "failed_cv_point": 3, "failed_joint_point": 3, "failed_cv_null": 3, "failed_lovo": 2, "failed_cv_point_trend": 2, "failed_wing_coverage": 2, "failed_in_event_chi2": 1, "failed_point_trend_bic": 1, "failed_cv_smooth": 1}`
- `fresh_signal_in_overlap`: `{"failed_ground_brightening": 44, "failed_al_wobble": 28, "failed_gaia_brightening": 7, "failed_point_trend_equal": 5, "failed_cv_point_trend": 3, "failed_in_event_chi2": 2, "PASS_ALL_GATES": 2, "failed_abs_chi2_cal": 1, "failed_joint_point": 1, "failed_channel_noncontradiction": 1, "failed_competitor_smooth_bump_dip_tied": 1, "failed_competitor_spline_null": 1}`
- `explicit_null_all`: `{"failed_al_wobble": 333, "failed_ground_brightening": 260, "failed_gaia_brightening": 93, "failed_joint_point": 84, "failed_point_trend_equal": 8, "failed_abs_chi2_cal": 5, "failed_point_trend_bic": 4, "failed_in_event_chi2": 3, "failed_wing_coverage": 3, "failed_cv_point": 1, "failed_competitor_double_point_proxy": 1}`

### Sensitivity Curves (Fresh Blind Grid & Benchmarks)
| Dimension | Bin | Recovered / N | Efficiency | 95% CI |
|---|---|---|---|---|
| `tE_days_fresh_grid` | `15d` | 0/33 | 0.0% | [0.0%, 10.6%] |
| `tE_days_fresh_grid` | `30d` | 0/28 | 0.0% | [0.0%, 12.3%] |
| `tE_days_fresh_grid` | `60d` | 0/29 | 0.0% | [0.0%, 11.9%] |
| `tE_days_fresh_grid` | `120d` | 6/30 | 20.0% | [7.7%, 38.6%] |
| `tE_days_fresh_grid` | `240d` | 2/24 | 8.3% | [1.0%, 27.0%] |
| `tE_days_fresh_grid` | `480d` | 1/31 | 3.2% | [0.1%, 16.7%] |
| `tE_days_fresh_grid` | `900d` | 0/17 | 0.0% | [0.0%, 19.5%] |
| `abs_u0_fresh_grid` | `0.15` | 4/40 | 10.0% | [2.8%, 23.7%] |
| `abs_u0_fresh_grid` | `0.35` | 2/28 | 7.1% | [0.9%, 23.5%] |
| `abs_u0_fresh_grid` | `0.60` | 2/47 | 4.3% | [0.5%, 14.5%] |
| `abs_u0_fresh_grid` | `0.90` | 1/36 | 2.8% | [0.1%, 14.5%] |
| `abs_u0_fresh_grid` | `1.20` | 0/41 | 0.0% | [0.0%, 8.6%] |
| `thetaE_mas_fresh_grid` | `0.5` | 0/42 | 0.0% | [0.0%, 8.4%] |
| `thetaE_mas_fresh_grid` | `1.5` | 1/59 | 1.7% | [0.0%, 9.1%] |
| `thetaE_mas_fresh_grid` | `4.0` | 5/41 | 12.2% | [4.1%, 26.2%] |
| `thetaE_mas_fresh_grid` | `10.0` | 3/50 | 6.0% | [1.3%, 16.5%] |
| `survey_mode_fresh_grid` | `OGLE+Gaia` | 5/96 | 5.2% | [1.7%, 11.7%] |
| `survey_mode_fresh_grid` | `OGLE+KMTNet+Gaia` | 4/96 | 4.2% | [1.1%, 10.3%] |
| `G_mag_fresh_grid` | `<=16.0` | 1/8 | 12.5% | [0.3%, 52.7%] |
| `G_mag_fresh_grid` | `16-17` | 4/52 | 7.7% | [2.1%, 18.5%] |
| `G_mag_fresh_grid` | `17-17.5` | 3/76 | 3.9% | [0.8%, 11.1%] |
| `G_mag_fresh_grid` | `17.5-18.0` | 1/56 | 1.8% | [0.0%, 9.6%] |
| `fresh_benchmark_thetaE` | `4.0 mas` | 8/48 | 16.7% | [7.5%, 30.2%] |
| `fresh_benchmark_thetaE` | `10.0 mas` | 26/48 | 54.2% | [39.2%, 68.6%] |
| `fresh_benchmark_survey` | `OGLE+Gaia` | 17/48 | 35.4% | [22.2%, 50.5%] |
| `fresh_benchmark_survey` | `OGLE+KMTNet+Gaia` | 17/48 | 35.4% | [22.2%, 50.5%] |
| `orig64_thetaE` | `4.0 mas` | 5/32 | 15.6% | [5.3%, 32.8%] |
| `orig64_thetaE` | `10.0 mas` | 20/32 | 62.5% | [43.7%, 78.9%] |
| `orig64_survey` | `OGLE+Gaia` | 12/32 | 37.5% | [21.1%, 56.3%] |
| `orig64_survey` | `OGLE+KMTNet+Gaia` | 13/32 | 40.6% | [23.7%, 59.4%] |

## 4. Task 4 — Real Search & Follow-Up
- **Primary `BWSB (G <= 18.0)`:** **0/613** (`0.00%`; 95% UB IID `0.488%`, err=`0`)
- **Extended `BWSB (G <= 18.5)`:** **0/884** (`0.00%`; 95% UB IID `0.338%`, err=`0`)
- **Phase 19 top-10 `bwsb_g18` near-misses re-scored:** **0/10** survivors
- **Multiple-testing summary across `N=884`:** min raw `p_chi2_1 = 0.000e+00`, min Bonferroni `p_corr = 0.000e+00`, min BH FDR `q = 0.000e+00` (note: `p_raw` measures *unvetoed* Ellis-vs-Point Δχ² before astrophysical/CV/trend rejection; candidate survival requires passing ALL gates + FWER `Δχ² >= 25.0`).
- **Rejection breakdown (`bwsb_g18`):** `{"failed_al_wobble": 442, "failed_gaia_brightening": 108, "failed_joint_point": 50, "failed_point_trend_equal": 6, "failed_point_trend_bic": 2, "failed_competitor_double_point_proxy": 1, "failed_abs_chi2_cal": 1, "failed_wing_coverage": 1, "failed_in_event_chi2": 1, "failed_ground_brightening": 1}`
- **Conclusion:** **No real candidate survives all Detector v2 gates and corrected significance.** No wormhole detection is claimed.
- **Independent follow-up:** `{"status": "complete", "n_survivors": 0, "n_fit_arrays_exported": 15, "targets": []}`

## 5. Claims & Limitations
- No astrophysical Ellis wormhole detection is claimed without independent multi-survey confirmation and corrected significance.
- MOA-II bulk 2014–2019 photometry remains unavailable (`UNAVAILABLE_EXTERNAL_ENDPOINTS`, no credentials); Rubin public LSSTCam alerts (2025–2026) do not overlap Gaia DR4 (2014–2020) and DP1/DP2 imaging requires RSP credentials.

## 6. Figures
![Miss Audit 56](figures/fig1_miss_audit_56.png)
![Phase 19 vs v2](figures/fig2_v1_vs_v2_benchmark.png)
![Sensitivity Curves v2](figures/fig3_sensitivity_curves_v2.png)
![Null and Discovery Plane](figures/fig4_null_and_discovery_plane.png)
