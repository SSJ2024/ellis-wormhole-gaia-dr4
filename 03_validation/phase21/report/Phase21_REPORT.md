# Phase 21 Report — Detector v3 Sensitivity Improvement & Locked Validation

- **Pre-registration commit:** `203344183a6d37693b887312bf347f1d38fa13b6` (frozen prior to lock & blind runs)
- **Blind lock commit:** `54a69e98d79844ea7493aacfa16fb4d38dfa7c60` (`LOCK.sha256` verified = `True`)
- **Validation gate (unlocks real-sample scoring):** **PASS** — `{"zero_errors": true, "ocvs_zero_fp": true, "pure_null_zero_fp": true, "explicit_null_fpr_le_005": true, "orig64_ge_25": true, "fresh_bench_ge_30pct": true, "audit_ok": true}`
- **Survey-ready verdict: **NO** — `fresh_benchmark` 30/96 (31.25%, target ≥50.0%), `θE=4 mas` 4/48 (8.33%, target ≥30.0%), `fresh_signal_in_overlap` 2/96 (2.08%, target ≥10.0%), `explicit_null` 0/795 (0.000%, ceiling ≤0.200%; OCVS 0/219, pure 0/96).**
- **Survey-readiness checks:** `{"fresh_bench_ge_50pct": false, "fresh_bench_th4_ge_30pct": false, "fresh_overlap_ge_10pct": false, "ocvs_zero_fp": true, "pure_null_zero_fp": true, "explicit_null_fpr_le_002": true, "zero_errors": true}`
- **Integrity audit:** `.npz` reconstructed = `1243/1243` (missing=`0`, max `|err|` = `0.00e+00`), CV tables verified = `103`.
- **v0.20.0 release asset check:** Attempted `gh release upload v0.20.0 archives/v0.20.0/SHA256SUMS_v0.20.0.txt`; failed with `HTTP 401: Bad credentials` on `uploads.github.com`.

## 1. Phase 20 Blind-Miss Audit Summary [SIMULATED vs REAL-SKY]
- Audited all `448` Phase 20 blind Ellis **simulated** injections (`orig_p19_benchmark_64`, `fresh_benchmark`, `fresh_sensitivity_grid`, `fresh_signal_in_overlap`) plus `795` explicit nulls and `613` **real-sky** `BWSB G<=18.0` noise diagnostics.
- **Dominant Phase 20 blind-miss causes (`fresh_benchmark`, 62 misses):** `al_snr_agis_excess_noise` (17), `al_snr_intrinsic_small_thetaE_or_u0` (11), `cv_model_or_fold_instability` (9), `cv_marginal_al_snr` (5), `residual_gof` (5), `lovo_*` (5), `al_noise_fluctuation_down` (3), `al_joint_param_or_chirality_loss` (2).
- **Phase 20 `fresh_signal_in_overlap` non-improvement (`2/96 = 2.08%` vs P19 `6/180 = 3.33%`):** **43/44** `failed_ground_brightening` misses already passed `dchi2_ground_null >= 16.0` and `dchi2_phot_null >= 50.0` (`12/44` passed `dchi2_AL_null >= 9.0`, `10/44` passed `dchi2_joint_point >= 25.0`), rejected solely by `peak_ratio_ground < 1.010` on dimming-dominated wide-`|u0|` Ellis curves (Ellis minimum flux = `0.9578`, 4.22% dimming at `u = 1.671`).
- **Noise covariance audit (real-sky `DEV`, `N=76` with `e_agis>0`):** Diagonal `hypot(formal, 0.15, e_agis)` (`med red_chi2_AL = 1.174`, `e_ag>0.4: 1.206`) beats block-GLS (`1.330`, `e_ag>0.4: 1.913`) and uncalibrated raw errors (`2.166`, `e_ag>0.5: 10.482`). `agis_source_excess_noise` is retained.

## 2. Locked Blind Validation Results (1,243 Trials) [SIMULATED except real-sky OCVS]
- **`orig_p19_benchmark_64` [SIMULATED, verbatim P19 `.npz`]:** **25/64 (39.06%**, 95% CI `[27.10%, 52.07%]`; `θE=10 mas`: 20/32 = 62.50%, `θE=4 mas`: 5/32 = 15.62%). vs P20 `25/64` (`39.06%`), vs P19 `8/64` (`12.50%`). Paired v3 vs v2: `{"n": 64, "both_hit": 25, "gained_by_v3": 0, "lost_by_v3": 0, "both_miss": 39}`. Paired v3 vs v1: `{"n": 64, "both_hit": 6, "gained_by_v3": 19, "lost_by_v3": 2, "both_miss": 37}`.
- **`fresh_benchmark` [SIMULATED, 48 untouched BLIND cadences]:** **30/96 (31.25%**, 95% CI `[22.18%, 41.52%]`; `θE=10 mas`: 26/48 = 54.17%, `θE=4 mas`: 4/48 = 8.33%). vs P20 `34/96` (`35.42%`).
- **`fresh_sensitivity_grid` [SIMULATED, tE x |u0| x θE]:** **7/192 (3.65%**, 95% CI `[1.48%, 7.37%]`). vs P20 `9/192` (`4.69%`), vs P19 `10/384` (`2.60%`).
- **`fresh_signal_in_overlap` [SIMULATED, Galactic prior]:** **2/96 (2.08%**, 95% CI `[0.25%, 7.32%]`). vs P20 `2/96` (`2.08%`), vs P19 `6/180` (`3.33%`).
- **`explicit_null_all` (`N=795`):** **0/795 (0.000%**; 95% CI `[0.000%, 0.463%]`, 95% UB IID `0.376%`, source-cluster `1.116%`).
  - `explicit_null_ocvs` **[REAL-SKY variable stars]**: **0/219** (95% UB IID `1.359%`)
  - `explicit_null_canonical` [SIMULATED point lens]: **0/96**
  - `explicit_null_adversarial` [SIMULATED 8 families]: **0/384**
  - `explicit_null_pure` [SIMULATED bg + white]: **0/96**

### Rejection Breakdown (Validation)
- `orig_p19_benchmark_64`: `{"PASS_ALL_GATES": 25, "failed_al_wobble": 23, "failed_cv_null": 6, "failed_point_trend_equal": 4, "failed_cv_point": 2, "failed_point_trend_bic": 1, "failed_lovo": 1, "failed_ground_single_night": 1, "failed_competitor_double_point_proxy": 1}`
- `fresh_benchmark`: `{"failed_al_wobble": 42, "PASS_ALL_GATES": 30, "failed_cv_null": 6, "failed_cv_point": 5, "failed_channel_noncontradiction": 3, "failed_wing_coverage": 2, "failed_cv_point_trend": 2, "failed_cv_smooth": 2, "failed_abs_chi2_cal": 2, "failed_point_trend_equal": 1, "failed_in_event_chi2": 1}`
- `fresh_sensitivity_grid`: `{"failed_al_wobble": 117, "failed_gaia_excursion": 35, "failed_cv_null": 9, "PASS_ALL_GATES": 7, "failed_wing_coverage": 4, "failed_in_event_chi2": 4, "failed_ground_excursion": 3, "failed_channel_noncontradiction": 3, "failed_point_trend_equal": 3, "failed_cv_point": 1, "failed_point_trend_bic": 1, "failed_competitor_smooth_bump_dip_tied": 1, "failed_lovo": 1, "failed_joint_point": 1, "failed_cv_smooth": 1, "failed_cv_point_trend": 1}`
- `fresh_signal_in_overlap`: `{"failed_al_wobble": 48, "failed_gaia_excursion": 30, "failed_point_trend_equal": 5, "failed_competitor_spline_null": 3, "failed_ground_excursion": 2, "failed_joint_point": 2, "PASS_ALL_GATES": 2, "failed_cv_null": 1, "failed_point_trend_bic": 1, "failed_ground_single_night": 1, "failed_wing_coverage": 1}`
- `explicit_null_all`: `{"failed_al_wobble": 361, "failed_ground_excursion": 211, "failed_gaia_excursion": 115, "failed_joint_point": 76, "failed_abs_chi2_cal": 11, "failed_in_event_chi2": 8, "failed_point_trend_equal": 7, "failed_wing_coverage": 2, "failed_channel_noncontradiction": 2, "failed_cv_null": 1, "failed_point_trend_bic": 1}`

### Sensitivity Curves (`fresh_sensitivity_grid` & Benchmarks) [SIMULATED]
| Dimension | Bin | Recovered / N | Efficiency | 95% CI |
|---|---|---|---|---|
| `tE_days_fresh_grid` | `15d` | 0/23 | 0.0% | [0.0%, 14.8%] |
| `tE_days_fresh_grid` | `30d` | 2/30 | 6.7% | [0.8%, 22.1%] |
| `tE_days_fresh_grid` | `60d` | 1/34 | 2.9% | [0.1%, 15.3%] |
| `tE_days_fresh_grid` | `120d` | 1/24 | 4.2% | [0.1%, 21.1%] |
| `tE_days_fresh_grid` | `240d` | 0/22 | 0.0% | [0.0%, 15.4%] |
| `tE_days_fresh_grid` | `480d` | 2/33 | 6.1% | [0.7%, 20.2%] |
| `tE_days_fresh_grid` | `900d` | 1/26 | 3.8% | [0.1%, 19.6%] |
| `abs_u0_fresh_grid` | `0.15` | 1/51 | 2.0% | [0.0%, 10.4%] |
| `abs_u0_fresh_grid` | `0.35` | 1/32 | 3.1% | [0.1%, 16.2%] |
| `abs_u0_fresh_grid` | `0.60` | 3/38 | 7.9% | [1.7%, 21.4%] |
| `abs_u0_fresh_grid` | `0.90` | 1/41 | 2.4% | [0.1%, 12.9%] |
| `abs_u0_fresh_grid` | `1.20` | 1/30 | 3.3% | [0.1%, 17.2%] |
| `thetaE_mas_fresh_grid` | `0.5` | 0/34 | 0.0% | [0.0%, 10.3%] |
| `thetaE_mas_fresh_grid` | `1.5` | 1/49 | 2.0% | [0.1%, 10.9%] |
| `thetaE_mas_fresh_grid` | `4.0` | 2/61 | 3.3% | [0.4%, 11.3%] |
| `thetaE_mas_fresh_grid` | `10.0` | 4/48 | 8.3% | [2.3%, 20.0%] |
| `survey_mode_fresh_grid` | `OGLE+Gaia` | 5/96 | 5.2% | [1.7%, 11.7%] |
| `survey_mode_fresh_grid` | `OGLE+KMTNet+Gaia` | 2/96 | 2.1% | [0.3%, 7.3%] |
| `G_mag_fresh_grid` | `<=16.0` | 0/20 | 0.0% | [0.0%, 16.8%] |
| `G_mag_fresh_grid` | `16-17` | 1/56 | 1.8% | [0.0%, 9.6%] |
| `G_mag_fresh_grid` | `17-17.5` | 2/36 | 5.6% | [0.7%, 18.7%] |
| `G_mag_fresh_grid` | `17.5-18.0` | 4/80 | 5.0% | [1.4%, 12.3%] |
| `fresh_benchmark_thetaE` | `4.0 mas` | 4/48 | 8.3% | [2.3%, 20.0%] |
| `fresh_benchmark_thetaE` | `10.0 mas` | 26/48 | 54.2% | [39.2%, 68.6%] |
| `fresh_benchmark_survey` | `OGLE+Gaia` | 16/48 | 33.3% | [20.4%, 48.4%] |
| `fresh_benchmark_survey` | `OGLE+KMTNet+Gaia` | 14/48 | 29.2% | [17.0%, 44.1%] |
| `orig64_thetaE` | `4.0 mas` | 5/32 | 15.6% | [5.3%, 32.8%] |
| `orig64_thetaE` | `10.0 mas` | 20/32 | 62.5% | [43.7%, 78.9%] |
| `orig64_survey` | `OGLE+Gaia` | 12/32 | 37.5% | [21.1%, 56.3%] |
| `orig64_survey` | `OGLE+KMTNet+Gaia` | 13/32 | 40.6% | [23.7%, 59.4%] |

## 3. Real-Sky Search Results [REAL-SKY]
- **Primary `BWSB (G <= 18.0)` [REAL-SKY]:** **0/613** (`0.00%`, 95% UB IID `0.488%`, errors=`0`).
- **Extended `BWSB (G <= 18.5)` [REAL-SKY]:** **0/884** (`0.00%`, 95% UB IID `0.338%`, errors=`0`).
- **Phase 19 top-10 `bwsb_g18` near-misses re-scored [REAL-SKY]:** **0/10** survivors.
- **Multiple-testing summary (`N=884`, `dchi2_min = 25.0`, `α_FWER = 0.01`):** min unvetoed raw `p_chi2_1 = 0.000e+00`, min Bonferroni `p_bonferroni_g185 = 0.000e+00`, min BH FDR `q_bh_fdr_g185 = 0.000e+00` (all pre-gate unvetoed Δχ² values; survival requires G1–G10 + FWER `Δχ² >= 25.0`).
- **Rejection breakdown (`bwsb_g18`):** `{"failed_al_wobble": 441, "failed_gaia_excursion": 109, "failed_joint_point": 54, "failed_point_trend_equal": 5, "failed_competitor_double_point_proxy": 1, "failed_abs_chi2_cal": 1, "failed_wing_coverage": 1, "failed_in_event_chi2": 1}`

### Real-Sky Gate-Survival Funnel (Primary G<=18.0 / Extended G<=18.5 / P19 Top-10)
| Gate | Primary `G<=18.0` | Extended `G<=18.5` | P19 Top-10 |
|---|---:|---:|---:|
| Input evaluated | 613/613 | 884/884 | 10/10 |
| G1: Photometric excursion & dchi2_phot>=50, gr>=16 | 613/613 | 884/884 | 10/10 |
| G2: Gaia G excursion & dchi2_G>=9 | 504/613 | 701/884 | 9/10 |
| G3: Gaia AL wobble dchi2_AL>=9 & thetaE>=0.3 mas | 63/613 | 95/884 | 2/10 |
| G4: FWER Ellis vs Point dchi2>=25.0 | 9/613 | 11/884 | 1/10 |
| G5: Calibrated trimmed & in-event GoF <=2.5 | 7/613 | 9/884 | 0/10 |
| G6: Trough-aware joint wing coverage | 6/613 | 8/884 | 0/10 |
| G7: Trend (eq+BIC), non-contra & night deletion | 1/613 | 2/884 | 0/10 |
| G8: All 7 full-sample competitors (BIC_ref>=10) | 0/613 | 0/884 | 0/10 |
| G9: Zero-leakage 5-fold bimodal AL CV | 0/613 | 0/884 | 0/10 |
| G10: Gaia AL LOVO refit (FINAL CANDIDATES) | 0/613 | 0/884 | 0/10 |
- **Conclusion:** **No real-sky candidate survives full Detector v3 gates and corrected significance. No Ellis wormhole detection is claimed.**

## 4. Go/No-Go Verdict, Gate-Shift Post-Mortem & Remaining Bottleneck
- Survey-ready verdict: **NO** — `fresh_benchmark` 30/96 (31.25%, target ≥50.0%), `θE=4 mas` 4/48 (8.33%, target ≥30.0%), `fresh_signal_in_overlap` 2/96 (2.08%, target ≥10.0%), `explicit_null` 0/795 (0.000%, ceiling ≤0.200%; OCVS 0/219, pure 0/96).
- **Single biggest remaining bottleneck (`fresh_benchmark` / `fresh_grid` / `fresh_overlap`):** **`failed_al_wobble`** (`42/96` fresh bench, `117/192` fresh grid, `48/96` fresh overlap — calibrated `Δχ²_AL_null >= 9.0` under `agis_source_excess_noise`).
- **What Detector v3 proved (honest non-improvement post-mortem):** Replacing the brightening-only Gate 1 cut with the symmetric dimming-aware excursion gate worked *mechanically* — `failed_ground_brightening` dropped from `44/96 -> 2/96` in `fresh_signal_in_overlap` and `43/192 -> 3/192` in `fresh_sensitivity_grid`, with `0/795` explicit-null false flags — **yet end-to-end sensitivity did not increase** (`orig64`: exact tie `25/64`, gained=`0`, lost=`0`; `fresh_overlap`: tie `2/96 = 2.08%`; `fresh_bench`: `30/96` vs P20 `34/96`, `θE=10 mas` identical `26/48` in both; `θE=4 mas` `4/48` vs `8/48` on independent cadences). All ~40 newly-cleared dimming events per stratum hit **`failed_al_wobble`** (`28 -> 48` overlap; `77 -> 117` grid) or **`failed_gaia_excursion`** (`7 -> 30` overlap), demonstrating that **Gaia DR4 astrometric SNR (`agis_source_excess_noise`-calibrated AL) and sparse Gaia G photometry are the hard physical ceiling**, not the photometric brightening gate or optimizer.
- **Key caveat (real-sky vs simulated):** Gaia DR4 publishes 5-parameter `agis_source_excess_noise` (nonzero on 76.7% of `BWSB` sources, median `0.226 mas`). On real-sky wormholes, the lensing wobble itself would contribute to published `agis_source_excess_noise`, making real-sky `θE = 4–10 mas` confirmation strictly harder than our simulated injections on unperturbed real residuals.
- **Caveat on `v0.21.0` & `v0.20.0` release assets:** If `uploads.github.com` returns HTTP 401 on the remote proxy token, identical release files are committed under `archives/v0.21.0/` and verified byte-for-byte with SHA-256.
- **Concrete next step:** Move beyond Gaia DR4 5-parameter transit summaries to **epoch/CCD-level Gaia DR4 astrometry jointly modeled with lensing** (so an astrophysical wobble does not inflate its own noise floor via `agis_source_excess_noise`), and combine with higher-precision/higher-cadence space/ground surveys (*Roman* Galactic Bulge Time-Domain Survey, *Rubin*/LSST epoch astrometry/photometry, and MOA-II archival bulk photometry once accessible).

## 5. Figures
![P20 Miss Audit](figures/fig1_p20_miss_audit.png)
![v1 vs v2 vs v3](figures/fig2_v1_v2_v3_comparison.png)
![Sensitivity Curves v3](figures/fig3_sensitivity_curves_v3.png)
![Null and Discovery Plane](figures/fig4_null_and_discovery_plane_v3.png)
![Real Sky Funnel](figures/fig5_real_sky_funnel_v3.png)
