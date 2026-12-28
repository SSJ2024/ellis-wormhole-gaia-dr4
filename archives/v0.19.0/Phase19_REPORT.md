# Phase 19 Report — Multi-Survey Ellis Wormhole Detector Root-Cause Fix & Hash-Locked Blind Validation

- **Sensitivity verdict:** **NONZERO BLIND SENSITIVITY CONFIRMED**
- **Real discovery verdict (BWSB G ≤ 18.0):** **0 candidate(s)** in 613 events (0 in 884 extended G ≤ 18.5 events).
- **Integrity audit:** `LOCK.sha256` verified = `True`, `.npz` arrays reconstructed = `1942/1942` (missing=`0`, max `|err|` = `0.00e+00`), CV tables verified = `36`.

## 1. Phase 18 Zero-Sensitivity Root Causes (Reproduced & Fixed)
1. **Fatal `_ccd_projection_joint` crash bug (74.2% VAL_SKY / 79.7% DISCOVERY armed):** Phase 18 filtered `ccd.agis` while `dev_prepare.py` selected transits on `ccd.clean`. Fixed with per-transit fallback (`AGIS` where present, else selected CCDs, else transit-level).
2. **Unphysical brightening floors (`peak_ratio_I >= 1.02`, `peak_ratio_G >= 1.01`):** At `u0 = 1.0`, blended Ellis magnification (`f = 0.5`) peaks at `1.015`, killing 137 draws in `G` and 15 high-`dchi2` draws in `I`. Adjusted to physics-aware thresholds frozen on DEV before blind lock.
3. **Asymmetric `point_trend` comparison & draconian per-channel floors:** Phase 18 compared constant-baseline `ellis` against quadratic-baseline `point_trend` (with 9 warm starts for `point_trend` vs 4 for `ellis`) and required `dchi2_I >= 5, dchi2_AL >= 3`. Fixed via symmetric cross-seeded `ellis <-> point` and `ellis_trend <-> point_trend` equal-freedom tests plus cross-survey non-contradiction.
4. **Uncatalogued MAD inflation bug:** `OGLE_GD_B2` had median `mad_scale = 1.33` (max `54.51`; `6059816980526317568` crushed `red_chi2_I` to `0.23`) and `OCVS_LPV` had `75.59`. Replaced with consecutive-pair `p2p_mad`: `OGLE_GD_B2` median dropped to **`1.000`**.
5. **Single-mode chirality-flip CV failure:** Holding out the single peak visit leaves `±u0` mirror modes nearly degenerate (`Δχ² ~ 0.5`), causing single-mode MAP prediction to flip sign and fail CV on genuine Ellis signals. Replaced with a strictly proper, zero-leakage, symmetric training-fold Boltzmann-mixture predictive NLL across `±u0` for `ellis`, `point`, and `point_trend` (saving and auditing both single-mode and mixture scores).
6. **Non-representative faint/sparse `VAL_SKY_GD` & out-of-window draws:** Rebuilt search around Bright Well-Sampled Baseline (`BWSB`: `G <= 18.0`, `N_Gaia >= 30`, `visits >= 6`, `N_ground >= 150`, `OGLE span >= 400 d`, `N_baseline >= 30`), separating `all_prior` vs `in_overlap` regimes and adding explicit completeness accounting.

## 2. Multi-Survey Data Integration & Provenance
- **OGLE-IV + Gaia DR4:** `2005` base sources ingested cleanly; `613` pass primary `BWSB (G <= 18.0)` (`397` at `G <= 17.5`, `884` at `G <= 18.5`).
- **KMTNet (2016–2019 pySIS I-band, PUBLIC):** Integrated with verified sign convention `F = 10^(-0.4*(mag-28)) = F_ref - Delta_flux`, `p2p_mad` error rescaling, and 0.5-day inverse-variance binning. **`312`** primary BWSB events carry live KMTNet multi-site photometry; cross-calibration across `1533` streams yields median `r = 0.9068` (median `err_scale = 1.764`).
- **Fresh OCVS negative controls (100% BLIND):** `175` newly acquired OGLE+Gaia variable stars (`GD_ECL`, `GD_LPV`, `GD_CEP`, `BLG_CEP`, `BLG_RRLYR`), never used in Phase 18 or Phase 19 DEV.
- **MOA-II (`UNAVAILABLE_EXTERNAL_ENDPOINTS`):** All public bulk MOA-II 2014-2019 alert photometry endpoints timed out, returned HTTP 403/404, or failed DNS/routing from the acquisition host. NASA Exoplanet Archive hosts documentation/planetary summaries only; Zenodo holds isolated historical planet-search events (mostly 2005-2007). Remaining step: Obtain authorized mirror access or private collaboration export of 2014-2019 MOA-II MOA-Red DIA light curves (e.g. if moaprime.massey.ac.nz/moaarchive is restored) and ingest via independent baseline/p2p calibration.
- **Rubin Observatory LSST (public HATS):** Checked `7` public Parquet partitions (`rubin_ppdb` + `rubin_alert_archive`); **`1`** matches `<= 2"` across `2005` targets. Public Rubin PPDB/Alert Archive covers LSSTCam 2025-12 to 2026-11 (~6 years after Gaia DR4 2014-08 to 2020-01) and yields 1 match(es) <= 2 arcsec (0 microlensing, 1 OCVS variable control) across 2005 Phase 19 targets; full Rubin DP1/DP2 forced photometry requires RSP data-rights credentials.

## 3. Hash-Locked BLIND Validation Results
- **FWER threshold locked:** `delta_chi2_min = 25.000` (`alpha = 0.01`)
- **`signal_all_prior` (`r4/r5/r6_ellis`, full Gaia span):** **0/180** (0.00%; 95% CI [0.00%, 2.03%]; 95% UB IID 1.65%, source-cluster 4.87%, err=0)
- **`signal_in_overlap` (`ov4/ov5/ov6_ellis`, guaranteed overlap):** **6/180** (3.33%; 95% CI [1.23%, 7.11%]; 95% UB IID 6.47%, source-cluster 18.79%, err=0)
- **`sensitivity_grid` (`tE x |u0| x thetaE`):** **10/384** (2.60%; 95% CI [1.26%, 4.74%]; 95% UB IID 4.38%, source-cluster 33.69%, err=0)
- **`sensitivity_benchmark` (`tE=120 d, |u0|=0.35, thetaE=4/10 mas`):** **8/64** (12.50%; 95% CI [5.55%, 23.15%]; 95% UB IID 21.43%, source-cluster 37.19%, err=0)
- **ALL negative controls combined (point + adversarial + old & fresh OCVS):** **0/1059** (0.00%; 95% CI [0.00%, 0.35%]; 95% UB IID 0.28%, source-cluster 1.07%, err=0)
- **Fresh OCVS controls (`phase19_fresh_ocvs`, untouched):** **0/175** (0.00%; 95% CI [0.00%, 2.09%]; 95% UB IID 1.70%, source-cluster 1.70%, err=0)

### Sensitivity Curves Summary
| Dimension | Bin | Recovered / N | Efficiency | 95% CI | Errors |
|---|---|---|---|---|---|
| `tE_days_grid` | `15d` | 0/32 | 0.0% | [0.0%, 10.9%] | 0 |
| `tE_days_grid` | `30d` | 0/38 | 0.0% | [0.0%, 9.3%] | 0 |
| `tE_days_grid` | `60d` | 2/85 | 2.4% | [0.3%, 8.2%] | 0 |
| `tE_days_grid` | `120d` | 7/83 | 8.4% | [3.5%, 16.6%] | 0 |
| `tE_days_grid` | `240d` | 1/82 | 1.2% | [0.0%, 6.6%] | 0 |
| `tE_days_grid` | `480d` | 0/32 | 0.0% | [0.0%, 10.9%] | 0 |
| `tE_days_grid` | `900d` | 0/32 | 0.0% | [0.0%, 10.9%] | 0 |
| `abs_u0_grid` | `0.15` | 3/76 | 3.9% | [0.8%, 11.1%] | 0 |
| `abs_u0_grid` | `0.35` | 1/77 | 1.3% | [0.0%, 7.0%] | 0 |
| `abs_u0_grid` | `0.60` | 2/77 | 2.6% | [0.3%, 9.1%] | 0 |
| `abs_u0_grid` | `0.90` | 3/81 | 3.7% | [0.8%, 10.4%] | 0 |
| `abs_u0_grid` | `1.20` | 1/73 | 1.4% | [0.0%, 7.4%] | 0 |
| `thetaE_mas_grid` | `0.5` | 0/98 | 0.0% | [0.0%, 3.7%] | 0 |
| `thetaE_mas_grid` | `1.5` | 0/92 | 0.0% | [0.0%, 3.9%] | 0 |
| `thetaE_mas_grid` | `4.0` | 3/100 | 3.0% | [0.6%, 8.5%] | 0 |
| `thetaE_mas_grid` | `10.0` | 7/94 | 7.4% | [3.0%, 14.7%] | 0 |
| `G_mag_grid` | `<=16.0` | 0/36 | 0.0% | [0.0%, 9.7%] | 0 |
| `G_mag_grid` | `16-17` | 7/144 | 4.9% | [2.0%, 9.8%] | 0 |
| `G_mag_grid` | `17-17.5` | 0/60 | 0.0% | [0.0%, 6.0%] | 0 |
| `G_mag_grid` | `17.5-18.0` | 3/144 | 2.1% | [0.4%, 6.0%] | 0 |
| `survey_mode_grid` | `OGLE+Gaia` | 5/192 | 2.6% | [0.9%, 6.0%] | 0 |
| `survey_mode_grid` | `OGLE+KMTNet+Gaia` | 5/192 | 2.6% | [0.9%, 6.0%] | 0 |
| `tE_days_overlap_prior` | `<=30d` | 0/12 | 0.0% | [0.0%, 26.5%] | 0 |
| `tE_days_overlap_prior` | `30-60d` | 1/14 | 7.1% | [0.2%, 33.9%] | 0 |
| `tE_days_overlap_prior` | `60-120d` | 3/29 | 10.3% | [2.2%, 27.4%] | 0 |
| `tE_days_overlap_prior` | `120-240d` | 1/35 | 2.9% | [0.1%, 14.9%] | 0 |
| `tE_days_overlap_prior` | `240-500d` | 1/37 | 2.7% | [0.1%, 14.2%] | 0 |
| `tE_days_overlap_prior` | `>500d` | 0/53 | 0.0% | [0.0%, 6.7%] | 0 |
| `thetaE_mas_overlap_prior` | `<=1.0` | 0/57 | 0.0% | [0.0%, 6.3%] | 0 |
| `thetaE_mas_overlap_prior` | `1-2.5` | 0/32 | 0.0% | [0.0%, 10.9%] | 0 |
| `thetaE_mas_overlap_prior` | `2.5-5` | 2/36 | 5.6% | [0.7%, 18.7%] | 0 |
| `thetaE_mas_overlap_prior` | `5-10` | 1/21 | 4.8% | [0.1%, 23.8%] | 0 |
| `thetaE_mas_overlap_prior` | `>10` | 3/34 | 8.8% | [1.9%, 23.7%] | 0 |
| `abs_u0_overlap_prior` | `<=0.3` | 2/26 | 7.7% | [0.9%, 25.1%] | 0 |
| `abs_u0_overlap_prior` | `0.3-0.6` | 1/28 | 3.6% | [0.1%, 18.3%] | 0 |
| `abs_u0_overlap_prior` | `0.6-0.9` | 2/26 | 7.7% | [0.9%, 25.1%] | 0 |
| `abs_u0_overlap_prior` | `0.9-1.2` | 1/21 | 4.8% | [0.1%, 23.8%] | 0 |
| `abs_u0_overlap_prior` | `>1.2` | 0/79 | 0.0% | [0.0%, 4.6%] | 0 |
| `G_mag_overlap_prior` | `<=16.0` | 1/24 | 4.2% | [0.1%, 21.1%] | 0 |
| `G_mag_overlap_prior` | `16-17` | 1/57 | 1.8% | [0.0%, 9.4%] | 0 |
| `G_mag_overlap_prior` | `17-17.5` | 1/39 | 2.6% | [0.1%, 13.5%] | 0 |
| `G_mag_overlap_prior` | `17.5-18.0` | 3/60 | 5.0% | [1.0%, 13.9%] | 0 |
| `survey_mode_overlap_prior` | `OGLE+Gaia` | 3/84 | 3.6% | [0.7%, 10.1%] | 0 |
| `survey_mode_overlap_prior` | `OGLE+KMTNet+Gaia` | 3/96 | 3.1% | [0.6%, 8.9%] | 0 |
| `benchmark` | `sens_bench_th10` | 6/32 | 18.8% | [7.2%, 36.4%] | 0 |
| `benchmark` | `sens_bench_th4` | 2/32 | 6.2% | [0.8%, 20.8%] | 0 |

### Failure / Rejection Breakdown
- `signal_all_prior`: `{"failed_ground_brightening": 99, "failed_al_wobble": 46, "failed_gaia_brightening": 11, "failed_abs_chi2": 10, "failed_joint_point": 9, "failed_wing_coverage": 3, "failed_point_trend_equal": 1, "failed_cv_point": 1}`
- `signal_in_overlap`: `{"failed_ground_brightening": 86, "failed_al_wobble": 43, "failed_abs_chi2": 18, "failed_gaia_brightening": 14, "PASS_ALL_GATES": 6, "failed_wing_coverage": 5, "failed_joint_point": 5, "failed_cv_null": 2, "failed_cv_point_trend": 1}`
- `sensitivity_grid`: `{"failed_al_wobble": 150, "failed_ground_brightening": 106, "failed_abs_chi2": 65, "failed_gaia_brightening": 30, "failed_wing_coverage": 12, "PASS_ALL_GATES": 10, "failed_joint_point": 3, "failed_ground_single_night": 2, "failed_cv_point": 2, "failed_cv_null": 1, "failed_cv_point_trend": 1, "failed_cv_smooth": 1, "failed_channel_noncontradiction": 1}`
- `real_fresh_ocvs`: `{"failed_ground_brightening": 127, "failed_al_wobble": 43, "failed_abs_chi2": 5}`
- `discovery (BWSB G<=18)`: `{"failed_al_wobble": 416, "failed_joint_point": 93, "failed_gaia_brightening": 86, "failed_abs_chi2": 13, "failed_ground_brightening": 4, "failed_wing_coverage": 1}`

## 4. Real Discovery Search & Honest Limitations
- Primary `BWSB (G <= 18.0)`: **0/613** (0.00%; 95% CI [0.00%, 0.60%]; 95% UB IID 0.49%, source-cluster 0.49%, err=0)
- Extended `G <= 18.5`: **0/884** (0.00%; 95% CI [0.00%, 0.42%]; 95% UB IID 0.34%, source-cluster 0.34%, err=0)
- **Prior exposure disclosure:** Underlying OGLE-IV and Gaia DR4 epochs of the existing Phase 18 catalog were inspected during the Phase 18 root-cause audit; Phase 19 isolates all new threshold tuning to the deterministic 30% field-disjoint `DEV` split while keeping the 70% `BLIND` split, all KMTNet `pySIS` photometry, all `phase19_fresh_ocvs` controls, and all SHA-256-seeded injections strictly untouched until `LOCK.sha256` was written.
- **External survey blockers:** Zero MOA-II or Rubin data were fabricated. MOA requires restored/authorized mirror access; Rubin DP1/DP2 imaging requires RSP data-rights credentials and public LSSTCam alerts (2025–2026) do not overlap Gaia DR4 (2014–2020).

## 5. Figures
![Phase 18 vs Phase 19](figures/fig1_phase18_vs_phase19.png)
![KMTNet Cross-Calibration and Survey Timeline](figures/fig2_multisurvey_xcal_timeline.png)
![Sensitivity Curves](figures/fig3_sensitivity_curves.png)
![Discovery and Controls Plane](figures/fig4_discovery_and_controls.png)
