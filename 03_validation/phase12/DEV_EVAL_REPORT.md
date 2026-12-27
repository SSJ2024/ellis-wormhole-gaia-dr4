# Phase 12 Exploratory Competitor Evaluation (Development-Only on Phase 11 P10 Flags)

> **Warning:** Retrospective development analysis on Phase 11 conditional flags (`n_P9=88`, `n_P10=74`, Ellis P10=`56`, Non-Ellis P10=`18`). NOT an independent validation rate.

## Rule Comparison (Nested Within Phase 10)

| Candidate rule | Ellis retained | Non-Ellis surviving | multivisit_confound | visit_artifact | scan_correlated |
| --- | --- | --- | --- | --- | --- |
| P10 baseline | 56/56 (100.0%) | 18/18 (100.0%) | 8 | 4 | 5 |
| LOVO leverage refit only | 56/56 (100.0%) | 14/18 (77.8%) | 8 | 0 | 5 |
| Scan BIC >= 0 (k=2,3) | 56/56 (100.0%) | 11/18 (61.1%) | 8 | 2 | 0 |
| Scan Δχ² >= 0 (k=2,3) | 56/56 (100.0%) | 12/18 (66.7%) | 8 | 3 | 0 |
| Smooth BIC >= 0 | 56/56 (100.0%) | 9/18 (50.0%) | 3 | 2 | 3 |
| Smooth Δχ² >= 0 | 56/56 (100.0%) | 9/18 (50.0%) | 3 | 2 | 3 |
| LOVO + Scan BIC >= 0 | 56/56 (100.0%) | 9/18 (50.0%) | 8 | 0 | 0 |
| LOVO + Scan BIC >= 0 + Smooth BIC >= 0 | 56/56 (100.0%) | 4/18 (22.2%) | 3 | 0 | 0 |
| LOVO + Scan Δχ² >= 0 + Smooth Δχ² >= 0 | 56/56 (100.0%) | 4/18 (22.2%) | 3 | 0 | 0 |
| LOVO + Scan BIC >= -5 + Smooth BIC >= -5 | 56/56 (100.0%) | 5/18 (27.8%) | 4 | 0 | 0 |

## Per-Case Non-Ellis P10 Survivors

| cohort | source_id | trial | truth | lovo_pass | min_delta | worst_reasons | scan2_Δχ² | scan3_Δχ² | scan_best_ΔBIC | smooth_Δχ² | smooth_ΔBIC |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| calibration | 4533354924589336448 | double_visit_artifact_0 | double_visit_artifact | True | 49.60 | is_top_gap | +1707.07 | +1078.69 | +1073.01 | +2.35 | +2.35 |
| calibration | 2036865047305638656 | multivisit_confound_1 | multivisit_confound | True | 34.51 | cf_top_ellis_pull;is_top_gap | +72.83 | +78.87 | +67.35 | -79.34 | -79.34 |
| calibration | 2036865047305638656 | multivisit_confound_2 | multivisit_confound | True | 153.38 | is_top_gap | +365.78 | +365.78 | +360.30 | -62.07 | -62.07 |
| calibration | 2969582242912996992 | multivisit_confound_1 | multivisit_confound | True | 59.74 | is_top_gap | +1261.40 | +1212.69 | +1207.27 | +19.45 | +19.45 |
| calibration | 4056877364497407616 | multivisit_confound_0 | multivisit_confound | True | 20.14 | is_top_gap | +61.83 | +57.97 | +53.06 | -2.75 | -2.75 |
| calibration | 4056890081897291648 | multivisit_confound_1 | multivisit_confound | True | 73.81 | is_top_gap;is_top_ellis_chi2 | +207.85 | +187.35 | +182.47 | -17.49 | -17.49 |
| calibration | 4057208905910635264 | multivisit_confound_1 | multivisit_confound | True | 30.06 | is_top_gap | +104.50 | +116.40 | +99.64 | +19.47 | +19.47 |
| calibration | 4057512160661005312 | multivisit_confound_2 | multivisit_confound | True | 159.17 | is_top_gap | +305.80 | +305.17 | +300.47 | -26.47 | -26.47 |
| calibration | 4534263086833871744 | multivisit_confound_1 | multivisit_confound | True | 326.92 | is_top_gap | +6452.32 | +6455.66 | +6446.81 | +227.40 | +227.40 |
| calibration | 2969217308132908928 | scan_correlated_2 | scan_correlated | True | 27.92 | is_top_gap | -277.20 | -198.33 | -282.88 | -82.61 | -82.61 |
| calibration | 2975388763821074432 | scan_correlated_0 | scan_correlated | True | 280.55 | is_top_gap;is_top_ellis_chi2 | -107.19 | -104.69 | -112.73 | -77.66 | -77.66 |
| calibration | 4533135090986091392 | scan_correlated_2 | scan_correlated | True | 46.45 | cf_top_gain;cf_abs_gain;is_top_gap | -16.21 | +23.69 | -21.90 | +4.99 | +4.99 |
| calibration | 4534263086833871744 | scan_correlated_2 | scan_correlated | True | 32.32 | cf_top_gain;cf_abs_gain;is_top_gap | -119.05 | +140.06 | -124.57 | +246.66 | +246.66 |
| transfer | 5330615371426028416 | scan_correlated_0 | scan_correlated | True | 21.66 | cf_top_gain;cf_abs_gain;is_top_gap | -27.92 | +21.02 | -33.00 | +12.90 | +12.90 |
| calibration | 2967991764985559808 | visit_artifact_1 | visit_artifact | False | 7.96 | cf_top_ellis_pull | +89.79 | +162.00 | +84.12 | +23.65 | +23.65 |
| calibration | 2969217308132908928 | visit_artifact_1 | visit_artifact | False | 3.25 | cf_top_ellis_pull | +265.76 | +181.84 | +176.16 | -2.87 | -2.87 |
| calibration | 2969582242912996992 | visit_artifact_0 | visit_artifact | False | 3.78 | cf_top_ellis_pull | +5.57 | +4.43 | -0.99 | +0.28 | +0.28 |
| calibration | 4533354924589336448 | visit_artifact_0 | visit_artifact | False | 0.21 | cf_top_ellis_pull | -6.15 | +574.04 | -11.83 | -10.89 | -10.89 |

## Dropped True Ellis P10 Cases (If Any Under Combined Rule: LOVO + Scan BIC>=0 + Smooth BIC>=0)

_No true Ellis P10 cases dropped under LOVO + Scan BIC>=0 + Smooth BIC>=0._

## Leave-Two-Visits-Out (L2VO) Prototype Evaluation (`n_P10=74`)

Evaluated across all 74 Phase 11 P10 flags (56 Ellis + 18 non-Ellis; `max_visits=4`, up to `C(4,2)=6` pairs, same refit thresholds `delta >= 15.0` and `ellis_improvement >= 25.0`). Raw batch results are saved in [`l2vo_eval_scores.csv`](l2vo_eval_scores.csv).

| Rule (nested within Phase 10) | Ellis retained | Non-Ellis surviving | `multivisit_confound` | `visit_artifact` | `scan_correlated` | `double_visit_artifact` |
| --- | --- | --- | --- | --- | --- | --- |
| P10 baseline | 56/56 (100.0%) | 18/18 (100.0%) | 8 | 4 | 5 | 1 |
| LOVO only | 56/56 (100.0%) | 14/18 (77.8%) | 8 | 0 | 5 | 1 |
| L2VO only (raw; unanimous `pairs=0/0` fails) | 54/56 (96.4%) | 11/18 (61.1%) | 8 | 0 | 3 | 0 |
| L2VO only (with runner-up fallback) | 55/56 (98.2%) | 11/18 (61.1%) | 8 | 0 | 3 | 0 |
| LOVO + L2VO(raw) + Scan BIC≥0 + Smooth BIC≥0 | 54/56 (96.4%) | 3/18 (16.7%) | 3 | 0 | 0 | 0 |
| **Locked Phase 12 (LOVO + L2VO fallback + Scan BIC≥0 + Smooth BIC≥0)** | **55/56 (98.2%)** | **3/18 (16.7%)** | **3** | **0** | **0** | **0** |

### Key L2VO Cases
- **Caught `double_visit_artifact` survivor:** `calibration 4533354924589336448 double_visit_artifact_0` failed on exact corrupted pair **`40;51`** (`l2vo_min_delta = 0.35`, `l2vo_min_improvement = 2.8`).
- **Additional `scan_correlated` rejections by L2VO alone:** `4534263086833871744/scan_correlated_2` (`minD = −29.74`) and `2969217308132908928/scan_correlated_2` (`minD = 11.37`).
- **Dropped true Ellis P10 case (1/56):** `transfer 1518562314012995328 r5_0_ellis` (`l2vo_min_delta = 11.60`, `l2vo_min_improvement = 146.8`, worst pair `35;37`). Recall delta: `−1.79%` relative to P10 (`−0.27 pp` across all 368 Ellis trials).
- **Post-batch unanimous-visit fallback check:** `calibration 2975388763821074432 r6_1_ellis` returned `pairs=0/0` in the raw batch because all 6 nomination criteria unanimously selected visit `0`. Adding the deterministic `cf_runnerup_ellis_pull` fallback formed pair **`(0;1)`**, which **passed** (`delta = 16.41`, `ellis_improvement = 204.4`).

