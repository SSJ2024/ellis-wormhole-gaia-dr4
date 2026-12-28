# Phase 18 — Joint OGLE-IV + Gaia DR4 Ellis Wormhole Search

**Real-data result:** EXPLICIT NULL — 0 surviving candidates across 1758 real OGLE-IV + Gaia DR4 microlensing events (1556 DISCOVERY + 202 VAL_SKY_GD) and 108 real OCVS variable controls.
**Blind VAL_SKY Technical Gate:** `FAIL` (6/8).
**FWER Threshold (alpha=0.01, N=1758):** `dchi2_joint >= 25.000`.
**Historical Phases 1–17 (`v0.17.0`):** preserved untouched (Gaia-only Survey Gate remains `NO-GO`).

## 1. Summary Table
| Subset | Scored/Planned | Candidates | Err/Uneval | Rate | 95% UB (IID) | 95% UB (Cluster) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| VAL_SKY Ellis (r4+r5+r6) | 606/606 | 0 | 1 | 0.00% | 0.493% | 1.472% |
| VAL_SKY Synthetic Non-Ellis | 2424/2424 | 0 | 0 | 0.00% | 0.124% | 1.472% |
| VAL_SKY Real OGLE_GD (observed) | 202/202 | 0 | 0 | 0.00% | 1.472% | 1.472% |
| VAL_SKY Real OCVS Variables | 108/108 | 0 | 0 | 0.00% | 2.736% | 2.736% |
| DISCOVERY Real OGLE+Gaia | 1556/1556 | 0 | 0 | 0.00% | 0.192% | 0.192% |
| All Real OGLE+Gaia Microlensing | 1758/1758 | 0 | 0 | 0.00% | 0.170% | 0.170% |

## 2. Ellis Sensitivity by Throat-Radius Decade (VAL_SKY, chromatic blending)
| Decade Trial | Recovered / Scored | Completeness | 95% CI |
| --- | ---: | ---: | ---: |
| `r4_ellis` | 0/202 | 0.00% | [0.00%, 1.81%] |
| `r5_ellis` | 0/202 | 0.00% | [0.00%, 1.81%] |
| `r6_ellis` | 0/202 | 0.00% | [0.00%, 1.81%] |

## 3. Blind VAL_SKY Per-Trial Breakdown
| Trial | Scored/Planned | Flagged | Err/Uneval | 95% UB (IID) |
| --- | ---: | ---: | ---: | ---: |
| `binary_lens_proxy` | 202/202 | 0 | 0 | 1.472% |
| `eclipse_dip_flare` | 202/202 | 0 | 0 | 1.472% |
| `multivisit_confound` | 202/202 | 0 | 0 | 1.472% |
| `observed` | 310/310 | 0 | 0 | 0.962% |
| `point_chromatic_blend` | 202/202 | 0 | 0 | 1.472% |
| `point_r4_cubic_drift` | 202/202 | 0 | 0 | 1.472% |
| `point_r4_quad_drift` | 202/202 | 0 | 0 | 1.472% |
| `point_r4_sin_spot` | 202/202 | 0 | 0 | 1.472% |
| `point_r5_high_piE` | 202/202 | 0 | 0 | 1.472% |
| `point_r5_scan3` | 202/202 | 0 | 0 | 1.472% |
| `r4_ellis` | 202/202 | 0 | 0 | 1.472% |
| `r4_point` | 202/202 | 0 | 0 | 1.472% |
| `r5_ellis` | 202/202 | 0 | 1 | 1.472% |
| `r5_point` | 202/202 | 0 | 0 | 1.472% |
| `r6_ellis` | 202/202 | 0 | 0 | 1.472% |
| `r6_point` | 202/202 | 0 | 0 | 1.472% |

## 4. Technical Gate Conditions
- PASS: `unit_tests_pass`
- PASS: `blind_complete`
- FAIL: `zero_errors_unevaluable`
- PASS: `zero_synthetic_non_ellis_flags`
- PASS: `zero_ocvs_variable_flags`
- FAIL: `nonzero_ellis_two_decades`
- PASS: `zero_unexplained_gd_flags`
- PASS: `integrity_audit_pass`

## 5. DISCOVERY Locked Gate Attrition
- `failed_al_wobble`: 967
- `failed_gaia_brightening`: 269
- `failed_joint_point`: 256
- `failed_abs_chi2`: 37
- `failed_ogle_brightening`: 25
- `failed_wing_coverage`: 1
- `failed_point_trend`: 1

## 6. Integrity Audit
- Lock verified: `True`
- Arrays reconstructed (`rtol=1e-8, atol=1e-8`): `3340/3340` (missing: `0`, max abs err: `0.000e+00`)
- CV tables verified: `0`

## 7. Data Credits & Limitations
- ESA/Gaia/DPAC — https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/
- OGLE-IV EWS (Udalski et al. 2015), Galactic Disk Microlensing (Mróz et al. 2020), BLG errorbars (Skowron et al. 2016), OCVS (Soszyński et al.).
- Synthetic injections on `VAL_SKY_GD` use point-lens-subtracted residual backgrounds to avoid artificial double-bump collisions; real `observed` trials are 100% untouched.
- OGLE-IV EWS selects microlensing-like brightenings (not an unbiased all-sky survey); rate bounds apply strictly to the searched crossmatched OGLE+Gaia cohort.
- Because locked `VAL_SKY` Ellis sensitivity is `0/606` (due to faint `GD` OGLE `I`-band noise, OGLE seasonal/span gaps, `point_trend` absorption of long-`tE` wings, and `1` `_ccd_projection_joint` bug), the `0.170%` 95% upper bound applies strictly to *detector-flagged candidates*, NOT an astrophysical wormhole population limit.

## 8. Post-Lock Read-Only Diagnostics (do NOT alter locked Phase 18 verdict)
- **Sole `DISCOVERY` Stage-1 survivor (`OGLE-2016-BLG-0059` / Gaia DR4 `4064049685012894080`):** RA=`270.033333`, Dec=`-26.319417` (`l=3.888°, b=-1.437°`, `sep=0.039"`, `0` neighbors within `2"`, `G=19.24`, `BP-RP=4.28`, `ruwe=1.034`, `in_gaia_vari_microlensing=True`). Although `dchi2_joint_point = +26.65` (`red_chi2 = 0.93 / 1.27 / 1.21`), **`point_trend` crushed `ellis` by `dchi2_joint_pt_trend = -54.84` (`dbic = -28.55`) across all three channels (`I = -45.46`, `G = -8.65`, `AL = -0.73`)**, inflating `tE` (`53.7 -> 217.1 d`) and `thetaE` (`4.91 -> 24.81 mas`) to mimic baseline drift.
- **Wing-truncated near-miss (`OGLE-2014-BLG-1798` / Gaia DR4 `4043926152699911424`):** `dchi2_joint_point = +50.85`, `red_chi2 = 1.09 / 0.71 / 1.63`, rejected because `wing_right_wing_n = 0` (2014 EWS `phot.dat` terminates at end of the 2014 season).
- **Single `VAL_SKY` error (`5882451358234169984` / `GD1173.11.33111` / `r5_ellis`):** `_ccd_projection_joint` raised `ValueError('missing AGIS CCDs for transit projection')` because `astrometry_transit.csv` includes selected transits with 0 `agis=True` CCDs. Under a read-only post-lock transit-level fallback (`ccd_df=None`), this event **passed all 8 gates (`PASS_ALL_GATES`, `candidate=True`)**: `dchi2_joint_point = +183.04`, `dchi2_joint_pt_trend = +26.22`, `dbic_smooth = +75.96`, `dbic_double_pt = +237.00`, `dbic_orbit = +198.79`, `cv_point_trend_visit_gap = +9.64`, `cv_point_trend_delete_best_gap = +8.37`, `lovo_al_improvement = +25.33`, `lovo_joint_delta_point = +181.33`.
- **Why `462/606` `VAL_SKY` Ellis draws failed Gate 1 (`dchi2_I_null >= 50`):** on a 60-draw diagnostic sample, faint `GD` stars had median per-epoch `σ_I = 8.75%` vs Gaia `σ_G = 1.85%` (median true OGLE `SNR² = 3.99` vs Gaia `102.98`), `15%` had `true_t0` outside the OGLE time span, and `23.3%` had zero OGLE epochs inside `|t - t0| < tE`.
- See `03_validation/phase18/post_lock_diagnostics.json` for full numbers.
