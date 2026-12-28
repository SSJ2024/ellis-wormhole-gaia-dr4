# Phase 19 Pre-Registration Protocol

**Status:** FROZEN PRIOR TO BLIND LOCK (`LOCK.sha256`)
**Date:** 2026-12-28
**Namespace:** `phase19-multisurvey-draws-20261228-v1`
**Field-split namespace:** `phase19-field-split-20261228-v1` (30% DEV / 70% BLIND by disjoint OGLE field ID; 100% of newly fetched `phase19_fresh_ocvs` controls assigned strictly to BLIND)

## 1. Purpose & Relation to Phase 18
Phase 18 (`v0.18.0`, frozen and unmodified) yielded `0/606` recovered `VAL_SKY` Ellis injections (`1` fatal exception) and `0` real candidates. Phase 19 audits and corrects the root causes without modifying any Phase 1–18 module, protocol, or archive:
1. Per-transit CCD projection fallback in `phase19_models._ccd_projection_joint` (`AGIS` where present, else selected CCDs, else transit-level), eliminating the 74.2%–79.7% crash time bomb.
2. Analytic bounded linear `(f_s, f_b)` blending per photometric stream across arbitrary surveys (`OGLE_I`, primary per-site `KMTC`/`KMTS`/`KMTA` I-band, `Gaia_G`).
3. Physics-aware brightening excursion floors (`peak_ratio_ground_min = 1.010`, `peak_ratio_G_min = 1.005`) matching blended moderate-`u0` Ellis physics.
4. Symmetric cross-seeded `ellis <-> point` and equal-freedom `ellis_trend <-> point_trend` (quadratic baseline on streams with `span >= 400 d`), alongside anti-drift `BIC(point_trend) - BIC(ellis) >= 10` and `channel_noncontra_min = -4.0`.
5. Consecutive-pair `p2p_mad` error-bar rescaling for uncatalogued OGLE (`OGLE_GD_B2`, `OCVS`) and KMTNet `pySIS` curves (correcting both OGLE peak-MAD inflation from median `1.33` to `1.005` and KMTNet `pySIS` error underestimation of median `1.815`).
6. Strictly proper, zero-leakage, symmetric training-fold Boltzmann-mixture predictive NLL across discrete mirror modes (`±u0`) in 5-fold visit-balanced conditional Gaia AL CV (`cv_mode = "bimodal"`), preventing artificial chirality-flip failures when holding out the single peak visit while saving and auditing both single-mode and mixture scores.
7. Bright Well-Sampled Baseline (`BWSB`) cohort: `G <= 18.0` (extended stratum `G <= 18.5` also evaluated), `N_Gaia >= 30`, `visits >= 6`, `N_ground >= 150`, `OGLE span >= 400 d`, `N_baseline >= 30`, rank-5 astrometry, excluding OCVS controls.

## 2. Multi-Survey Access & Honest Limitations
- **Integrated (public):** ESA Gaia DR4 (`AL` + `G`), OGLE-IV (`I`), KMTNet 2016–2019 `pySIS` (`I`, 448/448 matched `G <= 18.5` events, 1,840 ok streams; primary best-sampled stream per site `KMTC`/`KMTS`/`KMTA` used in joint fits), and 175 newly fetched blind OCVS controls (`GD_ECL`, `GD_LPV`, `GD_CEP`, `BLG_CEP`, `BLG_RRLYR`).
- **Blocked / unavailable (zero fabrication):** MOA-II 2014–2019 bulk photometry endpoints are offline/403/404/NXDOMAIN (`moa_access_audit.json`). Rubin core DP1/DP2 imaging requires RSP credentials; public HATS collections (`rubin_ppdb`, `rubin_alert_archive`) cover LSSTCam 2025–2026 (~6 yr post-Gaia DR4) with `0` microlensing matches (`rubin_coverage_audit.json`).
- **Prior exposure disclosure:** Existing Phase 18 OGLE-IV and Gaia DR4 epochs were inspected during the Phase 18 root-cause audit. Phase 19 isolates all calibration checks to the deterministic 30% field-disjoint `DEV` split; the 70% `BLIND` split, all KMTNet `pySIS` photometry, all `175` `phase19_fresh_ocvs` controls, and all SHA-256-seeded synthetic draws remain strictly unexamined until `LOCK.sha256` is written.

## 3. DEV Calibration Outcome (Pre-Lock, `dev_v1`)
Executed strictly on `split == 'DEV'` (`24` BWSB + `22` DEV OCVS controls, `749` trials) with default config (`phase19_config.json`, retained unmodified after confirming `point_r4_sin_spot` was stopped by `channel_noncontra_min = -4.0` and 8 adversarial near-misses were stopped by `abs_red_chi2 <= 2.5`):
- Errors / unevaluable: `0/749`
- Negative controls (`adversarial`, `canonical_*`, `compound`, `real_gd`, `real_ocvs`): `0/403`
- Ellis recovery on DEV: `signal_all_prior` `1/75`, `signal_in_overlap` `5/75`, `sensitivity_grid` `5/168`, `sensitivity_benchmark` `8/28`

## 4. Frozen Blind Validation Plan
- `max_bwsb = 60` (`BLIND` `VAL_SKY_GD` + evenly sampled `KMTNet` and `OGLE-only` `BLIND` `DISCOVERY_EWS` BWSB `G <= 18.0` cadences)
- `max_sens = 32` (16 `OGLE+KMTNet+Gaia` + 16 `OGLE+Gaia`, 14 grid/benchmark draws each)
- All `219` `BLIND` OCVS controls (`175` fresh + `44` Phase 18 `BLIND` OCVS)
- FWER threshold: `max(25.0, 2 * ln(N_search / 0.01))` locked via `LOCK.sha256` before any BLIND evaluation.
- Real discovery search runs the exact same frozen detector on all `884` `bwsb_g185` real events (reporting primary `613` `bwsb_g18` and extended `884` `bwsb_g185` separately).
- **Hard stop:** Zero post-hoc threshold tuning on the BLIND split. All failures, errors, sensitivity curves, and real null/candidate outcomes are reported verbatim.
