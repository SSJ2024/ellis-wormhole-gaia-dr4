# Phase 39 — Galactic Bulge Discovery Feasibility & Closure of the Untested $u_0$ Encounter Range

## Scope, authorization, and scientific motivation

Phase 38 established quantitatively why our completed `3,234`-star search produced `0` detections (`P(0 | n_0 = 0.1 pc^-3) = 94.8%–99.9%`), but peer review exposed two decisive unvalidated assumptions that must be resolved experimentally before any manuscript consolidation or survey expansion:

1. **Untested impact-parameter gap (`u0 ∈ (0.35, 1.15)`):** In Phase 38, `44.7%` of modeled Northern ZTF sensitivity at $a = 10^5\text{ km}$ and `55.4%` at $a = 10^6\text{ km}$ came from the interior interval $u_0 \in (0.35, 1.15)$ that Phase 36 never directly tested (where Ellis light curves transition from central brightening to the characteristic negative-amplitude/dip crossover), and Phase 36 fixed $D_S = 2\text{ kpc}, D_L = 1\text{ kpc}, v_\perp = 50\text{ km/s}$.
2. **Untested Galactic bulge transfer:** Phase 38's projected `30.5×–263×` per-star exposure boost for deep Galactic bulge sightlines (`~3,318` stars for halo $a = 10^6\text{ km}$ at $n_0 = 0.1\text{ pc}^{-3}$) assumed isolated-star Northern ZTF efficiency transfers unchanged into crowded, blended, higher-noise bulge fields.

Phase 39 tests both assumptions directly using **100% locally archived, checksum-locked data** (zero external network downloads, zero new real-sky searches, zero detector retuning):

- **Frozen detector & physics:** `02_code/phase30_detector.py` (Detector v5), `archives/v0.22.0/phase22_config.json` (`delta_chi2_min = 25.0`), and `02_code/lens.py` remain strictly untouched.
- **Deterministic execution:** Every Phase 39 script and CI check pins `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, and `NPY_DISABLE_CPU_FEATURES="AVX512F,AVX512_SKX,AVX512_CLX,AVX512_CNL,AVX512_ICL,AVX512_SPR"`.
- **Branching:** Stacked on `phase38-population-feasibility` (PR #36).

---

## Objective 1 — Phase 38 Statistical and Modeling Corrections (Completed on PR #36)

All four peer-review weaknesses in Phase 38 were resolved and locked on `phase38-population-feasibility` (commit `34a95e8`):
- Matched `u_0 ∈ [0, 2.0]` (and `[0, 1.85]`) integration ranges for `empirical_anchored` vs `idealized_ceiling` (halo $10^6\text{ km}$ ratio `1.41×`).
- Explicit decomposition into `tested_box_fraction` vs `untested_u0_gap_fraction`.
- Data-driven `conservative_tested_only` sensitivity envelope (`0` in the untested gap; exact Phase 36/37 `ci_lo` inside the tested $u_0$ union), with all $n_{0,95}$ framed as model-conditional Poisson sensitivity bounds.
- Honest Objective 1 local replay caveat, explicit `A1` Gaia TAP authorization record, and idealized-transfer qualification on bulge projections.

---

## Objective 2 — Missing Physical Encounter Range (`u0 ∈ [0.35, 1.15]`) & Realistic Kinematics

Implemented in `02_code/phase39_u0_kinematics.py` using the held-out archived Phase 32 Gaia DR4 + ZTF DR light curves (`archives/v0.32.0/Phase32_Raw_StageB_{Gaia,ZTF}_Receipts.zip`, completely disjoint from Phase 36's 20 cones):

- **Cohort selection (deterministic SHA-256 hash order):** `16` completed Phase 32 stars (`8` from `G060p14` + `8` from `G040p14`) with full ZTF+Gaia overlap and locked real Gaia DR4 EDSD distances $D_{S,i}$ in `03_validation/phase38/data/searched_stars_3234.csv`. Each star is scored on its primary richest ZTF band (`FULL_BAND_CURVE`) using exact raw CSV injection (`phase35_prepare.inject_gaia_al_csv`, `inject_gaia_g_csv`, `inject_ztf_csv`) and frozen Detector v5 (`phase30_detector.load_gaia_real_v5` + `screen_joint_v5`).
- **Arm 2A — Missing `u0` gap at Phase 36 benchmark geometry ($D_S = 2\text{ kpc}, D_L = 1\text{ kpc}, v_\perp = 50\text{ km/s}$):**
  - `a100k_u0_035_075`: $a = 10^5\text{ km}$, $|u_0| \in [0.35, 0.75]$ (`16` Ellis + `16` matched ordinary point-lens controls)
  - `a100k_u0_075_115`: $a = 10^5\text{ km}$, $|u_0| \in [0.75, 1.15]$ (`16` Ellis + `16` matched point controls)
  - `a1M_u0_035_075`: $a = 10^6\text{ km}$, $|u_0| \in [0.35, 0.75]$ (`16` Ellis + `16` matched point controls)
  - `a1M_u0_075_115`: $a = 10^6\text{ km}$, $|u_0| \in [0.75, 1.15]$ (`16` Ellis + `16` matched point controls)
- **Arm 2B — Realistic Galactic population draws (each star's actual Gaia DR4 $D_{S,i}$, physical rate-weighted $D_L \in (0, D_{S,i})$, realistic halo/disk Rice transverse speed $v_\perp$, full $|u_0| \in [0.10, 1.85]$):**
  - `pop_halo_a1M`: Halo isothermal ($v_c = 220\text{ km/s}$), $a = 10^6\text{ km}$ (`16` Ellis + `16` matched point controls)
  - `pop_halo_a100k`: Halo isothermal ($v_c = 220\text{ km/s}$), $a = 10^5\text{ km}$ (`16` Ellis + `16` matched point controls)
  - `pop_disk_a100k`: Galactic disk ($\sigma = 35\text{ km/s}$), $a = 10^5\text{ km}$ (`16` Ellis + `16` matched point controls)
- **Total Objective 2:** `112` Ellis trials + `112` matched ordinary point-lens controls = `224` frozen Detector v5 evaluations. Primary specificity gate: `0/112` ordinary-lens false alarms.

---

## Objective 3 — Archival Gaia DR4 + OGLE-IV / KMTNet Galactic Bulge Feasibility Audit & Detector v5 Transfer

Implemented in `02_code/phase39_bulge_audit.py` strictly from checksum-verified local archives (`archives/v0.18.0/`, `archives/v0.19.0/`, `archives/v0.22.0/`):

1. **Part 3A — Full `2,385`-star archival completeness, crowding, blending, and astrometric quality audit:**
   - Analyzes `phase19_completeness_ledger.csv`, `phase18_discovery_cadences.csv`, and `phase18_val_gd_cadences.csv` across `DISCOVERY_EWS` (`1,679` Galactic bulge stars, $|b|_{\mathrm{med}} = 2.61^\circ$, `448` with KMTNet), `DISCOVERY_GD_BLG` + `VAL_SKY_GD` (`409` inner-disk stars), and `297` OCVS variable controls.
   - Quantifies survival fractions (`bwsb_g175`, `bwsb_g18`, `bwsb_g185`) vs $G$-magnitude bin, exact rejection causes, temporal overlap (`ogle_span_d`), Gaia transit count (`gaia_n`, ecliptic-plane scanning penalty), astrometric precision (`gaia_med_al_err`, `gaia_excess_noise`, `gaia_ruwe`), crowding (`n_neighbors_2arcsec`, `n_in_1arcsec`, `gaia_blended`), and OGLE blending (`fbl`), contrasted directly with Northern $|b|=14^\circ$ ZTF (`3,119` stars).
   - Explicitly notes the selection caveat that `DISCOVERY_EWS` consists of OGLE microlensing alerts (already biased toward stars with OGLE monitoring and finite baseline), while `DISCOVERY_GD` represents inner-disk targets.
2. **Part 3B — Re-audit of all `448` archived Phase 22 bulge Ellis injections + `891` controls (`archives/v0.22.0/scores.csv`):**
   - Measures empirical Detector v4 bulge recovery stratified by $G$-mag bin, $\theta_E$, $t_E$, $|u_0|$, blending $f_I$, and `OGLE+Gaia` vs `OGLE+KMTNet+Gaia`, plus primary failure stages (`failed_cv_null`, `failed_lovo`, `failed_joint_epoch_evidence`, `failed_point_trend_equal`).
3. **Part 3C — Direct frozen Detector v5 Galactic bulge transfer test (`18` archived Phase 18 bulge stars):**
   - Selects `18` `DISCOVERY_EWS` stars (`6` bright $G \le 16.5$, `6` mid $G \in (16.5, 17.5]$, `6` faint $G \in (17.5, 18.0]$; deterministic SHA-256 order among `bwsb_g18 == True` stars with finite `fbl` and raw Gaia DR4 `epoch_astrometry.csv` + `epoch_photometry.csv` in `archives/v0.18.0/`).
   - Runs **raw Gaia DR4 epoch tables through frozen `D30.load_gaia_real_v5`** (measuring real bulge CCD-flag rejection!) and subtracts each star's original EWS event via `phase19_blind._background_for_injection` to obtain the real correlated OGLE+Gaia bulge residual background.
   - Injects `4` realistic bulge halo Ellis wormholes ($D_S = 7.5\text{ kpc}$, physical rate-weighted $D_L$, halo $v_\perp$, star's **actual measured OGLE blending `fbl`**) + `4` matched ordinary point-lens controls per star:
     - `bulge_a1M_u_low` ($a = 10^6\text{ km}$, $|u_0| \in [0.10, 0.35]$) + matched point control
     - `bulge_a1M_u_mid` ($a = 10^6\text{ km}$, $|u_0| \in [0.35, 1.15]$) + matched point control
     - `bulge_a100k_u_low` ($a = 10^5\text{ km}$, $|u_0| \in [0.10, 0.35]$) + matched point control
     - `bulge_a100k_u_mid` ($a = 10^5\text{ km}$, $|u_0| \in [0.35, 1.15]$) + matched point control
   - Total Part 3C: `72` Ellis + `72` matched ordinary point-lens controls = `144` frozen Detector v5 bulge evaluations.

---

## Objective 4 — Gap-Closed Phase 38 Exposure & Genuine Galactic Bulge Discovery Potential

Implemented in `02_code/phase39_bulge_feasibility.py`:

1. **Gap-closed Northern ZTF exposure:** Re-calibrates the Northern ZTF efficiency curve incorporating the new Phase 39 Objective 2 measurements across $u_0 \in [0.35, 1.15]$, validates direct Monte Carlo agreement against Arm 2B realistic halo/disk population draws, and updates the `3,234`-star effective exposure and model-conditional sensitivity bounds with the `(0.35, 1.15)` gap empirically closed.
2. **Empirically calibrated Galactic bulge efficiency & genuine star requirements:** Calibrates a bulge-specific Detector v5 efficiency model $\varepsilon_{\mathrm{bulge}}(\theta_E, t_E, u_0 \mid G, f_{\mathrm{bl}}, \Delta T)$ directly against BOTH Phase 22 (`448` trials) and Phase 39 Part 3C (`72` frozen v5 trials), incorporating actual bulge $G$-dependent `gaia_med_al_err`, blending `fbl`, Gaia transit density, and OGLE overlap duration (`3.73 yr` median, with sensitivity check at `5.0 yr`).
3. **Usable vs enrolled stars required for $n_{0,95} = 0.1\text{ pc}^{-3}$ (and $10^{-2}, 10^{-3}\text{ pc}^{-3}$):** Compares side-by-side:
   - `bulge_bwsb_g18`: general Galactic bulge BWSB ($G \le 18.0$, `35.3%` survival of OGLE-matched bulge stars, weighted across empirical $G$ strata)
   - `bulge_bright_g165`: pre-selected bright Galactic bulge giants ($G \le 16.5$, higher per-star efficiency; reports both `85.1%` quality survival within pre-selected $G \le 16.5$ targets AND `7.1%` yield from unselected OGLE alerts)
   - `bulge_idealized_p38`: Phase 38's untested isolated-transfer benchmark (`3,318` stars at halo $a = 10^6\text{ km}$)
   - `northern_ztf_current` (`1.23 yr`, gap-closed) and `northern_full_5p5yr` (`5.5 yr`, gap-closed)

---

## Integrity and verification

- Unit tests (`tests/test_phase39.py`) verify deterministic cohort selection, physical draw geometry/rate weighting, zero-false-alarm invariants, gap-closed ZTF and bulge efficiency calibration residuals, survival-funnel arithmetic (`enrolled = usable / f_survival`), and checksum locks.
- All outputs and figures under `03_validation/phase39/results/` are checksum-locked in `RESULTS_SHA256SUMS.txt`.
