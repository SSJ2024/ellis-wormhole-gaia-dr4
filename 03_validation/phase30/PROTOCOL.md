# Phase 30 — Bright Isolated Intermediate-Latitude ASAS-SN V3 + Gaia DR4 Search & Detector v5 (`ccd_proc_flags ∈ {0, 8192}`, `n_ccd ≥ 2`)

**Preregistered prior to querying ANY Phase 30 field catalog, downloading ANY Phase 30 Gaia DR4 or ASAS-SN Sky Patrol V3 epoch data, or inspecting ANY real `mag`, `flux`, `limit`, or `centroid_pos_al` values.**
Base commit on `main`: `d40f21e` (tag/release **`v0.29.0`**).

## 1. Scientific Motivation (Directly from Phase 29 `NEXT_STEPS.md`)

1. **Bulge crowding bottleneck:** Phase 29 (`b310/b295/b296`, `75` stars) broke Phase 28's `0/1,050` VVVX antiphase (`61/1,050` joint-rich), yet only **`15/75`** matched ASAS-SN V3 and only **`3/75`** passed `f_frac_16as ≥ 0.50` (bulge median `0.0688`; only `1/75` at `≥ 0.80`), yielding a weak 95% IID UB of `63.2%`. Official Sky Patrol V3 documentation confirms stellar light curves only serve reduced-image aperture photometry (`product=sub_ref` is Solar System-only) and anonymous access allows **500 source requests/day**.
2. **Single non-AGIS transit artifact:** Phase 29's top real-data residual (`b310 4065901468740408448`, `Δχ²_AL = 123.09`, `Δχ²_pt = +64.9..+71.3`) came from **1 transit (`117411436704600158`)** with `ccd_proc_flags = (512, 8192, 528, 528, 528, 528, 528, 528, 528, 528)` (`0x210` on AF2–AF9; `used_by_agis_al = all False`), which bypassed Detector v4's legacy `(cf & 15) in (0, 4, 9) and not (cf & (32 | 1024))` mask.
3. **Phase 30 solution:**
   - Move out of bulge crowding into **4 fixed symmetric intermediate-latitude southern fields (`|b| = 14°`, `l ∈ {10°, 350°}`)** targeting **bright (`12.0 ≤ G ≤ 15.0`), strictly isolated (`f_frac_16as ≥ 0.80`, `n_brighter_16as = 0`) Gaia DR4 stars** (`N = 120`, `30`/field — `240` ASAS-SN V3 requests, safely `< 500/day`), targeting a `>25–35×` jump in unsealed isolated stars (`95% IID UB ≲ 3%`).
   - Introduce a separate preregistered **Detector v5 (`02_code/phase30_detector.py`)** aligning AF CCD cleaning with official Gaia DR4 NSS/exoplanet preprocessing (`ccd_proc_flags ∈ {0, 8192}`, `n_ccd ≥ 2`, **without** filtering on `used_by_agis_al` so genuine large astrometric microlensing excursions are preserved), leaving frozen `phase22_detector.py` and `phase22_config.json` strictly untouched.

## 2. Stage 0 — Detector v5 Audit on Archived Phase 28/29 Data

Without modifying any frozen Phase 22–29 code or results:
1. Audit AF `ccd_proc_flags` distributions across all `75` archived Phase 28 `gaia_al.response` files using strict `usecols` (excluding `centroid_pos_al` and `g_flux`), comparing legacy Filter A, bitmask Filter B (`not (cf & 0x270)` and `n_ccd ≥ 2`), and Gaia DR4 NSS Filter C (`cf ∈ {0, 8192}` and `n_ccd ≥ 2`).
2. Replay the exact `3` already-unsealed Phase 29 stars (`5` full-band curves) under **Detector v5 vs frozen Detector v4**, confirming that `117411436704600158` is rejected from both `ga` and paired `gp`, eliminating the spurious `Δχ²_AL = 123` excursion on `b310 4065901468740408448`.

## 3. Stage A — Fixed Metadata-Only Cohort (`N = 120` Bright Isolated Stars, Zero Epoch Data)

- **4 fixed symmetric intermediate-latitude Galactic fields** (IAU/Hipparcos J2000 Gal → ICRS, cone radius `r = 0.40°`, well outside bulge crowding and ecliptic poles, prime southern ASAS-SN visibility):
  - `G010p14`: `(l=10.0°, b=+14.0°)` → `(RA=259.405609°, Dec=-13.071058°)`
  - `G010m14`: `(l=10.0°, b=-14.0°)` → `(RA=285.609075°, Dec=-26.537548°)`
  - `G350p14`: `(l=350.0°, b=+14.0°)` → `(RA=246.832102°, Dec=-28.546869°)`
  - `G350m14`: `(l=350.0°, b=-14.0°)` → `(RA=275.953060°, Dec=-44.306975°)`
- **Parent query (`gaiadr4.gaia_source LEFT OUTER JOIN gaiadr4.all_source_flags` via UWS async):**
  `phot_g_mean_mag BETWEEN 12.0 AND 15.0` inside each `0.40°` cone.
- **Deterministic metadata cuts (zero epoch flux/centroid/ASAS-SN data used):**
  1. Exclude the union of ALL historical Gaia IDs (`3,614` from Phases 24–26 + `75` from Phases 28–29 = `3,689` IDs).
  2. Require `has_epoch_astrometry == true AND has_epoch_photometry == true`.
  3. Require finite `pmra`, `pmdec` with `hypot(pmra, pmdec) <= 50.0` mas/yr.
  4. Rank deterministically by `SHA256("phase30-isolated-bright-v5-20261229:" + field + ":" + source_id)`.
  5. Query Gaia DR4 `gaiadr4.gaia_source` (`source_id, ra, dec, phot_g_mean_mag`) within `24″` (padded `26″` cones) around deterministic batches of ranked candidates.
  6. Require strict isolation in ASAS-SN's `16″` aperture: **`f_frac_16as >= 0.80` AND `n_brighter_16as == 0`**.
  7. Enroll the first **`30`** qualifying stars per field (**`N = 120` stars total**).
- **Fixed 14-window grid (`WINDOWS_14`, identical to Phase 29 for direct comparison; `120 × 14 = 1,680` source-windows):**
  - `tE = 30 d`: `t0_tcb ∈ {2760, 2820, 2880}`
  - `tE = 60 d`: `t0_tcb ∈ {2720, 2760, 2820, 2880, 3440}`
  - `tE = 120 d`: `t0_tcb ∈ {2680, 2720, 2760, 2820, 2900, 3440}`
- Lock `cohort_lock.csv`, `cohort_windows_lock.csv`, `crowding_gaia_24as.csv`, `historical_exclusions_gaia.csv`, and `stage_a_summary.json` into `STAGE_A_LOCK.sha256` before Stage B.

## 4. Stage B — Signal-Blind Gaia DR4 + ASAS-SN Sky Patrol V3 Joint Cadence (`1,680` Windows)

- **Strict signal sealing:**
  - **Gaia DR4 (`EPOCH_ASTROMETRY`, `EPOCH_PHOTOMETRY`):** parse strictly via `usecols=AA_SAFE/PP_SAFE` (never reading `centroid_pos_al` or `g_flux`). Apply `gaia_transits_v5` (`ccd_proc_flags ∈ {0, 8192}`, `n_ccd ≥ 2`, `< 90 s` AL–G pairing; log legacy v4 count as diagnostic).
  - **ASAS-SN Sky Patrol V3 (`serve_id = 59a069d24cd114b7`, Q5 mask `0x617`):** parse strictly via `ASASSN_INFO_COLS` allowlist (never reading `mag`, `flux`, or `limit`). Require `quality == 'unique'` and `sep_mas <= 1000`. Respect the `500/day` anonymous quota with polite throttling and deterministic `_r1`/`_r2` retry keys (retaining all raw error receipts).
- **Unchanged cadence rules:**
  - ASAS-SN V3 single-band **`12/3/3/10`** (`V` and `g` strictly unmixed).
  - Gaia DR4 **`6/2/2/10`** (`gaia_transits_v5`, `al_scan_diverse ≥ 30°`, `al_median_sigma_mas ≤ 1.0`).
- Report exact unfiltered `joint_rich_primary` out of `1,680` (plus breakdowns by field, band, `t0/tE`, `v5` vs `v4` transit counts, and diagnostic full-DR4 `t0 ∈ [1800, 3560]` timing overlap). Do NOT relax `12/3/3/10` or `6/2/2/10`.
- Lock all Stage B outputs into `STAGE_B_LOCK.sha256` before Stage C.

## 5. Stage C — Hash-Locked Synthetic Validation Gate for Detector v5 (Zero Real Flux/Centroid Read)

- Deterministically select up to **`8` real-timing witnesses (`2`/field, `f_frac_16as ≥ 0.80`)** + `1` ideal high-SNR control.
- Construct **100% synthetic** curves on real timestamps, empirical `mag_err`, catalog-normalized `g_flux_error`, scan angles, parallax factors (exact Gaia TCB days passed to `earth_parallax_en`, verified by regression test), and `agis_source_excess_noise`.
- **Required suites:**
  1. `sim_ellis_bright` (`f_s = 1.0`, `θE ∈ {1, 2, 4, 10} mas`, `|u0| ∈ [0.10, 0.35]`).
  2. `sim_ellis_crowded` (`f_s = f_frac_16as ≥ 0.80`, `θE ∈ {4, 10} mas`).
  3. `sim_ellis_dim_wing` (physical `lens.ellis`, `|u0| ∈ [1.15, 1.85]`, `μ < 1`).
  4. `null_pure`, `alt_point`, `alt_smooth_bump`, `alt_compound` (negative controls).
  5. **`alt_single_nonagis_glitch` (new negative control):** injects 1 synthetic single-CCD-bad transit (`ccd_proc_flags = (512, 8192, 528, ..., 528)`, `used_by_agis_al = all False`, `+15 mas` AL spike, `-3.5%` G dip) mimicking `117411436704600158`. Scored under **Detector v5** (primary) and **Detector v4** (diagnostic comparison) to prove v5 rejects 100% of single-transit `0x210` glitches while preserving Ellis sensitivity.
  6. `sanity_ideal_ellis`, `sanity_ideal_null`, `sanity_ideal_point`.
- **Hash-lock ALL `.npz` arrays into `SIM_LOCK.sha256` strictly BEFORE scoring** (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, environment recorded).
- **Pre-registered Go/No-Go gate (unchanged thresholds — zero weakening):**
  - `0` errors across all trials.
  - `0` false positives across ALL non-Ellis controls (`null_pure`, `alt_point`, `alt_smooth_bump`, `alt_compound`, `alt_single_nonagis_glitch`, `sanity_ideal_null`, `sanity_ideal_point`).
  - `sim_ellis_bright`: `≥ 50%` on `θE ∈ {4, 10} mas` AND `≥ 30%` on `θE = 4 mas`.
  - `sim_ellis_crowded` (`f_frac_16as ≥ 0.80`): `≥ 50%` on `θE ∈ {4, 10} mas`.
  - Only if ALL pass (`real_data_unseal_allowed == True`) may Stage D unseal real `mag`/`flux`/`centroid` values.

## 6. Stage D — Conditional One-Shot Real-Data Search (Detector v5, Zero Tuning)

- Score **ALL** Stage-B qualified stars (`joint_rich_primary == True` AND `f_frac_16as ≥ 0.80`) **once** with frozen Detector v5 (`delta_chi2_min = 25.0`, unchanged thresholds):
  - All unique qualified `(source_id, band)` **full-band curves** (`V` and `g` separately).
  - All qualified **locked `±3·tE` windows**.
- Run frozen Detector v4 strictly as a **secondary diagnostic** on any curve with `v5 dchi2_joint_point ≥ 10.0`, `v5 candidate == True`, or the top-5 residuals, to quantify artifact suppression without tuning v5.
- **If any candidate passes all 10 gates:** perform thorough independent vetting (CCD inspection, `used_by_agis_al`, Gaia NSS/variability flags, external catalogs SIMBAD/VSX/ASAS-SN multi-aperture) before any claim.
- **If `0` candidates pass:** report **EXPLICIT NULL** with exact one-sided 95% IID UB `1 - 0.05^(1/N_unsealed_stars)`. `Survey-ready: NO` (below `N = 2,995`). `Detection claim: FALSE`.

## 7. Verification, Archival & Release

Unit tests (`tests/test_phase30.py`), offline byte-identical replay (`02_code/phase30_verify.py`), CI workflow (`.github/workflows/phase30-checks.yml`), summary figure, `REPORT.md`, `NEXT_STEPS.md`, checksummed `archives/v0.30.0/`, PR → CI → merge → tagged release `v0.30.0`.
