# Phase 32 — Public ZTF DR (`zg`/`zr`/`zi`) + Gaia DR4 `ruwe`/`nss_multiplicity` Scaling Beyond ASAS-SN V3 & Release-Asset Fix

**Preregistered prior to enrolling the Phase 32 cohort, downloading any ZTF/Gaia epoch records, running Stage C, inspecting any real `mag`, `flux`, `limit`, or `centroid_pos_al` values, or running Stage D.**
Base commit on `main`: `341d2b3` (PR #25 merge commit, tag/release **`v0.31.0`**).

## 1. Scientific Motivation (Directly from Phase 31 `NEXT_STEPS.md`)

1. **Break the anonymous ASAS-SN V3 `500 req/day` bottleneck:** Phase 31 (`v0.31.0`) achieved **`115 / 120` (`95.8%`) joint-rich yield** on bright isolated `|b| = 14°` stars (`EXPLICIT NULL: 0/115`, 95% IID UB `2.57%`), leaving `N = 2,995` (`≤ 0.10%`) survey-readiness bottlenecked by ASAS-SN V3's anonymous daily request cap. Phase 31 `NEXT_STEPS.md` identified public **ZTF DR (`zg`/`zr`/`zi`)** in northern/equatorial `|b| = 10°–20°` fields as the primary bulk-scalable route, targeting the **2018–2019.8 Gaia DR4 overlap (`t_tcb ∈ [2997, 3576]`)** where Phase 31's own peak Gaia DR4 window distribution sits (`t0 = 3200–3350`).
   - Preliminary schema/feasibility probe confirmed live public access to IRSA ZTF DR `nph_light_curves` (`~115–249` clean pre-DR4 distinct nights in `zg`/`zr` at `G040p14`/`G060p14`/`G060m14`, `~1–2″` PSF, zero anonymous daily cap) and Gaia DR4 `gaiadr4.gaia_source` (`ruwe`, `astrometric_excess_noise`) + `gaiadr4.nss_multiplicity`.
2. **Fetch Gaia DR4 `ruwe` and `nss_multiplicity` in Stage A metadata:** Pair catalog `ruwe`, `astrometric_excess_noise`, and `nss_multiplicity` (`number_of_pairs`) directly with Phase 31's offline astrometric-excess diagnostic (`phase31_binary_diag.py`) on the real Stage D cohort.
3. **Promote retry-aware receipt resolution to a shared tested helper:** Extract `resolve_receipt_path` into `02_code/phase32_common.py` so transient HTTP `503` base receipts never shadow valid `_r1`/`_r2` HTTP `200` retries in any Stage B/D loader.
4. **Fix the sole Phase 31 release blocker (`v0.31.0` `assets=[]`, HTTP `401` on `uploads.github.com`):**
   - Diagnosis confirmed `api.github.com` returns `HTTP 200` (`admin/push` permissions on `SSJ2024/ellis-wormhole-gaia-dr4`), while direct `gh release upload` from the remote environment hits `HTTP 401: Bad credentials` on `uploads.github.com` (affecting `v0.18.0`–`v0.31.0`, all `assets=[]`).
   - Fix via a canonical GitHub Actions workflow (`.github/workflows/release-assets.yml`) with explicit `permissions: contents: write` using GitHub's native `${{ github.token }}` to checksum-verify and attach `archives/<tag>/*` plus the corresponding phase `REPORT.md` to both **`v0.31.0`** and **`v0.32.0`**, then verify non-empty assets via the GitHub API.
5. **Honest Phase 31 baseline carried forward (zero modification):**
   - Phase 31 (`v0.31.0`, ASAS-SN V3 + Gaia DR4, `WINDOWS_99`): `115/120` unique bright isolated stars (`180` curves: `114 V + 66 g`, `718` window-bands; `5` remain sealed), Stage C `PASS` (`0/176` errors, `0/76` FP, `27/32 = 84.4%` bright `θ4,10`, `12/16 = 75.0%` `θ4`, `13/16 = 81.25%` isolated `f16 ≥ 0.80`, `9/16 = 56.25%` physical `sim_ellis_dim_wing`, `4/4` ideal control; glitch median `Δχ²_AL: 4,005.4 → 4.004`), Stage D **EXPLICIT NULL (`0/115` total, `0/82` new, `0/180` curves, `0/718` window-bands; 95% IID UB `2.57%` combined, `3.59%` new)**. `Survey-ready: NO`. `Detection claim: FALSE`.

## 2. Frozen Predecessor & Detector Policy

- Frozen `phase22_detector.py`, `phase22_config.json`, `phase30_detector.py` (`screen_joint_v5`: `ccd_proc_flags ∈ {0, 8192}`, `n_ccd ≥ 2`, zero `used_by_agis_al` cut, `delta_chi2_min = 25.0`), `phase31_*.py`, and Phases 22–31 result directories remain **strictly untouched**.
- All CI invariants retained: `test_earth_parallax_matches_gaia_dr4_al`, `test_v5_eliminates_transit_117411436704600158_without_agis_cut`, and `test_resolve_receipt_prefers_http200_retry`.

## 3. Stage A — Metadata-Only Enrollment (`N = 160`, `ruwe` + `nss_multiplicity` + `24″` Crowding)

- **4 symmetric northern/equatorial `|b| = 14°` fields** (`CONE_RADIUS_DEG = 0.40°`, `dec ∈ [-0.2°, +30.2°]`):
  - `G040p14` (`l=40°, b=+14°`, `ra=273.375214, dec=+12.507728`)
  - `G040m14` (`l=40°, b=-14°`, `ra=298.508951, dec=-0.232256`)
  - `G060p14` (`l=60°, b=+14°`, `ra=281.932754, dec=+30.216623`)
  - `G060m14` (`l=60°, b=-14°`, `ra=308.603416, dec=+16.418175`)
- **Magnitude range:** `G ∈ [13.5, 16.0]` (avoids ZTF saturation at `r ≲ 13.0` while maintaining Gaia DR4 `al_median_sigma_mas ≤ 1.0`).
- **Deterministic SHA-256 ordering** (`NS = 'phase32-ztf-dr-ruwe-v5-20261230'`), enrolling **`40` stars per field (`N = 160` total)** meeting:
  - Disjoint from all historical Gaia IDs (Phases 1–31 union, including all `120` Phase 30/31 stars).
  - `has_epoch_astrometry == true` AND `has_epoch_photometry == true` (via `LEFT OUTER JOIN gaiadr4.all_source_flags`).
  - Proper motion finite and `hypot(pmra, pmdec) ≤ 50 mas/yr`.
  - Strict isolation matching Phase 30/31 apples-to-apples: **`f_frac_16as ≥ 0.80` AND `n_brighter_16as == 0`** (also computing and archiving `4″`, `8″`, and `24″` crowding metrics, including `n_nbr_2as == 0` check for unambiguous ZTF 1-to-1 matching).
- **Catalog multiplicity metadata:** Fetch `ruwe`, `astrometric_excess_noise`, and `LEFT OUTER JOIN gaiadr4.nss_multiplicity` (`nss_number_of_pairs`) for every parent star; archive without applying a primary `ruwe` veto (diagnostic pairing only, preserving an unbiased search sample).
- Lock all Stage A outputs into `STAGE_A_LOCK.sha256` before Stage B.

## 4. Stage B — Signal-Blind ZTF DR (`zg`/`zr`/`zi`) + Gaia DR4 `WINDOWS_99` Cadence Audit

- **Strict signal sealing:**
  - Raw Gaia DR4 CSV receipts saved under `raw_gaia/` with SHA-256; parsed strictly with `AA_SAFE`/`PP_SAFE` (no `centroid_pos_al`, `g_flux`, `g_flux_mag`).
  - Raw ZTF DR `nph_light_curves` CSV receipts (`POS=CIRCLE ra dec 0.000556`, `BAD_CATFLAGS_MASK=32768`, `FORMAT=CSV`) saved under `raw_ztf/` with SHA-256; parsed strictly with `SAFE_ZTF_COLS = ('oid', 'expid', 'hjd', 'mjd', 'magerr', 'catflags', 'filtercode', 'ra', 'dec', 'limitmag')` (**`mag` NEVER parsed in Stage B**).
- **Clean epoch & 1-to-1 ZTF `oid` selection (signal-blind):**
  - Keep rows with `catflags == 0`, finite `mjd`, `0 < magerr < 1.0`, valid `(ra, dec)` within `2.0″` of Gaia DR4.
  - Because ZTF assigns distinct `oid`s across overlapping survey `field`/`ccdid`/`qid` footprints, require zero Gaia DR4 neighbors within `2″` (`n_nbr_2as == 0` from Stage A), keep `oid`s with ≥ `1` epoch within `1.0″` and median position ≤ `1.0″` of Gaia DR4, and select the **single richest `oid` per `(source_id, filtercode)`** (maximum clean epoch count; tie-break smallest numeric `oid`) so zeropoints from different ZTF fields are **never mixed**.
- **Exact `WINDOWS_99` grid & unchanged cadence rules:**
  - `t0_tcb ∈ {1900, 1950, …, 3500}` (`50 d` step) × `tE_days ∈ {30, 60, 120}` = **`99` windows** (`160 × 99 = 15,840` source-windows).
  - Single-band unmixed **`12/3/3/10`** (`zg`, `zr`, `zi` evaluated separately; emit every qualifying `(source_id, band, t0, tE)` window-band!). Also record `pre_dr4_outside_nights` (`t_tcb ≤ 3576`) as a diagnostic audit column.
  - Gaia DR4 **`6/2/2/10`** (`gaia_transits_v5`, `al_scan_diverse ≥ 30°`, `al_median_sigma_mas ≤ 1.0`).
- Lock all Stage B outputs into `STAGE_B_LOCK.sha256` before Stage C.

## 5. Stage C — Hash-Locked Synthetic Validation Gate Across ZTF `zg` & `zr`

- Deterministically select **`8` distinct real-timing witnesses (`1 zg + 1 zr` per field across `G040p14`, `G040m14`, `G060p14`, `G060m14`, all `f_frac_16as ≥ 0.80`)**, picking scarce band cells first to guarantee 8 unique `source_id`s (tie-break: `tE = 120 d`, highest `al_outside`, highest `f_frac_16as`, brightest `G`), plus `1` ideal high-SNR control.
- Zero real flux/mag/limit/centroid read (`usecols=AA_SAFE/PP_SAFE` and `ztf_times.csv` timing/`mag_err` only).
- Same `176` hash-locked trials (`SIM_LOCK.sha256` written strictly before scoring, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`):
  - `sim_ellis_bright` (`64`), `sim_ellis_crowded` (`f_s = f_frac_16as ≥ 0.80`, `16`), `sim_ellis_dim_wing` (`16`), `null_pure`/`alt_point`/`alt_smooth_bump`/`alt_compound` (`64`), `alt_single_nonagis_glitch` (`8`, v5 primary + v4 diagnostic), `sanity_ideal_*` (`8`).
- **Unchanged pre-registered Go/No-Go gate (zero weakening):**
  - `0 / 176` errors, `0 / 76` false positives across ALL non-Ellis controls.
  - `sim_ellis_bright`: `≥ 50%` on `θE ∈ {4, 10} mas` AND `≥ 30%` on `θE = 4 mas`.
  - `sim_ellis_crowded` (`f_frac_16as ≥ 0.80`): `≥ 50%` on `θE ∈ {4, 10} mas`.
  - Report `zg`-only and `zr`-only breakdowns for parity audit.

## 6. Stage D — Conditional One-Shot Real-Data Search (Frozen Detector v5 + `ruwe`/NSS Diagnostic)

- Refuses to run unless `STAGE_A_LOCK.sha256`, `STAGE_B_LOCK.sha256`, `SIM_LOCK.sha256`, and `sim_gate/summary.json: real_data_unseal_allowed == True` all verify.
- **Photometry conversion (`load_ztf_real_band`):** For the Stage-B-locked single `oid` per `(source_id, band)`, filter `catflags == 0`, finite `mjd`/`mag`/`magerr`, `0 < magerr < 1.0`, deduplicate exact `mjd` (keep smallest `magerr`), apply `0.5 d` inverse-variance binning on relative flux (`f_raw = 10^(-0.4 * (mag - mag_med))`, `fe_raw = f_raw * 0.4 * ln(10) * magerr`), normalize to baseline median (outside `±tE` for locked windows if `≥ 20` points, else overall median), apply `FLOOR_F_OPT = 0.005`, apply consecutive-pair MAD white-noise scaling (`clip(max(1.0, k_p2p), 1.0, 20.0)`), and pass exact **Gaia TCB days (`mjd - 55197.0`)** to `earth_parallax_en`.
- Score **once** with frozen Detector v5 (`delta_chi2_min = 25.0`, zero tuning), resolving Gaia receipts via shared `phase32_common.resolve_receipt_path`:
  1. ALL unique qualified `(source_id, band)` **full-band curves** (`zg`, `zr`, `zi` separately).
  2. ALL unique qualified `(source_id, band, t0_tcb, tE_days)` **locked `±3·tE` window-bands**.
- **Non-gating secondary diagnostics:**
  1. **Catalog `ruwe` + `nss_multiplicity` vs `phase31_binary_diag.py`** cross-tabulation across all scored curves (`ruwe > 1.4`, `nss_number_of_pairs > 0`, `null_red_chi2_AL > 5.0`, `e_agis_mas > 0.5`, `AL_only_tE_cap`).
  2. **Legacy Detector v4 replay** on any v5 curve with `candidate == True`, `dchi2_joint_point >= 10.0`, top-10 by `dchi2_joint_point`, or top-5 by `null_red_chi2_AL`.
- **Null / Candidate reporting:**
  - Any candidate passing all 10 gates requires full CCD, `used_by_agis_al`, `ruwe`/NSS, and external catalog (SIMBAD/VSX) vetting before any claim.
  - On `0` detections: report **EXPLICIT NULL** for ZTF Phase 32 alone (`N_p32`), AND combined unique strictly isolated (`f_frac_16as ≥ 0.80`, `|b| = 14°`) multi-survey sample (`N_comb = 115 + N_p32`: ASAS-SN V3 P31 + ZTF DR P32), with exact one-sided 95% IID UBs `1 - 0.05^(1/N)`. `Survey-ready: NO` (unless `N_comb ≥ 2,995`). `Detection claim: FALSE`.

## 7. Verification, Archival & Release

Unit tests (`tests/test_phase32.py`), `ruff check` on all Phase 32 modules, offline byte-identical Stage A/B replay (`02_code/phase32_verify.py`), CI workflow (`.github/workflows/phase32-checks.yml`), `.github/workflows/release-assets.yml`, summary figure (`phase32_ztf_ruwe_results.png`), `REPORT.md`, `NEXT_STEPS.md`, checksummed `archives/v0.32.0/`, PR → CI green → merge → `v0.32.0` release → upload and API-verify assets on **both `v0.31.0` and `v0.32.0`**.
