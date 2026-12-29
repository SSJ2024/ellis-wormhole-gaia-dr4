# Phase 31 — Zero-Download Full-Mission (2015–2019) Cached Bright Isolated `|b| = 14°` Search & Astrometric-Excess Diagnostic

**Preregistered prior to executing Phase 31 Stage C, inspecting any real `mag`, `flux`, `limit`, or `centroid_pos_al` values on the `87/120` sealed Phase 30 stars, or running Stage D.**
Base commit on `main`: `748ad80` (PR #24 merge commit, tag/release **`v0.30.0`**).

## 1. Scientific Motivation (Directly from Phase 30 `NEXT_STEPS.md`)

1. **Zero-download coverage gap:** Phase 30 (`v0.30.0`) acquired `120/120` Gaia DR4 `OK` and `120/120` ASAS-SN Sky Patrol V3 `UNIQUE_DR4_MATCH`/`lc=OK` receipts (`f_frac_16as ≥ 0.80`, median `0.947`, `12.05–15.00 mag`) across 4 symmetric `|b| = 14°` cones (`G010p14`, `G010m14`, `G350p14`, `G350m14`), but strictly honored Phase 29's narrow 2017–2019 `WINDOWS_14` grid (`37/1,680` joint-rich across `33/120` stars, `0/33` null, 95% IID UB `8.68%`). Phase 30's signal-blind `diagnostic_all_dr4_tE120` scan discovered that ASAS-SN V3 is rich across all of `2015–2019`, while Gaia DR4 scan peaks land at **`t0 = 2500` (`50`), `3200` (`52`), and `3300` (`55`)** outside `WINDOWS_14`.
2. **Phase 31 zero-network-request expansion:** Reusing the exact SHA-256-verified raw receipts from `archives/v0.30.0/` (**zero new HTTP requests**), define a regular, un-cherry-picked full-mission **`2015–2019` grid (`WINDOWS_99`)** spanning `t0_tcb ∈ {1900, 1950, …, 3500}` (`50 d` step) × `tE_days ∈ {30, 60, 120}` (`120 × 99 = 11,880` source-windows) under unchanged `12/3/3/10` single-band unmixed (`V` and `g` separately — evaluating **both** bands whenever both pass!) and `6/2/2/10` Gaia DR4 v5 cadence rules.
3. **Astrometric-excess / unresolved-binary diagnostic:** Phase 30 noted `G350m14 6721645121283876224` (`null_chi2_AL = 4,055 / 79`, `red_chi2_AL = 48.6`, flat ground `Δχ²_grd = −0.004`, `tE = 5.0 d` cap). Because Phase 30's cached `raw_gaia_meta` VOTables do not contain `ruwe`, Phase 31 adds a **separate offline secondary diagnostic (`phase31_binary_diag.py`)** flagging `high-excess-AL / binary` signatures (`null_red_chi2_AL > 5.0`, `e_agis_mas > 0.5`, or `AL`-only `tE` cap) **without altering frozen Detector v5's primary decision rules**.

## 2. Frozen Predecessor & Detector Policy

- Frozen `phase22_detector.py`, `phase22_config.json`, `phase30_detector.py` (`screen_joint_v5`: `ccd_proc_flags ∈ {0, 8192}`, `n_ccd ≥ 2`, zero `used_by_agis_al` cut, `delta_chi2_min = 25.0`), and all Phase 22–30 result directories remain **strictly untouched**.
- Phase 31 reuses `03_validation/phase30/results/` unpacked from `archives/v0.30.0/` after verifying `STAGE_A_LOCK.sha256`, `STAGE_B_LOCK.sha256`, `SHA256SUMS.txt`, and `archives/v0.30.0/SHA256SUMS_v0.30.0.txt`.

## 3. Stage B — Signal-Blind Full-Mission `WINDOWS_99` Cadence Audit (`11,880` Source-Windows)

- **Strict signal sealing:** Reads ONLY `cohort_lock.csv`, `gaia_transits.csv` (v5 CCD guard, no `centroid_pos_al`/`g_flux`), and `asassn_times.csv` (`mjd`, `mag_err`, `flux_err`, `band`; no `mag`/`flux`/`limit`).
- **Regular grid (`WINDOWS_99`):** `t0_tcb = 1900, 1950, ..., 3500` (`33` centers, `50 d` spacing) × `tE_days ∈ {30, 60, 120}` = **`99` windows** (`11,880` source-windows across all `120` archived stars).
- **Unchanged cadence rules:**
  - ASAS-SN V3 single-band unmixed **`12/3/3/10`** (`V` and `g` NEVER mixed; if both `V` and `g` qualify on a window, **both** `(source_id, band, t0, tE)` window-band pairs are emitted and scored!).
  - Gaia DR4 **`6/2/2/10`** (`gaia_transits_v5`, `al_scan_diverse ≥ 30°`, `al_median_sigma_mas ≤ 1.0`).
- Partition explicitly into:
  - Previously unsealed in Phase 30 (`33` stars, `33` `(sid, band)` curves).
  - **Newly unlocked in Phase 31** (out of `87` sealed Phase 30 stars).
  - Remaining sealed (fail `WINDOWS_99`; untouched, zero flux/centroid read).
- Lock all Stage B outputs into `STAGE_B_LOCK.sha256` before Stage C.

## 4. Stage C — Hash-Locked Synthetic Validation Gate Across Both `V` & `g` and `2015–2019`

- Why rerun Stage C? Phase 30 validated Detector v5 on `8` `V`-band witnesses centered at `t0 ∈ {2680, 2760}`. Phase 31 adds **`g`-band** curves and **`2015–2016` / `2018–2019`** scan epochs.
- Deterministically select **`8` distinct real-timing witnesses (`1 V + 1 g` per field across `G010p14`, `G010m14`, `G350p14`, `G350m14`, all `f_frac_16as ≥ 0.80`)**, selecting scarce `g` cells first to guarantee 8 unique `source_id`s, preferring newly unlocked stars when available (tie-break: `tE = 120 d`, highest `f_frac_16as`, brightest `G`), plus `1` ideal high-SNR control.
- Zero real flux/mag/limit/centroid read (`usecols=AA_SAFE/PP_SAFE` from `raw_gaia/` and timing/`mag_err` from `asassn_times.csv`).
- Exact same suites (`176` hash-locked trials) and exact same `earth_parallax_en` Gaia-TCB-day convention:
  1. `sim_ellis_bright` (`f_s = 1.0`, `θE ∈ {1, 2, 4, 10} mas`, ×2 reps = `64`)
  2. `sim_ellis_crowded` (`f_s = f_frac_16as ≥ 0.80`, `θE ∈ {4, 10} mas` = `16`)
  3. `sim_ellis_dim_wing` (physical `lens.ellis`, `|u0| ∈ [1.15, 1.85]` = `16`)
  4. `null_pure`, `alt_point`, `alt_smooth_bump`, `alt_compound` (`64`)
  5. `alt_single_nonagis_glitch` (`0x210` `+15 mas` / `-3.5% G`, scored under v5 primary & v4 diagnostic = `8`)
  6. `sanity_ideal_ellis`, `sanity_ideal_null`, `sanity_ideal_point` (`8`)
- Hash-lock ALL `.npz` injection arrays and `draws.csv` into `SIM_LOCK.sha256` strictly **before** scoring (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`).
- **Unchanged pre-registered Go/No-Go gate (zero weakening):**
  - `0 / 176` errors.
  - `0 / 76` false positives across ALL non-Ellis controls (`null_pure`, `alt_point`, `alt_smooth_bump`, `alt_compound`, `alt_single_nonagis_glitch`, `sanity_ideal_null`, `sanity_ideal_point`).
  - `sim_ellis_bright`: `≥ 50%` on `θE ∈ {4, 10} mas` AND `≥ 30%` on `θE = 4 mas`.
  - `sim_ellis_crowded` (`f_frac_16as ≥ 0.80`): `≥ 50%` on `θE ∈ {4, 10} mas`.
  - Also report `V`-only and `g`-only recovery breakdowns for transparency.

## 5. Stage D — Conditional One-Shot Real-Data Search (`WINDOWS_99`, Frozen Detector v5 + Secondary Diagnostics)

- Refuses to run unless `STAGE_B_LOCK.sha256`, `SIM_LOCK.sha256`, Phase 30's `STAGE_A_LOCK.sha256`/`STAGE_B_LOCK.sha256`, and `sim_gate/summary.json: real_data_unseal_allowed == True` all verify.
- Score **once** with frozen Detector v5 (`delta_chi2_min = 25.0`, zero tuning):
  1. ALL unique qualified `(source_id, band)` **full-band curves** (`V` and `g` separately).
  2. ALL unique qualified `(source_id, band, t0_tcb, tE_days)` **locked `±3·tE` window-band pairs**.
  - Cross-check the `33` full-band curves previously scored in Phase 30 against `03_validation/phase30/results/real_search/real_full_band_scores.csv` (reproducibility audit, zero double-counting in new-star totals).
- **Secondary diagnostics (non-gating, zero modification to v5):**
  1. **Astrometric-excess / unresolved-binary diagnostic** across all full-band curves (`null_red_chi2_AL = null_chi2_AL / max(n_AL - 5, 1) > 5.0`, `e_agis_mas > 0.5`, or `AL`-only `dchi2_AL_null >= 9 & dchi2_grd < 9 & tE_bound_cap`).
  2. **Legacy Detector v4 replay** on any v5 curve with `candidate == True`, `dchi2_joint_point >= 10.0`, or the top-10 full-band residuals by `dchi2_joint_point` to quantify ongoing non-AGIS artifact suppression across the newly unlocked stars.
- **Candidate vetting / Null reporting:**
  - If any candidate passes all 10 gates: inspect individual CCDs, `used_by_agis_al`, Gaia DR4 `ruwe`/NSS/variability, and external catalogs (SIMBAD/VSX) before any claim.
  - If `0` candidates pass: report **EXPLICIT NULL** separately for:
    - **Newly unlocked Phase 31 cohort (`N_new`)** — exact one-sided 95% IID UB `1 - 0.05^(1/N_new)`.
    - **Combined unique bright isolated `|b| = 14°` sample (`N_total = 33 + N_new`)** — exact one-sided 95% IID UB `1 - 0.05^(1/N_total)`.
    - `Survey-ready: NO` (below `N = 2,995`). `Detection claim: FALSE`.

## 6. Verification, Archival & Release

Unit tests (`tests/test_phase31.py`), offline byte-identical Stage B replay (`02_code/phase31_verify.py`), CI workflow (`.github/workflows/phase31-checks.yml`), 4-panel summary figure (`phase31_full_mission_results.png`), `REPORT.md`, `NEXT_STEPS.md`, checksummed `archives/v0.31.0/` (referencing verified `archives/v0.30.0/` raw receipts without duplicating them), PR → CI → merge → tagged release `v0.31.0` with uploaded release assets.
