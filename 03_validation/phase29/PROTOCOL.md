# Phase 29 — Gaia-Peak Non-Event-Selected Ground Overlap (ASAS-SN Sky Patrol V3 + Gaia DR4) & Phase 28 Gate Audit

**Preregistered prior to fetching ASAS-SN Sky Patrol V3 light curves for the remaining 72 witnesses, querying Gaia DR4 crowding neighbors, or reading ANY real `mag`, `flux`, `limit`, or `centroid_pos_al` values.**
Base commit on `main`: `779d30d` (tag/release **`v0.28.0`**; note that any prompt reference to `v0.1.28` is reconciled to the actual repository SemVer series `v0.22.0 → v0.28.0 → v0.29.0`).

> **Prior schema probe disclosure:** Before committing this protocol, exactly 3/75 Phase 28 witnesses (`4065901473093689728`, `4064843223285376256`, `4065440434137041920`) were queried against `asassn-v3.ifa.hawaii.edu` solely to verify HTTP availability, CSV column schema, `serve_id` (`59a069d24cd114b7`), Q5 quality flags (`0x617`), and timing/error availability in 2017–2019. Zero `mag`, `flux`, or `limit` values were printed, stored, or inspected. The remaining 72 witnesses have not been queried.

## 1. Why Phase 29 takes this route (evidence from `main`)

1. Phase 28 (`03_validation/phase28/REPORT.md`, `NEXT_STEPS.md`, `AGENTS.md`) completed with `0/1,050` joint-rich windows across VVVX 2015 bulge tiles (`b310`, `b295`, `b296`; `1,022/1,050` IR-rich in 2015 vs `0/1,050` Gaia-rich in 2015, peaking in 2017 at `877` Gaia-rich windows across `73/75` stars and `0/21,150` joint-rich across all of Gaia DR4).
2. Phase 28 explicitly recommended pivoting Phase 29 away from VVV 2015 toward **non-event-selected 2017–2018 ground photometry** matching Gaia DR4's peak in `b310`/`b295`/`b296`.
3. **ASAS-SN Sky Patrol V3** (`release 85548276addd484b`, `serve_id 59a069d24cd114b7`) provides public, non-event-selected, pinned versioned photometry (2012–2026) directly spanning Gaia DR4's 2017 `V`-band and 2018–2019 `g`-band peak windows with zero auth or event-selection bias.
4. Phase 28's `0/1,050` Gaia gate and `0/24` `sim_ellis_dim` outcome are independently audited in **Stage 0** before evaluating the new overlap.

## 2. Stage 0 — Independent audit of Phase 28 `0/1,050` gate & `sim_ellis_dim` convention

Without modifying any frozen Phase 22/25/28 code or results:
1. Recompute the exact failure-reason counts across all `1,050` Phase 28 locked windows (`al_inside<6`, `g_inside<6`, `al_before<2`, `al_after<2`, `al_outside<10`, `scan_not_diverse`, `med_sigma>1`).
2. Audit the raw archived Gaia DR4 epoch CSVs (`archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip`) for the 3 Phase 28 witnesses in `t0=2000, tE=120` vs `t0=2760, tE=120`, verifying whether `phase25_cadence.gaia_transits` or `g_window` dropped valid transits or whether raw Gaia DR4 genuinely has only `5` distinct days in `t0=2000, tE=120`.
3. Verify across all `348` VVVX tiles (`84,564` windows in `03_validation/phase27/results/windows.zip`) that `0` tile-windows reach `12` inside nights at `t0_tcb ≥ 2300`.
4. Audit `phase28_sim_check.py`'s `sim_ellis_dim` (`np.maximum(1.0 - (m - 1.0), 0.15)`) against the physical Abe (2010) / Toki et al. (2011) Ellis wormhole law in `02_code/lens.py` (`ellis(u)`), distinguishing physical demagnification wings (`|u0| > 1`, max ~`4.2%` dip at `u ≈ 1.67`) from an unphysical mirrored magnification dip.

## 3. Stage A — Fixed 75-star × 14-window 2017–2019 grid & Gaia DR4 crowding lock

- **Cohort (strictly reused, zero re-selection):** Exact `75` unexamined 1-to-1 Gaia–VIRAC2 witnesses from `03_validation/phase28/results/cohort_lock.csv` (`25` each in `b310`, `b295`, `b296`; `3,614` Gaia + `61` VIRAC2 historical exclusions already enforced; zero real fluxes/centroids ever read).
- **Fixed 14-window Gaia-peak schedule grid (identical `3 / 5 / 6 = 14` structure to Phase 28, producing `75 × 14 = 1,050` source-windows):**
  - `tE = 30 d`: `t0_tcb ∈ {2760, 2820, 2880}` (3 windows)
  - `tE = 60 d`: `t0_tcb ∈ {2720, 2760, 2820, 2880, 3440}` (5 windows)
  - `tE = 120 d`: `t0_tcb ∈ {2680, 2720, 2760, 2820, 2900, 3440}` (6 windows)
  *(TCB days since J2010.0; `MJD ≈ 55197 + t0_tcb`, spanning Apr 2017 – Oct 2019. Defined strictly from Phase 28's already-published Gaia DR4 timing peak; zero ASAS-SN fluxes or light curves used.)*
- **Gaia DR4 crowding / blending metadata audit (catalog mean `phot_g_mean_mag` only — zero epoch data):**
  For each of the `75` witnesses, query `gaiadr4.gaia_source` (`source_id, ra, dec, phot_g_mean_mag`) within `r = 24″` (covering ASAS-SN ~8″/px, aperture radii `1.0–1.5 px` = `8″–12″`, plus PSF wings). Compute exact neighbor counts and unblended target flux fraction `f_target / (f_target + Σ f_nbr)` at `r = 8″`, `16″`, and `24″` (and brighter-neighbor counts).
- Lock `cohort_windows_lock.csv`, `crowding_gaia_24as.csv`, `stage_a_summary.json` into `STAGE_A_LOCK.sha256` before Stage B.

## 4. Stage B — Signal-blind ASAS-SN Sky Patrol V3 + Gaia DR4 joint coverage (`1,050` windows)

- **Pinned reproducible API:** `serve_id = 59a069d24cd114b7` (`release 85548276addd484b`):
  1. Resolve `https://asassn-v3.ifa.hawaii.edu/v3/stars/gaia/dr3/{source_id}`. Require a match with `gaia.dr4.source_id == source_id`, `quality == 'unique'`, and `sep_mas <= 1000`. Record missing or ambiguous matches explicitly as `NO_MATCH` / `AMBIGUOUS` (never silently dropped).
  2. Download raw CSV bytes from `https://asassn-v3.ifa.hawaii.edu/v3/r/59a069d24cd114b7/stars/{star_id}/lc?format=csv` (default reduced-image aperture photometry; `gzip` allowed for transport, decompressed bytes SHA256-receipted under `raw_asassn/`).
- **Strict signal sealing:** Stage B parses **ONLY** `bjd, mag_err, flux_err, quality, detected, camera, image_num, curve, field, band, aperture`. Columns `mag`, `flux`, and `limit` are **explicitly excluded** by allowlist before parsing any row (verified by unit tests).
- **Unchanged independent-night coverage rule (`12/3/3/10`, single-band primary):**
  - Clean ASAS-SN epoch cut: `detected == True`, `(quality & 0x617) == 0` (ASAS-SN V3 Default Q5 mask), finite `bjd`, finite `0 < mag_err < 1.0`, finite `flux_err > 0`. Convert `MJD = bjd - 2400000.5`.
  - Apply unchanged `phase25_cadence.independent_window(times, t0_tcb, tE_days)` per band (`V` and `g` separately; **primary rule requires single-band `12/3/3/10`**, keeping `V` and `g` zero-points strictly unmixed; combined `V+g` reported strictly as diagnostic metadata).
- **Unchanged Gaia DR4 coverage rule (`6/2/2/10`):**
  - Reuse verified Phase 28 `03_validation/phase28/results/gaia_transits.csv` (checked against Phase 28 `JOINT_COVERAGE_LOCK.sha256`). Apply unchanged `phase25_cadence.g_window(rows, t0_tcb, tE_days)`.
- **Primary gate count:** Report the exact **unfiltered `joint_rich` count out of `1,050`**, plus breakdowns by tile, `tE`, `t0`, band (`V` vs `g`), and crowding strata (`f_frac_16as >= 0.50`, `>= 0.80`, `>= 0.20`, all). Do **not** relax `12/3/3/10` or `6/2/2/10` post hoc.
- Lock `asassn_sources.csv`, `asassn_windows.csv`, `asassn_times.csv`, `joint_windows.csv`, `joint_qualified_windows.csv`, `stage_b_summary.json` into `STAGE_B_LOCK.sha256` before Stage C.

## 5. Stage C — Hash-locked synthetic validation & information-limit gate (zero real `mag`/`flux`/`centroid` read)

Only if Stage B yields `≥1` `joint_rich` source-window:
- Select up to `6` deterministic witnesses from `joint_qualified_windows.csv` (up to `2` per tile: highest `f_frac_16as` isolated witness with `V`-band `t0=2760, tE=120` or best joint-rich window, and brightest remaining joint-rich witness with distinct `gaia_source_id`; also up to `2` `g`-band `t0=3440, tE=120` windows if available).
- Build **100% synthetic** light curves and AL astrometry on **real timestamps, empirical `mag_err` (no `mag`/`flux` read!), Gaia `g_flux_error` normalized by catalog `phot_g_mean_mag`, scan angles, parallax factors, and `agis_source_excess_noise`**.
- **Hash-lock every synthetic `.npz` array (`SIM_LOCK.sha256`) BEFORE scoring** with frozen Detector v4 (`phase22_detector.screen_joint_v4`, `03_validation/phase22/phase22_config.json`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`), recording Python/NumPy/SciPy/Pandas/BLAS settings.
- **Required suites:**
  1. `sim_ellis_bright`: physical `lens.ellis(u)`, `θE ∈ {1, 2, 4, 10} mas`, `|u0| ∈ [0.10, 0.35]`, `f_s = 1.0` (unblended baseline ceiling).
  2. `sim_ellis_crowded`: same physical `lens.ellis(u)` draws attenuated by each witness's actual Gaia `16″` dilution `f_s_crowd = f_target / f_total(16")`, testing real ASAS-SN aperture blending.
  3. `sim_ellis_dim_wing`: **physical** `lens.ellis(u)` demagnification-wing draws (`|u0| ∈ [1.10, 1.90]`, `μ < 1`, ~1–4.2% dip; explicitly replacing Phase 28's unphysical `1 - (m - 1)` mirror).
  4. `null_pure`: white noise at empirical `sigma` (negative control).
  5. `alt_point`: point-lens + parallax (negative control).
  6. `alt_smooth_bump`: Gaussian bump/dip variable (negative control).
  7. `alt_compound`: point-lens + `k=3` AL scan harmonic + quadratic chromatic drift (negative control).
  8. `sanity_high_snr_control`: synthetic high-precision ideal-cadence witness (`σ_ground = 0.005`, `σ_G = 0.005`, `σ_AL = 0.05 mas`, `12` AL days, `f_s = 1.0`) carrying `ellis` (`θE = 4, 10 mas`), `pure_null`, and `point` — proving frozen Detector v4 **passes** when information content is sufficient and **rejects** nulls/point lenses.
- **Pre-registered Go/No-Go gate (unchanged thresholds from Phase 28 §4 — zero weakening):**
  - `100%` completion, `0` errors/unevaluables.
  - `0` false positives across **all** `null_pure`, `alt_point`, `alt_smooth_bump`, `alt_compound`, and ideal-control non-Ellis trials.
  - Unblended `sim_ellis_bright`: `≥ 50%` on `θE ∈ {4, 10} mas` AND `≥ 30%` on `θE = 4 mas`.
  - **Real-data unsealing rule:** Real `mag`/`flux`/`centroid` values may be unsealed and scored **ONLY** on crowding-qualified (`f_frac_16as >= 0.50`) joint-rich windows **IF** `sim_ellis_bright` AND `sim_ellis_crowded` (on those `f_frac_16as >= 0.50` witnesses) AND `0` FP AND `0` errors ALL pass. Otherwise STOP: keep real-data search **`NOT RUN`** (`0` real stars unsealed, `0` candidates, `Detection claim: FALSE`, `Survey-ready: NO`).

## 6. Archival, tests, and reproducibility

Every HTTP receipt (including errors/retries) is SHA256-logged. Unit tests (`tests/test_phase29.py`), offline byte-identical replay (`02_code/phase29_verify.py`), CI workflow (`.github/workflows/phase29-checks.yml`), figures, full report, and checksummed `archives/v0.29.0/` complete the release.
