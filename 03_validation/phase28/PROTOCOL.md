# Phase 28 — Astra Steps: Footprint-Guided Joint Cadence, Validation, and Conditional Search Protocol

**Preregistered prior to querying any new stellar source rows, light curves, or Gaia epoch records in tiles `b310`, `b295`, `b296`.**
Base branch: `phase28-astra` (branched from `phase27-footprint-first` at `1c35af6`, stacked on PRs #15–#20; Phase 22 discrepancy investigation tracked separately and resolved before merging).

## 1. Fixed target tiles, geometry, and windows

Targets are strictly restricted to the three tiles and 42 schedule-eligible windows locked by Phase 27 (`03_validation/phase27/results/nominated_windows.csv`). The five non-nominated eligible tiles (`b309`, `b308`, `b293`, `b294`, `b307`) must **not** be substituted after outcomes.

| Tile | Fixed cone center (ICRS RA, Dec deg) | Cone radius (deg) | Approx. Galactic (l, b deg) | P27 Ks obs | P27 nights | Eligible windows | Max inside nights |
|---|---|---:|---|---:|---:|---:|---:|
| `b310` | `(272.19, -24.09)` | `0.05` | `(6.79, -2.04)` | 2037 | 212 | 14 | 45 |
| `b295` | `(272.47, -25.88)` | `0.05` | `(5.34, -3.14)` | 1930 | 196 | 14 | 44 |
| `b296` | `(273.25, -24.60)` | `0.05` | `(6.80, -3.14)` | 1967 | 196 | 14 | 41 |

**Window grid (42 tile-window pairs total; 14 identical windows per tile):**
- `tE = 30 d`: `t0_tcb ∈ {2020, 2040, 2060}`
- `tE = 60 d`: `t0_tcb ∈ {1980, 2000, 2020, 2040, 2060}`
- `tE = 120 d`: `t0_tcb ∈ {1860, 1980, 2000, 2020, 2040, 2060}`

*(TCB days since J2010.0; approximate MJD = `55197 + t0_tcb`; Feb–Aug 2015, main cluster Jun–Aug 2015.)*

**VIRCAM/VIRAC2 footprint verification:** Query `safcat.VVVX_VIRAC_V2_OBS` for `tile IN ('b310','b295','b296') AND filter='Ks'`, retrieving `catid, filename, tile, ob, filter, ra, de, l, b, exptime, mjdobs, airmass, seeing`. Reconcile exact `(tile, catid)` and `mjdobs` against the Phase 27 raw archive (`5,934` observations). Confirm the 6-pawprint pointing layout and per-pawprint night counts inside the nominated windows. Per ESO VIRCAM documentation (`VIS-MAN-ESO-06000-0002`, Emerson et al. 2006, Sutherland et al. 2015) and Smith et al. (2025, `arXiv:2501.06295`), each filled 6-pawprint tile covers ~`1.50 deg²` (`1.4° × 1.1°`) with `≥2` pawprint visits at interior positions; the `0.05°` central cones lie strictly inside the 6-pawprint overlap interior. Individual chip/WCS gaps (since `ivoa.ObsCore` lacks entries for these CASU pawprint filenames) are verified directly per star via `ext` and `catid` detections in `VVVX_VIRAC_V2_LC`.

## 2. Unexamined star selection and exclusion criteria (Stage A — metadata only)

No photometric values, magnitudes (other than the fixed `G ∈ [12, 18]` parent cut), light-curve shapes, residuals, or Gaia epoch files are fetched or inspected during Stage A.

**Historical exclusion set:**
- All `3,487` historical Gaia DR4 IDs (`03_validation/phase25/results/historical_ids.csv`)
- All `100` Phase 25 enrolled Gaia DR4 IDs (`03_validation/phase25/results/enrolled.csv`)
- All `27` Phase 26 provisional Gaia DR4 match IDs (`03_validation/phase26/results/virac_parent_selection.csv`)
- Union = **`3,614` unique excluded Gaia IDs**
- Plus `50` Phase 26 VIRAC2 `sourceid`s and `11` Phase 24 VIRAC2 `sourceid`s (`61` VIRAC2 IDs checked explicitly).

**Parent catalog and deterministic ordering:**
1. Query complete Gaia DR4 parent (`gaiadr4.gaia_source` left-joined to `gaiadr4.all_source_flags`) in each `0.05°` cone with `phot_g_mean_mag BETWEEN 12 AND 18`. Verify exact `COUNT(*)` reconciliation (`UWS` async fallback if `/sync` returns HTTP 503). Missing flag rows are recorded as `UNKNOWN`, never coerced to `False`.
2. Require `has_epoch_astrometry = True` AND `has_epoch_photometry = True`.
3. Require finite Gaia proper motion with `hypot(pmra, pmdec) <= 50 mas/yr`.
4. Exclude all `3,614` historical/P25/P26 Gaia IDs.
5. Order remaining candidates per tile purely deterministically by `SHA256("phase28-astra-tiles-20261229:" + tile + ":" + source_id)` ascending (zero selection on visits, brightness, variability, or signal).
6. For crossmatching, fetch all accepted non-duplicate VIRAC2 sources in each `0.05° + 2″` cone (`safcat.VVVX_VIRAC_V2_SOURCES` with `duplicate=0`, `phot_ks_n_epochs>=100`, finite `pmra, pmde`, `hypot(pmra, pmde)<=50`). Propagate Gaia positions to VIRAC `ref_epoch` (2014.0) and require:
   - Unique positional match within `1.0″` and no second VIRAC2 source within `2.0″`
   - Reverse neighbor check: no second Gaia source (from the complete all-G Gaia neighbor query within `2.0″` of the VIRAC2 position propagated to Gaia `ref_epoch`)
   - VIRAC2 `sourceid` not in the Phase 24/26 excluded VIRAC2 list
   - No two Gaia stars mapping to the same VIRAC2 `sourceid`.
7. Enroll up to **`25` uniquely matched unexamined witnesses per tile** (target **`75` total**; if fewer than 25 satisfy all criteria in a cone, enroll all qualifying and record the shortfall). Remaining matched stars remain an **untouched metadata reserve**. Record every candidate star and its exact exclusion/rejection reason in the complete selection ledger.

Hash-lock `cohort_lock.csv` (`ENROLLMENT_LOCK.sha256`) **before** any light-curve download.

## 3. IR and Gaia coverage verification (Stages B & C — sealed signal values)

**Stage B — VIRAC2 Ks cadence (flux values not even requested):**
- For each enrolled witness, query `SELECT TOP 5000 sourceid,catid,mjdobs,emag,filter,phot_flag,ambiguous_match,seeing,ext,chi,objtype,cnf_ctr FROM safcat.VVVX_VIRAC_V2_LC WHERE sourceid=<vid> ORDER BY mjdobs,catid`. Notice **`mag` is excluded from the SQL SELECT** so photometric values remain completely unaccessed.
- Filter clean `Ks` epochs: `filter == 'Ks'`, `sourceid == vid`, `phot_flag == 0`, `ambiguous_match == 0`, finite `mjdobs`, `emag > 0`.
- Crossmatch `catid` to the exact Phase 27 raw observation ledger for that tile (`same_tile_obs` count recorded separately; also check clean nights restricted strictly to `catid` in the nominated tile!).
- Apply the **unchanged Phase 24/25/26/27 `12/3/3/10` independent-night rule** to the 14 nominated windows for that star's tile (`inside >= 12` in `[lo+1, hi-1]`, `before >= 3` in `[lo+1, mid-1)`, `after >= 3` in `(mid+1, hi-1]`, `outside >= 10` in `< lo` or `> hi`; `mid = t0_tcb + 55197`).
- Lock all IR-qualified `(source_id, virac_sourceid, tile, t0_tcb, tE_days)` pairs into `ir_qualified_lock.csv` (`IR_LOCK.sha256`) **before** any Gaia epoch download.

**Stage C — Gaia DR4 epoch cadence (sealed fluxes/centroids):**
- For each IR-qualified source (and at least a bounded subset if all 75 qualify), fetch `EPOCH_ASTROMETRY` and `EPOCH_PHOTOMETRY` CSVs from `https://gea.esac.esa.int/data-server/data`, storing exact byte receipts and SHA256s in `raw/`.
- Parse **only** the approved information-only columns identical to Phase 25 (`phase25_cadence.AA`, `phase25_cadence.PP`): `al_tcb_day`, `scan_axial_deg`, `al_sigma_mas` (combining formal CCD errors and `agis_source_excess_noise` conservatively), `n_ccd`, `g_tcb_day`, `g_flux_error`, `g_n_obs`. Do not inspect `centroid_pos_al` or `g_flux`.
- Pair AL and G transits by `transit_id` with `|t_al - t_g| < 90 s`.
- Apply the **unchanged Phase 25 Gaia-rich window rule** on the star's IR-qualified nominated windows: `al_inside >= 6`, `al_before >= 2`, `al_after >= 2`, `al_outside >= 10`, `g_inside >= 6`, `g_before >= 2`, `g_after >= 2`, `g_outside >= 10`, axial scan-angle separation `>= 30°` across distinct days inside the window, and median `al_sigma_mas <= 1.0 mas`.
- Report every source, every window, every gap, every HTTP/access failure as `UNKNOWN`, and every star excluded for insufficient coverage. Do **not** lower `12/3/3/10` or `6/2/2/10` post hoc.

## 4. Validation gate before any real-data search (Step 3)

Only if **at least one** source/window pair is verified **joint-rich** (`IR 12/3/3/10` AND `Gaia 6/2/2/10` on the same nominated window):
- Design and hash-lock a **separate simulation and alternative/null validation suite** built directly on the actual joint-rich source cadences, empirical error bars (VIRAC2 `Ks` `emag`, Gaia `G` `g_flux_error`, Gaia `AL` `al_sigma_mas` with AGIS excess noise), and observed scan-angle geometry — **with real fluxes/centroids still sealed**!
- Include:
  1. **Signed Ellis wormhole injections** (both **brightening** and **dimming**, spanning `thetaE ∈ {1, 2, 4, 10} mas`, `tE ∈ {30, 60, 120} d` matched to window)
  2. **Explicit pure nulls** (white noise + realistic baseline scatter/AR1)
  3. **Canonical astrophysical alternatives** (point-lens microlensing with parallax, binary/double-point proxy, smooth bump/dip variable, quadratic/sinusoidal chromatic drift, diluted/blended point lens)
  4. **Compound / instrumental alternatives** (point + `k=2,3` scan-angle systematics, point + scan + quadratic chromatic drift)
- Use a frozen physical joint detector (Detector v4 logic generalized to VIRAC2 `Ks` + Gaia `G` + Gaia `AL`, with zero tuning on real data) and pre-registered **Go/No-Go gate** requiring:
  - `100%` completion, `0` errors/unevaluables
  - `0` false-positive flags across **all** explicit nulls and astrophysical/instrumental alternatives (zero false-alarm gate)
  - Benchmark sensitivity floor met (`≥ 50%` on `thetaE = 4, 10 mas` joint-rich benchmark, `≥ 30%` on `thetaE = 4 mas`)
- **If ANY validation gate fails (or if `0` joint-rich windows exist):** STOP. Do **not** unseal or score real `mag`/`flux`/`centroid` values. Publish the exact limits and negative feasibility / failed-gate outcome honestly.
- **If ALL validation gates pass:** unseal the qualified joint-rich source(s)/window(s), run the frozen detector **once**, and investigate every survivor individually against astrophysical/instrumental alternatives and external archives (OGLE, ZTF, 2MASS, WISE, ASAS-SN, Gaia variability, VizieR/SIMBAD/literature) before stating survive/reject.

## 5. Provenance and archival

Every HTTP response (including errors/retries) is archived with SHA256 receipts. Scripts, configs, unit tests, complete selection/exclusion/coverage ledgers, raw arrays, simulation scores, logs, figures, and manifests are archived and verified offline via clean checksum checks.
