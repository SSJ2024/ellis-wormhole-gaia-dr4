# Phase 29 — Gaia-Peak Non-Event-Selected Ground Overlap (ASAS-SN Sky Patrol V3 + Gaia DR4) & Phase 28 Gate Audit

**Complete (`b310`, `b295`, `b296`; exact `75` Phase 28 unexamined stars, `1,050` locked 2017–2019 source-windows). Joint-rich coverage gate: `61 / 1,050` (`5.81%`, `12/75` stars; `14/1,050` isolated `f_frac_16as ≥ 0.50` across `3` stars). Stage C hash-locked validation gate: `PASS` (`0/128` errors, `0/52` FP, `16/24` bright `θ4,10`, `6/12` `θ4`, `4/4` isolated crowded, `3/12` physical dimming wing, `4/4` ideal control). One-shot real-data search (`3` crowding-qualified stars, `5` full-band curves, `14` locked windows): EXPLICIT NULL (`0/3` stars, `0/5` curves, `0/14` windows; `72/75` stars remain sealed). Survey-ready: `NO`. Detection claim: `FALSE`.**

- Preregistration locked prior to querying the remaining 72 witnesses or reading any real `mag`/`flux`/`limit`/`centroid`: [PROTOCOL.md](PROTOCOL.md) (commit `64516f2b925d67dd9ab75cee3a8999df22c34ec5`).
- Tag/version reconciliation: Actual repository SemVer series on `main` is `v0.22.0 → v0.28.0 → v0.29.0` (note: external prompt text referenced `v0.1.28`; actual tag/release on `main` at `779d30d` is `v0.28.0`).
- Prior schema-probe disclosure: `3/75` Phase 28 witnesses (`4065901473093689728`, `4064843223285376256`, `4065440434137041920`) were checked on ASAS-SN V3 strictly for schema/HTTP/timing availability prior to locking `PROTOCOL.md` (zero `mag`/`flux`/`limit` values printed or inspected).
- Environment: Python `3.12.16`, NumPy `2.3.5`, Pandas `2.2.3`, SciPy `1.17.0`, Matplotlib `3.10.8`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`.

## 1. Stage 0 — Independent Audit of Phase 28 `0/1,050` Gaia Gate & Inherited Bugs

Results archived in [p28_gate_audit.json](results/p28_gate_audit.json). No frozen Phase 22/25/27/28 files were modified.

1. **Phase 28 `0/1,050` Gaia gate verdict: `GENUINE_SURVEY_CADENCE_ANTIPHASE_NOT_PIPELINE_BUG`.**
   - All 4 Phase 28 lock manifests (`ENROLLMENT_LOCK.sha256`, `IR_LOCK.sha256`, `JOINT_COVERAGE_LOCK.sha256`, `SHA256SUMS.txt`) verified OK.
   - Failure reasons across all `1,050` locked 2015 VVVX windows: `al_inside < 6`: **`1,050/1,050`**, `g_inside < 6`: **`1,050/1,050`**, `al_before < 2`: `826`, `al_after < 2`: `609`, `scan_sep < 30°`: `532`, `al_median_sigma > 1 mas` or empty: `231`.
   - Raw archived Gaia DR4 inspection (`archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip`) confirms the 3 best witnesses genuinely have **only `5` distinct raw Gaia observation days** inside `t0 = 2000, tE = 120` (`[1882, 1907/1908, 1933, 2072/2073, 2101]`), whereas in `t0 = 2760, tE = 120` (2017) those same stars have `7–9` distinct clean days (`gaia_rich = True`, `median_sigma = 0.059–0.158 mas`).
   - Across **all `348` VVVX tiles (`84,564` windows in Phase 27)**, `108/108` eligible tile-windows fall in `2015` (`t0 = 1860–2060`); **`0` windows at `t0_tcb ≥ 2300` (2016.3–2019)** reach `12` inside nights (max **`11`**). Across all `75` Phase 28 stars × `282` DR4 windows, `877` Gaia-rich windows peak in 2017 (`t0 = 2760, 2780, tE = 120`: **`72/75` stars Gaia-rich**!).
2. **`sim_ellis_dim` convention mismatch (`0/24` in Phase 28):**
   - `phase28_sim_check.py` synthesized `sim_ellis_dim` via an ad-hoc mirrored excursion `np.maximum(1.0 - (m - 1.0), 0.15)` (up to `85%` dip).
   - By contrast, the physical weak-field Abe (2010) / Toki et al. (2011) Ellis wormhole (`02_code/lens.py`, `ellis(u)`) is **brightening-dominated for `|u0| < 1`** and exhibits **natural weak demagnification wings peaking at `4.2203%` dimming (`m = 0.9578`) at `u = 1.671`**. Because frozen Detector v4 enforces `f_s ≥ 0` on positive lensing excess, `0/24` on an inverted dip reflected a generator-vs-model mismatch, not a failure to detect physical Ellis wormholes.
3. **NEW BUG FOUND & FIXED IN PHASE 29 — double-added `JD_GAIA_EPOCH` in `earth_parallax_en`:**
   - `02_code/phase28_sim_check.py` (lines 86, 163–164; frozen, left untouched) passed `mjd + 2400000.5` and `t + JD_GAIA_EPOCH` into `phase19_ephem.earth_parallax_en`, which **already adds `JD_GAIA_EPOCH` internally** (`phase18_ephem.py` line 50).
   - Verified directly against real Gaia DR4 `parallax_factor_al` on `b310 4065901468740408448`: double-epoch bug gives **`RMS = 0.1862` (`r = 0.9371`)**, whereas exact Gaia TCB days give **`RMS = 0.00170` (`r = 0.999994`)** — over **100× better accuracy**.
   - This did **not** affect Phase 28's `0/1,050` coverage gate (which never calls `earth_parallax_en`). Fixed in `phase29_sim_gate.py` and `phase29_real_search.py`, locked by regression test `test_earth_parallax_matches_gaia_dr4_al`, and our pre-fix Stage C run was discarded before unsealing any real data.

## 2. Stage A & Stage B — 2017–2019 Window Grid, Gaia DR4 Crowding & ASAS-SN Sky Patrol V3 Overlap

- **Cohort:** Exact `75` unexamined Phase 28 witnesses (`25`/tile in `b310`, `b295`, `b296`; `3,614` Gaia + `61` VIRAC2 historical exclusions already enforced).
- **Fixed 14-window 2017–2019 Gaia-peak grid (`3 / 5 / 6 = 14`, producing `75 × 14 = 1,050` source-windows):**
  - `tE = 30 d`: `t0_tcb ∈ {2760, 2820, 2880}`
  - `tE = 60 d`: `t0_tcb ∈ {2720, 2760, 2820, 2880, 3440}`
  - `tE = 120 d`: `t0_tcb ∈ {2680, 2720, 2760, 2820, 2900, 3440}`
- **Gaia DR4 `24″` crowding audit** (`gaiadr4.gaia_source` catalog mean `G` only; UWS async fallback used cleanly when `/sync` returned HTTP 503; `820`, `4,476`, and `3,909` unique neighbors in `b310`, `b295`, `b296`):
  - Across all `75` witnesses, median target flux fraction inside ASAS-SN's `16″` aperture (`2 px` at `8″/px`) is **`0.0688`** (`b310`: `0.217`, `b295`: `0.036`, `b296`: `0.054`). Only **`5/75`** stars have `f_frac_16as ≥ 0.50` (`4` in `b310`, `1` in `b296`, `0` in `b295`) and **`1/75`** has `≥ 0.80` (`b310 4065901468740408448`, `f16 = 0.914`).
- **ASAS-SN Sky Patrol V3 (`release 85548276addd484b`, `serve_id 59a069d24cd114b7`, Q5 mask `0x617`, strict signal-blind allowlist excluding `mag`/`flux`/`limit`):**
  - Initial pass hit `6` transient HTTP `429` rate limits; retried politely under deterministic `_r1` keys (original error receipts retained!), resolving **`15/75` `UNIQUE_DR4_MATCH` (`sep ≤ 1″`, all `15/15` `lc_status = OK`, `0` remaining HTTP unknowns)** and `60/75` genuine `NO_MATCH_404` (matched `G = 12.79–16.74`, unmatched `G = 15.31–17.99`).
  - **Joint-rich coverage (`12/3/3/10` single-band AND `6/2/2/10` Gaia DR4 — unchanged thresholds):**

| Tile | Stars | Matched (`lc=OK`) | `NO_MATCH_404` | ASAS-SN rich (`V`/`g`) | Gaia rich | **Joint-rich (all)** | **`f16 ≥ 0.50`** | **`f16 ≥ 0.80`** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `b310` | 25 | 5 (5) | 20 | 48 | 92 | **15 / 350** (`12 V`, `3 g`; `4`★) | **8 / 350** (`2`★) | **4 / 350** (`1`★) |
| `b295` | 25 | 8 (8) | 17 | 70 | 133 | **34 / 350** (`34 V`, `0 g`; `6`★) | **0 / 350** | **0 / 350** |
| `b296` | 25 | 2 (2) | 23 | 24 | 143 | **12 / 350** (`12 V`, `0 g`; `2`★) | **6 / 350** (`1`★) | **0 / 350** |
| **Total** | **75** | **15 (15)** | **60** | **142** | **368** | **61 / 1,050 (`5.81%`, `12`★)** | **14 / 1,050 (`3`★)** | **4 / 1,050 (`1`★)** |

- **By band & timescale:** `58` `V`-band (`2017`) + `3` `g`-band (`2019`, `t0 = 3440, tE = 120`). All `61` joint-rich windows are at `tE = 120 d` (`54`: `2680=8, 2720=12, 2760=12, 2820=7, 2900=12, 3440=3`) or `tE = 60 d` (`7`: `2820_60=7`); `0` at `tE = 30 d` (Gaia-limited).
- **Offline byte-identical verification (`02_code/phase29_verify.py`):** **All `9/9` Stage A/B output files reproduced byte-identically offline** from raw receipts.
- Figure: [phase29_overlap_crowding_sim.png](results/phase29_overlap_crowding_sim.png).

## 3. Stage C — Hash-Locked Synthetic Validation Gate (Fixed Parallax, Zero Real Flux/Centroid Read)

Built `128` synthetic trials across `6` real-timing witnesses (`2`/tile: most isolated + brightest distinct, `V`-band `t0 = 2760, tE = 120`) + `1` ideal high-SNR control (`σ_ground = 0.005`, `σ_G = 0.005`, `σ_AL = 0.05 mas`, `12` AL days). All `.npz` arrays were hash-locked in `sim_gate/SIM_LOCK.sha256` **before** scoring with frozen Detector v4 (`phase22_detector.screen_joint_v4`, `phase22_config.json`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`).

| Suite | Flags / Trials | Rate | Errors | Primary outcome / reject |
|---|---:|---:|---:|---|
| `sim_ellis_bright` (`f_s = 1.0`, `θE = 1,2,4,10 mas`) | `22 / 48` | `45.8%` | 0 | **`θ4,10`: `16/24` (`66.7%` ≥ `50%`)**, **`θ4`: `6/12` (`50.0%` ≥ `30%`)** |
| `sim_ellis_crowded` (`f_s = f_frac_16as`, `θE = 4,10 mas`) | `7 / 12` | `58.3%` | 0 | **`f16 ≥ 0.50`: `4/4` (`100.0%` ≥ `50%`)** |
| `sim_ellis_dim_wing` (physical `lens.ellis`, `|u0| ∈ [1.15, 1.85]`, `μ < 1`) | `3 / 12` | `25.0%` | 0 | `failed_joint_epoch_evidence` |
| `null_pure` (white noise) | `0 / 12` | `0.0%` | 0 | `failed_joint_epoch_evidence` |
| `alt_point` (point-lens + parallax) | `0 / 12` | `0.0%` | 0 | `failed_joint_point` |
| `alt_smooth_bump` (Gaussian bump/dip) | `0 / 12` | `0.0%` | 0 | `failed_joint_epoch_evidence` |
| `alt_compound` (point + `k=3` scan + quad drift) | `0 / 12` | `0.0%` | 0 | `failed_joint_point` |
| `sanity_ideal_ellis` (`θE = 4, 10 mas`) | `4 / 4` | `100.0%` | 0 | `PASS_ALL_GATES` |
| `sanity_ideal_null` + `sanity_ideal_point` | `0 / 4` | `0.0%` | 0 | `failed_joint_epoch_evidence` / `failed_joint_point` |

- **Total false positives across ALL non-Ellis controls:** **`0 / 52` (`0.00%`)** (`0/48` real-timing + `0/4` ideal). **Errors:** **`0 / 128`**.
- **Pre-registered gates:** `unblended_gate_pass = True`, `crowded_iso_gate_pass = True`, **`real_data_unseal_allowed = True`**.

## 4. Stage D — One-Shot Conditional Real-Data Search (`3` Crowding-Qualified Stars, `14` Windows)

Strictly restricted to the **`3` stars (`14` locked windows, `5` full `(source_id, band)` curves)** meeting both `joint_rich` AND `f_frac_16as ≥ 0.50` (`72/75` stars remain sealed). Scored **once** with frozen Detector v4 (`delta_chi2_min = 25.0`, zero tuning):

| Tile | Gaia DR4 ID | ASAS-SN ID | `G` | `f16` | Band | `N_grd` / `N_Gaia` | `Δχ²_grd` | `Δχ²_G` | `Δχ²_AL` | `Δχ²_joint_pt` | Verdict |
|---|---|---|---:|---:|---|---:|---:|---:|---:|---:|---|
| `b296` | `4065440434137041920` | `67461652` | 14.98 | 0.530 | `V` | 184 / 61 | 8.04 | −0.37 | 0.41 | 1.74 | REJECT (`failed_joint_epoch_evidence`) |
| `b310` | `4065901266935244544` | `67536531` | 14.61 | 0.707 | `V` | 185 / 63 | 0.29 | 17.40 | 26.86 | 3.02 | REJECT (`failed_joint_epoch_evidence`) |
| `b310` | `4065901266935244544` | `67536531` | 14.61 | 0.707 | `g` | 449 / 63 | 2.90 | 15.89 | 27.46 | 5.94 | REJECT (`failed_joint_epoch_evidence`) |
| `b310` | `4065901468740408448` | `67536536` | 13.80 | 0.914 | `V` | 222 / 66 | 0.00 | 34.05 | 123.09 | 64.94 | REJECT (`failed_joint_epoch_evidence`) |
| `b310` | `4065901468740408448` | `67536536` | 13.80 | 0.914 | `g` | 1,393 / 66 | 0.25 | 34.11 | 123.00 | 68.09 | REJECT (`failed_joint_epoch_evidence`) |

- **Locked-window scores (`14/14`):** **`0 / 14` candidates**, `0` errors (`14/14` `failed_joint_epoch_evidence`).
- **Full-band scores (`5/5`):** **`0 / 5` candidates**, `0` errors (`5/5` `failed_joint_epoch_evidence`).
- **Diagnostic disposition of every unsealed star:**
  - **`b310 4065901468740408448` (`Δχ²_joint_pt = +64.94 / +68.09 / +71.31`):** **Classic single-transit non-AGIS Gaia artifact, independently refuted by ASAS-SN `g`-band.** One single transit (`transit_id = 117411436704600158`, `t = 3520.173`, MJD `58717.17`) has **`used_by_agis_al = all False`** (7/9 AF CCDs flagged `528`=`0x210`, 1 flagged `8192`, leaving only 1 CCD with `512`=`0x200`), driving **`116.4 / 130.6`** of `χ²_AL(5-param)` (`−10.79σ`, `G` dipped `3.15%`). The other `65` transits are completely flat (`Σ res² = 14.2`, max `1.38σ`). **ASAS-SN `g` observed 47 minutes later (`t = 3520.206`) at `1.0195 ± 0.0250` (baseline `std = 0.0248`)** with `0` lensing excess (`Δχ²_ground_null = 0.0004 V / 0.25 g`).
  - **`b310 4065901266935244544`:** Benign `χ²_AL(5-param) = 41.23 / 63` (edge transit at `t = 1715.29` is `+3.16σ`; zero ground support `Δχ²_ground_null = 0.29 / 2.90`).
  - **`b296 4065440434137041920`:** Completely flat `χ²_AL(5-param) = 24.73 / 61` (max `2.04σ`, `Δχ²_joint_pt = 0.50–1.74`).
- **Real-data verdict:** **EXPLICIT NULL — `0 / 3` stars (`0 / 5` curves, `0 / 14` windows; exact one-sided 95% IID UB on detected rate `63.2%` across `N = 3`). `Detection claim: FALSE`. `Survey-ready: NO`.**

## 5. Reproduction

```sh
python3 tests/test_phase29.py
python3 02_code/phase29_verify.py
(cd 03_validation/phase29/results && sha256sum -c STAGE_A_LOCK.sha256 STAGE_B_LOCK.sha256 SHA256SUMS.txt)
(cd 03_validation/phase29/results/sim_gate && sha256sum -c SIM_LOCK.sha256)
```

All raw HTTP receipts (`raw_gaia_crowd`, `raw_asassn`), synthetic arrays/fits, real-search fits, tables, code, figure, and `SHA256SUMS_v0.29.0.txt` are archived in `archives/v0.29.0/`.
