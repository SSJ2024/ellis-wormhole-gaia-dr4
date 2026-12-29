# Phase 30 — Bright Isolated Intermediate-Latitude ASAS-SN V3 + Gaia DR4 Search & Detector v5

**Complete (`N = 120` enrolled bright `G = 12.05–15.00`, strictly isolated `f_frac_16as ≥ 0.80` `|b| = 14°` stars; `1,680` locked `WINDOWS_14` source-windows). Joint-rich coverage gate: `120/120` (`100%`) Gaia DR4 `OK` + `120/120` (`100%`) ASAS-SN V3 `UNIQUE_DR4_MATCH` / `lc=OK` (`0` HTTP unknowns) → `37 / 1,680` windows across `33 / 120` strictly isolated stars (`32 V + 5 g`; `11×` jump vs Phase 29's `N = 3`, `33×` at `f16 ≥ 0.80`). Stage C hash-locked Detector v5 validation gate: `PASS` (`0/176` errors, `0/76` FP, `28/32 = 87.5%` bright `θ4,10`, `14/16 = 87.5%` `θ4`, `14/16 = 87.5%` isolated `f16 ≥ 0.80`, `12/16 = 75.0%` physical `sim_ellis_dim_wing`, `4/4` ideal control; `alt_single_nonagis_glitch` median `Δχ²_AL` suppressed `4,258.3 → 3.035`). One-shot real-data search (`33` stars, `33` full-band curves, `37` locked windows; `87/120` remain sealed): EXPLICIT NULL (`0/33` stars, `0/33` curves, `0/37` windows, `0` errors; exact one-sided 95% IID UB `8.68%` vs Phase 29's `63.2%`). Survey-ready: `NO`. Detection claim: `FALSE`.**

- Preregistration locked prior to querying any Phase 30 catalog, epoch light curve, or centroid: [PROTOCOL.md](PROTOCOL.md) (commit `89ff78f`).
- Environment: Python `3.12.16`, NumPy `2.3.5`, Pandas `2.2.3`, SciPy `1.17.0`, Matplotlib `3.10.8`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`.
- Frozen predecessor modules (`phase22_detector.py`, `phase22_config.json`, Phases 22–29 results) remain strictly untouched.
- Exact ASAS-SN Sky Patrol V3 documentation check confirmed stellar light curves only serve reduced-image aperture photometry (`product=sub_ref` is Solar System-only) and anonymous access allows `500` source requests/day (`240` used cleanly in Phase 30 with `0` HTTP `429`s).

## 1. Stage 0 — Detector v5 (`ccd_proc_flags ∈ {0, 8192}`, `n_ccd ≥ 2`) Audit on Archived Phase 28/29 Data

Results archived in [stage0_audit.json](results/stage0_audit.json). Zero flux/centroid values were read on the `72/75` sealed Phase 28 stars.

1. **Flag-only census across all `75` Phase 28 witnesses (`4,529` clean-header transits):**
   - Legacy Filter A (Phase 22–29): `4,524 / 4,529` (`99.89%`)
   - Bitmask Filter B (`not (cf & 0x270)` and `n_ccd ≥ 2`): `4,466 / 4,529` (`98.61%`)
   - **Gaia DR4 NSS Filter C (`cf ∈ {0, 8192}` and `n_ccd ≥ 2`, aligned with `arXiv:2612.02820v1`):** **`4,466 / 4,529` (`98.61%`) — identical to Filter B!** No `used_by_agis_al` cut is applied, preserving sensitivity to genuine large astrometric microlensing excursions (`arXiv:2612.06217v1`).
2. **Side-by-side Detector v5 vs frozen v4 replay on the `3` already-unsealed Phase 29 stars (`5` full-band curves):**

| Tile | Gaia DR4 ID | Band | `n_ga` (`v4 → v5`) | `null χ²_AL` (`v4 → v5`) | `Δχ²_AL` (`v4 → v5`) | `Δχ²_G` (`v4 → v5`) | `Δχ²_pt` (`v4 → v5`) |
|---|---|---|---:|---:|---:|---:|---:|
| `b296` | `4065440434137041920` | `V` | `61 → 60` | `24.73 → 8.30` | `0.41 → 0.47` | `−0.37 → −0.36` | `1.74 → 1.48` |
| `b310` | `4065901266935244544` | `V` | `63 → 63` | `41.23 → 40.69` | `26.86 → 26.96` | `17.40 → 17.40` | `3.02 → 3.31` |
| `b310` | `4065901266935244544` | `g` | `63 → 63` | `41.23 → 40.69` | `27.46 → 27.13` | `15.89 → 16.91` | `5.94 → 6.19` |
| `b310` | `4065901468740408448` | `V` | `66 → 63` | **`130.60 → 8.20`** | **`123.09 → 0.013`** | **`34.05 → −0.005`** | **`64.94 → 9.73`** |
| `b310` | `4065901468740408448` | `g` | `66 → 63` | **`130.60 → 8.20`** | **`123.00 → 1.185`** | **`34.11 → 3.456`** | **`68.09 → −17.46`** |

- Artifact transit **`117411436704600158`** (`ccd_proc_flags = (512, 8192, 528, …, 528)`) was **100% eliminated** from both AL astrometry and paired `G` photometry (`Δχ²_AL` collapsed **9,692×** in `V`).

## 2. Stage A & Stage B — Bright Isolated `|b| = 14°` Cohort & Signal-Blind Overlap

- **Stage A (`STAGE_A_LOCK.sha256`, metadata only, `3,689` historical Gaia IDs excluded):** Enrolled **`30`/field = `120` stars** across 4 fixed symmetric `r = 0.40°` cones (`|b| = 14°`, `l ∈ {10°, 350°}`), requiring `12.0 ≤ G ≤ 15.0`, `has_epoch_astrometry & has_epoch_photometry`, `pm ≤ 50 mas/yr`, **`f_frac_16as ≥ 0.80`**, and **`n_brighter_16as = 0`**. Result: **`median G = 14.232`**, **`median f_frac_16as = 0.94651`** (min `0.80298`; **13.8× higher** median target flux fraction than Phase 29's `0.0688` bulge).
- **Stage B (`STAGE_B_LOCK.sha256`, strict allowlists excluding `mag`/`flux`/`limit`/`centroid_pos_al`):**
  - Pinned ASAS-SN Sky Patrol V3 (`release 85548276addd484b`, `serve_id 59a069d24cd114b7`, Q5 mask `0x617`): **`120/120` (`100.0%`) `UNIQUE_DR4_MATCH` & `lc = OK`**, `0` HTTP `429`s, `0` unknowns.
  - Gaia DR4 (`gaia_transits_v5`): **`120/120` (`100.0%`) `OK`** (`6,932` clean `v5` transits vs `6,972` `v4` diagnostic; **`48` bad/single-CCD transits dropped** prior to unsealing).
  - Unchanged `12/3/3/10` + `6/2/2/10` rules on the exact Phase 29 **`WINDOWS_14`** grid (`1,680` source-windows):

| Field | `(l, b)` | Stars | `med G` | `med f16` | Gaia OK / ASAS-SN OK | ASAS-SN rich | Gaia rich | **Joint-rich (all `f16 ≥ 0.80`)** |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `G010p14` | `(10°, +14°)` | 30 | 14.31 | 0.953 | 30 / 30 | 270 | 17 | **17 / 420** (`17 V`, `17`★) |
| `G010m14` | `(10°, −14°)` | 30 | 14.35 | 0.910 | 30 / 30 | 360 | 8 | **8 / 420** (`3 V, 5 g`, `8`★) |
| `G350p14` | `(350°, +14°)` | 30 | 14.36 | 0.959 | 30 / 30 | 307 | 2 | **2 / 420** (`2 V`, `2`★) |
| `G350m14` | `(350°, −14°)` | 30 | 13.55 | 0.951 | 30 / 30 | 360 | 10 | **10 / 420** (`10 V`, `6`★) |
| **Total** | **`|b| = 14°`** | **120** | **14.23** | **0.947** | **120 / 120** | **1,297** | **37** | **37 / 1,680 (`33`★)** |

- **By window:** `2680_120`: `25`, `2760_120`: `7`, `3440_120` (`g`): `5`.
- **Diagnostic full-DR4 timing discovery (`tE = 120 d`, `t0 = 1800..3500`, zero flux read):** `ASAS-SN V3` is rich on **`90–120/120` stars** throughout `2015–2019`, while these intermediate-latitude fields' Gaia DR4 peaks fall largely outside `WINDOWS_14`: **`t0 = 2500`: `50` joint-rich**, **`t0 = 3200`: `52`**, **`t0 = 3300`: `55`**, **`t0 = 3100`: `30`**, **`t0 = 2600`: `30`**, **`t0 = 2700`: `33`**! Phase 30 **strictly honored preregistered `WINDOWS_14`** (no post-hoc window switch), leaving the remaining **`87/120` already-cached stars** ready for a preregistered full-mission Phase 31 run!
- **Offline byte-identical verification (`02_code/phase30_verify.py`):** **All `12/12` Stage A/B output files reproduced byte-identically offline** from raw receipts.
- Figure: [phase30_isolated_v5_results.png](results/phase30_isolated_v5_results.png).

## 3. Stage C — Hash-Locked Synthetic Validation Gate for Detector v5

Built **`176` synthetic trials** across `8` real-timing strictly isolated witnesses (`2`/field, `f_frac_16as ≥ 0.80`) + `1` ideal control. All `.npz` arrays were hash-locked in `sim_gate/SIM_LOCK.sha256` **before** scoring (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`).

| Suite | Flags / Trials | Rate | Errors | Primary outcome / reject |
|---|---:|---:|---:|---|
| `sim_ellis_bright` (`f_s = 1.0`, `θE = 1,2,4,10 mas`) | `43 / 64` | `67.2%` | 0 | **`θ4,10`: `28/32` (`87.5%` ≥ `50%`)**, **`θ4`: `14/16` (`87.5%` ≥ `30%`)** |
| `sim_ellis_crowded` (`f_s = f_frac_16as ≥ 0.80`, `θE = 4,10`) | `14 / 16` | **`87.5%`** | 0 | `PASS_ALL_GATES` (≥ `50%`) |
| `sim_ellis_dim_wing` (physical `lens.ellis`, `|u0| ∈ [1.15, 1.85]`) | `12 / 16` | **`75.0%`** | 0 | `PASS_ALL_GATES` (vs `25.0%` in P29!) |
| `alt_single_nonagis_glitch` (synthetic `0x210` `+15 mas` / `−3.5% G`) | **`0 / 8`** | **`0.0%`** | 0 | **med `Δχ²_AL`: `4,258.3` (v4) → `3.035` (v5)** |
| `null_pure` / `alt_point` / `alt_smooth_bump` / `alt_compound` | `0 / 64` | `0.0%` | 0 | `failed_joint_epoch_evidence` / `failed_joint_point` |
| `sanity_ideal_ellis` (`θE = 4, 10 mas`) | `4 / 4` | `100.0%` | 0 | `PASS_ALL_GATES` |
| `sanity_ideal_null` + `sanity_ideal_point` | `0 / 4` | `0.0%` | 0 | `failed_joint_epoch_evidence` / `failed_joint_point` |

- **Total false positives across ALL non-Ellis controls:** **`0 / 76` (`0.00%`)**. **Errors:** **`0 / 176`**.
- **Pre-registered gates:** `unblended_gate_pass = True`, `crowded_iso_gate_pass = True`, `glitch_gate_pass = True`, **`real_data_unseal_allowed = True`**.

## 4. Stage D — One-Shot Conditional Real-Data Search (`33` Strictly Isolated Stars, `37` Windows)

Strictly restricted to the `33` stars (`33` full-band curves, `37` locked `±3·tE` windows; `87/120` stars remain sealed) passing `WINDOWS_14` AND `f_frac_16as ≥ 0.80`. Scored **once** with frozen Detector v5 (`delta_chi2_min = 25.0`, zero tuning):

- **Full-band scores (`33/33`):** **`0 / 33` candidates**, `0` errors (`32` `failed_joint_epoch_evidence`, `1` `failed_joint_point`).
- **Locked-window scores (`37/37`):** **`0 / 37` candidates**, `0` errors (`34` `failed_joint_epoch_evidence`, `3` `failed_joint_point`).
- **Diagnostic disposition of top residuals (`v4_diagnostic_comparison.csv`, `0/5` v4 candidates):**

| Field | Gaia DR4 ID | Band | `G` | `f16` | `n_ga` (`v4→v5`) | `null χ²_AL` (`v4→v5`) | `Δχ²_grd` | `Δχ²_G` | `Δχ²_AL` (`v5`) | `Δχ²_pt` (`v5`) | Verdict / physical cause |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `G350m14` | `6721645121283876224` | `V` | 13.11 | 0.976 | `79→79` | `4057.9→4055.1` | `−0.004` | `5.83` | `215.33` | `34.94` | REJECT (`failed_joint_epoch_evidence`): high-`χ²_AL` (`red_χ²_AL=48.6`), flat ground (`red_χ²=0.88`), `tE=5.0 d` cap — classic unresolved astrometric binary |
| `G350m14` | `6721642170648035456` | `V` | 12.69 | 0.983 | `75→74` | `5.82→5.63` | `79.45` | `−0.07` | `0.22` | `24.55` | REJECT (`failed_joint_point`): flat AL (`red_χ²_AL=0.07`), `u0=3.0` / `tE=3000 d` boundary caps, `2.5%` dip — slow intrinsic stellar variability |
| `G010p14` | `4141710909992683776` | `V` | 12.17 | 0.997 | `61→61` | `4.75→4.89` | `39.95` | `−0.90` | `0.00` | `12.99` | REJECT (`failed_joint_epoch_evidence`): ground-only scatter, flat Gaia |
| `G010p14` | `4141233580209657728` | `V` | 12.58 | 0.983 | `54→54` | `1.36→1.39` | `29.65` | `0.13` | `0.00` | `12.64` | REJECT (`failed_joint_epoch_evidence`): ground-only scatter, flat Gaia |
| `G010m14` | `6763740301906691200` | `V` | 13.79 | 0.826 | `64→62` | **`311.55→6.92`** | `75.74` | `−0.79` | `0.00` | `8.52` | REJECT (`failed_joint_epoch_evidence`): **v5 cut `null χ²_AL` `45×`!** Ground-only scatter |

- **Real-data verdict:** **EXPLICIT NULL — `0 / 33` stars (`0 / 33` full-band curves, `0 / 37` locked windows; exact one-sided 95% IID UB `8.68%` vs Phase 29's `63.2%`). `Detection claim: FALSE`. `Survey-ready: NO`.**

## 5. Reproduction

```sh
python3 tests/test_phase30.py
# Unpack Phase30_Raw_* and asassn_times.csv from archives/v0.30.0/ into 03_validation/phase30/results/
python3 02_code/phase30_verify.py
(cd 03_validation/phase30/results && sha256sum -c STAGE_A_LOCK.sha256 STAGE_B_LOCK.sha256 SHA256SUMS.txt)
(cd 03_validation/phase30/results/sim_gate && sha256sum -c SIM_LOCK.sha256)
```

All raw HTTP receipts (`raw_gaia_meta`, `raw_gaia`, `raw_asassn`), `asassn_times.csv`, synthetic arrays/fits, real-search fits, tables, code, figure, and `SHA256SUMS_v0.30.0.txt` are archived in `archives/v0.30.0/` (large raw CSV/receipt bundles kept compressed out of the working tree).
