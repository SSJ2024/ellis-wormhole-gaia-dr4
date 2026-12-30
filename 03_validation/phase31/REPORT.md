# Phase 31 — Zero-Download Full-Mission (2015–2019) Bright Isolated `|b| = 14°` Search & Astrometric-Excess Diagnostic

**Complete (`network_requests = 0`, reusing SHA-256-verified `archives/v0.30.0/` receipts across all `N = 120` bright `G = 12.05–15.00`, strictly isolated `f_frac_16as ≥ 0.80` `|b| = 14°` stars on regular full-mission `WINDOWS_99`, `11,880` source-windows). Joint-rich coverage gate: `688` unique joint-rich windows (`718` `(source_id, band, t0, tE)` window-bands: `334 V + 384 g`, `30` both-band) unlocking `82 / 87` newly unsealed stars → `115 / 120` (`95.8%`) unique strictly isolated stars (`180` unique full-band curves: `114 V + 66 g`, `147` new pairs; `5/120` remain sealed). Stage C hash-locked Detector v5 validation across `V` & `g` (`2015–2019`): `PASS` (`0/176` errors, `0/76` FP, `27/32 = 84.4%` bright `θ4,10` [`V: 13/16`, `g: 14/16`], `12/16 = 75.0%` `θ4`, `13/16 = 81.25%` isolated `f16 ≥ 0.80`, `9/16 = 56.25%` physical `sim_ellis_dim_wing`, `4/4` ideal control; `alt_single_nonagis_glitch` median `Δχ²_AL: 4,005.4 → 4.004`). One-shot real-data search (`115` stars, `180` full-band curves, `718` locked window-bands, `0` errors after retry-receipt resolution fix on `G350m14 6720406766257920640`): EXPLICIT NULL (`0/115` total unique stars, `0/82` newly unlocked stars, `0/180` curves, `0/718` window-bands). Exact one-sided 95% IID UB: `2.57%` combined (`N = 115`; `3.4×` tighter than P30 `8.68%`, `24.6×` tighter than P29 `63.2%`), `3.59%` newly unlocked alone (`N = 82`). Survey-ready: `NO`. Detection claim: `FALSE`.**

- Preregistration locked prior to running Stage B/C/D or unsealing any of the `87/120` sealed Phase 30 stars: [PROTOCOL.md](PROTOCOL.md) (commit `0ee9ac6`).
- Base commit on `main`: `748ad80` (PR #24 merge commit, tag `v0.30.0`).
- Environment: Python `3.12.16`, NumPy `2.3.5`, Pandas `2.2.3`, SciPy `1.17.0`, Matplotlib `3.10.8`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`.
- Frozen predecessor modules (`phase22_detector.py`, `phase22_config.json`, `phase30_detector.py`, `phase30_real_search.py`, Phases 22–30 results) remain **strictly untouched**.

## 1. Stage B — Signal-Blind Full-Mission `WINDOWS_99` Cadence Audit (`11,880` Source-Windows)

Reusing verified `03_validation/phase30/results/` tables (`STAGE_A_LOCK.sha256` + `STAGE_B_LOCK.sha256`, zero `mag`/`flux`/`limit`/`centroid_pos_al` parsed, zero network requests), `phase31_stage_b.py` evaluated the regular `50 d` grid `t0_tcb ∈ {1900, 1950, …, 3500}` × `tE ∈ {30, 60, 120} d` (`99` windows) under unchanged `12/3/3/10` single-band unmixed (`V` and `g` emitted separately whenever both pass) and `6/2/2/10` Gaia DR4 v5 rules:

- **Totals:** `8,461` ASAS-SN single-band rich, `720` Gaia DR4 rich → **`688` unique joint-rich windows** (`tE=120`: `602`, `tE=60`: `86`, `tE=30`: `0`), **`718` `(source_id, band, t0, tE)` window-bands** (`334 V + 384 g`, `30` both-band), **`180` unique `(source_id, band)` full-band curves** (`114 V + 66 g`; `33` previously scored in P30, **`147` new pairs**, `129` curves on newly unlocked stars).
- **Per-field breakdown:**

| Field | Enrolled | P30 unsealed | **P31 total (`f16 ≥ 0.80`)** | **P31 newly unlocked** | Still sealed | Window-bands (`V + g`) | Star-bands (`V / g`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `G010p14` | 30 | 17 | **29** | **12** | 1 | `134 + 4 = 138` | `29 / 4` |
| `G010m14` | 30 | 8 | **30** | **22** | 0 | `41 + 253 = 294` | `30 / 30` |
| `G350p14` | 30 | 2 | **26** | **24** | 4 | `37 + 2 = 39` | `25 / 2` |
| `G350m14` | 30 | 6 | **30** | **24** | 0 | `122 + 125 = 247` | `30 / 30` |
| **Total** | **120** | **33** | **115** | **82** | **5** | **`334 + 384 = 718`** | **`114 / 66`** |

- **Remaining `5/120` sealed stars (fail `WINDOWS_99`, never unsealed):** `G010p14 4141282409692690176` and `G350p14` `6044219862632188416`, `6044222813265937280`, `6044244459901679488`, `6044225944305920128`.
- **Peak `t0` distribution:** `t0 = 3200` (`104` windows: `52` at `tE=120`, `52` at `tE=60`), `3250` (`60`), `3300` (`55`), `2500` (`50`), `2650` (`46`), `3350` (`45`), `2550` (`40`).
- **Offline byte-identical replay (`02_code/phase31_verify.py`):** **All `7/7` Stage B outputs reproduced byte-identically offline** ([offline_verification.log](results/offline_verification.log)).

## 2. Stage C — Hash-Locked Synthetic Validation Gate Across `V` & `g` (`2015–2019`)

Selected **`8` distinct `(field, band)` real-timing witnesses (`4 V + 4 g`, `7/8` newly unlocked stars, `f_frac_16as ∈ [0.815, 0.992]`, `t0 ∈ {2000, 2300, 2500, 2950, 3200, 3250}`)** + `1` ideal high-SNR control. All `176` synthetic `.npz` injections + `draws.csv` were hash-locked into `sim_gate/SIM_LOCK.sha256` strictly **before** scoring (zero real flux/centroid read).

| Suite | Flags / Trials | Rate | Errors | Primary outcome / reject |
|---|---:|---:|---:|---|
| `sim_ellis_bright` (`f_s = 1.0`, `θE = 1,2,4,10 mas`) | `40 / 64` | `62.5%` | 0 | **`θ4,10`: `27/32` (`84.4%` ≥ `50%`)**, **`θ4`: `12/16` (`75.0%` ≥ `30%`)** |
| `sim_ellis_crowded` (`f_s = f_frac_16as ≥ 0.80`, `θE = 4,10`) | `13 / 16` | **`81.25%`** | 0 | `PASS_ALL_GATES` (≥ `50%`) |
| `sim_ellis_dim_wing` (physical `lens.ellis`, `|u0| ∈ [1.15, 1.85]`) | `9 / 16` | **`56.25%`** | 0 | `PASS_ALL_GATES` |
| `alt_single_nonagis_glitch` (synthetic `0x210` `+15 mas` / `−3.5% G`) | **`0 / 8`** | **`0.0%`** | 0 | **med `Δχ²_AL`: `4,005.388` (v4) → `4.004` (v5)** (`1,000×` drop) |
| `null_pure` / `alt_point` / `alt_smooth_bump` / `alt_compound` | `0 / 64` | `0.0%` | 0 | `failed_joint_epoch_evidence` / `failed_joint_point` / `failed_point_trend_equal` |
| `sanity_ideal_ellis` (`θE = 4, 10 mas`) | `4 / 4` | `100.0%` | 0 | `PASS_ALL_GATES` |
| `sanity_ideal_null` + `sanity_ideal_point` | `0 / 4` | `0.0%` | 0 | `failed_joint_epoch_evidence` / `failed_joint_point` |

- **Per-band parity (`V` vs `g`):**
  - `V`-band (`4` witnesses): `bright θ4,10 = 13/16` (`81.25%`), `crowded = 7/8` (`87.5%`), `dim_wing = 4/8` (`50.0%`), `neg_fp = 0/36`.
  - `g`-band (`4` witnesses): `bright θ4,10 = 14/16` (`87.5%`), `crowded = 6/8` (`75.0%`), `dim_wing = 5/8` (`62.5%`), `neg_fp = 0/36`.
- **Total false positives:** **`0 / 76` (`0.00%`)**. **Errors:** **`0 / 176`**. All pre-registered gates: **`PASS`** (`real_data_unseal_allowed = True`).

## 3. Stage D — One-Shot Real-Data Search (`WINDOWS_99`, Frozen Detector v5 + Secondary Diagnostics)

### 3.1 Engineering Audit Catch: Retry-Receipt Resolution (`G350m14 6720406766257920640`)
Initial scoring flagged `2` full-band / `10` window-band `loader_error:'transit_id'` rows — all on a single star, **`G350m14 6720406766257920640`**. Inspection showed its base `gaia_g.response` receipt was a transient HTTP `503 Service Unavailable`, while Stage B's valid HTTP `200` retry receipt was saved at `_gaia_g_r1.response`. Adding `resolve_receipt_path` / `score_curve_task_p31` in `02_code/phase31_real_search.py` (with regression test `test_resolve_receipt_prefers_http200_retry`, leaving frozen `phase30_real_search.py` untouched) resolved all errors cleanly: **`V`** (`n_AL=66`, `Δχ²_grd=58.30`, `Δχ²_G=0.040`, `Δχ²_AL=0.120`, `Δχ²_pt=−0.032`, `failed_joint_epoch_evidence`), **`g`** (`n_AL=66`, `Δχ²_grd=172.53`, `Δχ²_G=0.000`, `Δχ²_AL=0.000`, `Δχ²_pt=−0.891`, `failed_joint_point`).

### 3.2 Primary Search Verdict (Zero Tuning)
- **Full-band scores (`180 / 180` evaluated, `0` errors):** **`0 / 180` candidates** (`0 / 114 V`, `0 / 66 g`). Reject stages: `157 failed_joint_epoch_evidence`, `13 failed_joint_point`, `6 failed_point_trend_equal`, `2 failed_cv_null` (both ground-only: `Δχ²_G ≈ 0, Δχ²_AL ≈ 0`), `1 failed_competitor_spline_null` (ground-only: `Δχ²_G ≈ 0, Δχ²_AL ≈ 0`), `1 failed_abs_chi2_cal` (`G350p14 6044231166985934592 g`, `Δχ²_grd = 21,802.7`, `Δχ²_AL = 0.045`).
- **Locked `±3·tE` window-bands (`718 / 718` evaluated, `0` errors):** **`0 / 718` candidates** (`691 failed_joint_epoch_evidence`, `27 failed_joint_point`).
- **Exact one-sided 95% IID upper bounds (0 detections):**
  - **Combined unique bright isolated `|b| = 14°` (`N = 115`):** **`2.57%`** (`0.02571`) — `3.4×` tighter than Phase 30 (`8.68%`), `24.6×` tighter than Phase 29 (`63.2%`, `f16 ≥ 0.50` bulge).
  - **Newly unlocked Phase 31 cohort alone (`N = 82`):** **`3.59%`** (`0.03587`).
- **Reproducibility check on all `33` Phase 30 full-band curves:** `33/33` exact candidate agreement (`True`), `max |Δ(null χ²_AL)| = 0.0`, `max |Δ(Δχ²_joint_point)| = 0.289704` (minor multi-start optimizer float jitter on non-candidates; max diff on `G010m14 6763815210445019520 g`: `−0.223 → +0.067`).

### 3.3 Secondary Diagnostics (Non-Gating)
1. **Astrometric-excess / unresolved-binary diagnostic ([binary_diagnostic_flags.csv](results/real_search/binary_diagnostic_flags.csv)):** Flagged **`6 / 180` curves (`3 / 115` unique stars)**:
   - `G010m14 6764144308013799936` (`V`, `g`; **new P31**): `null_χ²_AL = 3,368.1` (`null_red_χ²_AL = 61.24`), `dχ²_AL = 1,041.5 (V) / 535.2 (g)`, flat ground (`0.39 / −10.47`), `point_tE = 5.0–5.4 d` cap (`null_red_chi2_AL>5.0;AL_only_tE_cap`).
   - `G350m14 6721645121283876224` (`V`, `g`; P30): `null_χ²_AL = 4,055.1` (`null_red_χ²_AL = 54.80`), `dχ²_AL = 215.3`, flat ground (`−0.004 / −0.63`), `tE = 5.0 d` cap (`null_red_chi2_AL>5.0;AL_only_tE_cap`).
   - `G010m14 6763810846758345344` (`V`, `g`): `e_agis_mas = 0.825 mas` (`e_agis>0.5mas`).
2. **Legacy Detector v4 replay ([v4_diagnostic_comparison.csv](results/real_search/v4_diagnostic_comparison.csv), `57` curves):** **`0 / 57` v4 candidates**. Detector v5 eliminated a **third real-sky `0x210` (`528`) non-AGIS transit artifact** on a newly unlocked star:
   - **`G350m14 6720209816237827712` (`g`):** transit **`38751132496437386`** (`ccd_proc_flags = (512, 8720, 528, 528, 528, 528, 528, 528, 528, 528)`, `used_by_agis_al = all false`), **`null χ²_AL: 890.360 → 14.515` (`61.3×` reduction)**, **`Δχ²_AL: 310.919 → 0.889` (`350×` reduction)**, **`Δχ²_joint_pt: 73.928 → 18.757`**.

- Summary figure: [phase31_full_mission_results.png](results/phase31_full_mission_results.png).
- **Verdict:** **EXPLICIT NULL — `0 / 115` total unique stars (`0 / 82` newly unlocked, `0 / 180` full-band curves, `0 / 718` locked window-bands). `Survey-ready: NO`. `Detection claim: FALSE`.**

## 4. Reproduction

```sh
python3 tests/test_phase31.py
python3 -c "import zipfile; zipfile.ZipFile('archives/v0.30.0/Phase30_Tables_And_Locks.zip').extract('asassn_times.csv', '03_validation/phase30/results')"
python3 02_code/phase31_verify.py
(cd 03_validation/phase31/results && sha256sum -c STAGE_B_LOCK.sha256 SHA256SUMS.txt)
(cd archives/v0.31.0 && sha256sum -c SHA256SUMS_v0.31.0.txt)
```

All Phase 31 tables, locks, Stage C synthetic arrays/fits, Stage D real-search fits/scores/diagnostics, code, protocol, figure, and `SHA256SUMS_v0.31.0.txt` are archived in `archives/v0.31.0/` (referencing the verified raw receipts in `archives/v0.30.0/` without duplicating them).
