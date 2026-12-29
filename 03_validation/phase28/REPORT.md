# Phase 28 — Astra Steps: Footprint-Guided Joint Coverage, Info-Limit Simulation, and Honest Stop

**Complete (`b310`, `b295`, `b296`; 75 unexamined stars, 1,050 locked source-windows). Real-data search: `NOT RUN` (blocked by pre-registered Stage C coverage gate: `0/1,050` joint-rich windows). Survey-ready: `NO`. Detection claim: `FALSE`.**

Protocol locked prior to querying any new stellar source rows or epoch records: [PROTOCOL.md](PROTOCOL.md) (commit `6d0b58f0e89fa7d22a2d475fa12f72a78307375c`).
Stage A enrollment lock: commit `967478f4791ed847d7ab9e1d43054d00ee12d945`.
Stage B IR cadence lock (no `mag` downloaded): commit `450666abf00594bef984f448ea536ca7a66d9fd2`.
Stage C Gaia DR4 cadence lock (no fluxes/centroids parsed): commit `c4387df`.
Phase 22 discrepancy resolution: [DISCREPANCY_RESOLUTION.md](../phase22/DISCREPANCY_RESOLUTION.md) (`RESOLVED`, both witnesses reproduced to 15+ decimal digits).

## 1. Unexamined Star Selection & Tile Footprint Reconciliation (Stage A)

- **Observation metadata reconciliation (`safcat.VVVX_VIRAC_V2_OBS`):** Retrieved all `5,934` Ks observations for `b310` (`2,037`, `212` nights, median seeing `0.758″`), `b295` (`1,930`, `196` nights, `0.769″`), and `b296` (`1,967`, `196` nights, `0.758″`). Exact `(tile, catid)` match to Phase 27 raw archive; **`max_mjd_diff = 0.0`**. Each tile comprises `6` primary pawprints (~309–337 exposures/pawprint); per ESO VIRCAM specifications (`VIS-MAN-ESO-06000-0002`, Smith et al. 2025 `arXiv:2501.06295`), the filled `1.4° × 1.1°` tile covers interior positions with ≥2 pawprints. Fixed `0.05°` interior cones: `b310=(272.19, -24.09)`, `b295=(272.47, -25.88)`, `b296=(273.25, -24.60)`.
- **Historical exclusions:** Union of `3,487` historical Gaia IDs + `100` Phase 25 enrolled + `27` Phase 26 provisional matches = **`3,614` excluded Gaia IDs**, plus **`61` VIRAC2 IDs** (`50` P26 + `11` P24).
- **Parent counts & deterministic selection (`SHA256("phase28-astra-tiles-20261229:" + tile + ":" + source_id)`):**

| Tile | Gaia DR4 parent (`G 12–18`) | VIRAC2 filtered (`dup=0`, `Ks≥100`, `pm≤50`) | Hist. excl. | Unknown flags | PM>50/miss | No VIRAC ≤2″ | VIRAC ambig/>1″ | Dup VIRAC | Reverse Gaia all-G nbr | Reverse VIRAC all nbr | Provisional 1:1 | **Enrolled** | Reserve |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `b310` | 143 | 10,176 | 0 | 0 | 2 | 24 | 70 | 2 | 3 | 0 | 45 | **25** | 17 |
| `b295` | 1,664 | 12,598 | 1 | 4 | 5 | 68 | 1,129 | 5 | 11 | 1 | 452 | **25** | 415 |
| `b296` | 875 | 10,449 | 0 | 1 | 3 | 50 | 472 | 1 | 18 | 0 | 348 | **25** | 305 |
| **Total** | **2,682** | **33,223** | **1** | **5** | **10** | **142** | **1,671** | **8** | **32** | **1** | **845** | **75** | **737** |

All Gaia parent queries reconciled exactly to `COUNT(*)` (using UWS async fallback when `/sync` returned HTTP 503). All 75 enrolled witnesses passed full all-G Gaia and unfiltered VIRAC2 2″ reverse neighbor checks.

## 2. IR + Gaia DR4 Coverage Verification (Stages B & C)

| Tile | Enrolled | VIRAC2 OK | IR-rich (`12/3/3/10`, same tile) | Max IR inside nights | Gaia DR4 OK | Gaia-rich (`6/2/2/10`) | Max Gaia inside days | **Joint-rich** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `b310` | 25 | 25 (`0` unk) | 337 / 350 | 45 | 25 (`0` unk) | 0 / 350 | 5 | **0 / 350** |
| `b295` | 25 | 25 (`0` unk) | 345 / 350 | 44 | 25 (`0` unk) | 0 / 350 | 5 | **0 / 350** |
| `b296` | 25 | 25 (`0` unk) | 340 / 350 | 41 | 25 (`0` unk) | 0 / 350 | 5 | **0 / 350** |
| **Total** | **75** | **75 (`0` unk)** | **1,022 / 1,050 (`97.3%`)** | **45** | **75 (`0` unk)** | **0 / 1,050 (`0.0%`)** | **5** | **0 / 1,050 (`0.0%`)** |

- **By timescale (locked 42 tile-windows across 75 stars):**
  - `tE = 30 d`: IR-rich `223/225`, Gaia-rich `0/225`, joint-rich **`0/225`**
  - `tE = 60 d`: IR-rich `356/375`, Gaia-rich `0/375`, joint-rich **`0/375`**
  - `tE = 120 d`: IR-rich `443/450`, Gaia-rich `0/450`, joint-rich **`0/450`**
- **Data access completeness:** `100%` (`75/75` VIRAC2 `Ks` OK, `75/75` Gaia DR4 AL+G OK, `0` HTTP unknown!). Every single one of the `1,050` locked windows failed `AL_IN < 6` and `G_IN < 6`. In the best window (`t0 = 2000, tE = 120 d`), all three tiles reach **exactly `5` distinct Gaia days** (`al_before=3`, `al_after=2`, `al_outside=26–29`, `scan_diverse=True`, `median_sigma_al=0.17–0.51 mas`) — 1 distinct day short of the frozen `6`-day requirement.
- **Physical root cause — 2-year cadence anti-phase (exploratory full-DR4 timing diagnostic across all 75 stars × 282 windows, `t0 = 1700..3560`, zero fluxes/centroids read):**
  - `b310`: `25/25` stars have `≥1` Gaia-rich window (`201` total, peak `t0 = 2760–2780`, July 2017) → **`0/7,050` joint-rich**
  - `b295`: `24/25` stars have `≥1` Gaia-rich window (`347` total, peak `t0 = 2820`, Sep 2017) → **`0/7,050` joint-rich**
  - `b296`: `24/25` stars have `≥1` Gaia-rich window (`329` total, peak `t0 = 2820`, Sep 2017) → **`0/7,050` joint-rich**
  - **Total:** `877` Gaia-rich windows across `73/75` stars (2017 peak) vs `1,022` IR-rich windows across `75/75` stars (2015 peak), yielding **`0 / 21,150` (`0.00%`) joint-rich windows across the entire Gaia DR4 baseline**.
  - Figure: [phase28_coverage_antiphase.png](results/phase28_coverage_antiphase.png).
- **Sealing check:** Stage B SQL `SELECT` omitted `mag`, `ra`, `de`, `x`, `y` completely. Stage C parsed only `phase25_cadence.AA/PP`. Offline replay (`02_code/phase28_verify.py`) reproduced **all 18 Stage A/B/C output files byte-identically**.

## 3. Information-Limit Simulation & Alternative/Null Check (Zero Real Fluxes/Centroids Read)

Strictly labeled **`INFORMATION_LIMIT_SIMULATION_ONLY`**: 90 synthetic trials hash-locked prior to scoring (`info_limit_sim/SIM_LOCK.sha256`, addressing the Phase 22 preventive fix) on 1 best-covered witness per tile (`4065901473093689728` in `b310`, `4064843223285376256` in `b295`, `4065440434137041920` in `b296`), using only real timestamps, error bars, scan angles, parallax factors, and AGIS excess noise, scored by frozen Detector v4 (`phase22_detector.screen_joint_v4`, `phase22_config.json`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`):

| Window | Suite | Recovered / Trials | Rate | Errors | Primary reject stage |
|---|---|---:|---:|---:|---|
| `locked_2000_120` (41–45 IR n, 5 Gaia d) | `sim_ellis_bright` (`θE = 1, 2, 4, 10 mas`) | `14 / 24` | `58.3%` | 0 | `PASS_ALL_GATES` (`θE=1`: `0/6`, `2`: `3/6`, `4`: `6/6`, `10`: `5/6`) |
| `locked_2000_120` (41–45 IR n, 5 Gaia d) | `sim_ellis_dim` (inverted `1 - (m - 1)` dip) | `0 / 24` | `0.0%` | 0 | `failed_joint_epoch_evidence` |
| `locked_2000_120` | `null_pure` (white noise) | `0 / 6` | `0.0%` | 0 | `failed_joint_epoch_evidence` |
| `locked_2000_120` | `alt_point` (point-lens + parallax) | `0 / 6` | `0.0%` | 0 | `failed_joint_point` |
| `locked_2000_120` | `alt_smooth_bump` (Gaussian bump/dip) | `0 / 6` | `0.0%` | 0 | `failed_joint_epoch_evidence` |
| `locked_2000_120` | `alt_compound` (point + scan `k=3` + quad drift) | `0 / 6` | `0.0%` | 0 | `failed_joint_point` |
| `expl_gaia_peak_2760_120` (0–2 IR n, 7–10 Gaia d) | `expl_2760_ellis_bright` (`θE = 4, 10`) | `4 / 6` | `66.7%` | 0 | `PASS_ALL_GATES` |
| `expl_gaia_peak_2760_120` | `expl_2760_ellis_dim` (`θE = 4, 10`) | `0 / 6` | `0.0%` | 0 | `failed_joint_epoch_evidence` |
| `expl_gaia_peak_2760_120` | `expl_2760_null` + `expl_2760_point` | `0 / 6` | `0.0%` | 0 | `failed_joint_epoch_evidence` / `failed_joint_point` |

**Simulation takeaways & verified limitations:**
- **0/30 false positives** across all nulls, point lenses, smooth bumps/dips, and compound point+scan+chromatic-drift controls (`0/24` at `t0=2000`, `0/6` at `t0=2760`), **`0/90` errors**.
- **Combined benchmark gate `sim_benchmark_gate_would_pass = False`** (`11/24 = 45.8% < 50%` on `θE ∈ {4, 10}` bright+dim combined, because frozen v4's `solve_fs_fb_bounded` enforces `f_s ≥ 0` and therefore recovered `0/24` synthetic mirrored-magnification dips `1 - (m - 1)`!).
- **Key positive nuance (not a gate override):** On standard positive-excess brightening Ellis lenses (`sim_ellis_bright`), `11/12` (`91.7%`) of `θE = 4, 10 mas` trials passed all gates even at 5 Gaia days, with `0/24` false alarms.

## 4. Real-Data Search & Survivor Disposition (Step 4)

- **Real-data search:** **`NOT RUN`**. Blocked by Stage C failing the pre-registered `6/2/2/10` Gaia coverage gate (`0/1,050` locked windows; `0/21,150` all-DR4 windows), and the combined simulation gate also did not pass (`11/24` on `θE=4,10` bright+dim). We did **not** relax `6/2/2/10` post hoc and did **not** unseal real `mag`, `g_flux`, or `centroid_pos_al`.
- **Survivors:** **`N/A`** (`0` real stars searched; `0` candidates; `0` detection claims).

## 5. Phase 22 Discrepancy Resolution (Step 5)

Resolved completely in [03_validation/phase22/DISCREPANCY_RESOLUTION.md](../phase22/DISCREPANCY_RESOLUTION.md) and [witness_reconciliation.json](../phase22/witness_reconciliation.json):
- All `124/1,517` lock hash mismatches between `CANONICAL_LOCK.sha256` and hosted `LOCK.sha256` (`f0560cd`) are exclusively the `124` re-ingested v0.18.0 `derived_ogle/*.csv` files.
- Re-ingesting both witnesses here matched `CANONICAL_LOCK.sha256` bit-for-bit and reproduced canonical local LOVO outputs to 15+ decimal digits (`6.295443912434699`, `PASS_ALL_GATES` and `9.397814385526232`, `PASS_ALL_GATES`).
- Witness 1 (`4064927026560815872/p22_bench_th10`): shifted background fit (`rel 3.4e-4` in `Gaia_G`, `1.25e-3 mas` in `wa_bg`) + `scipy.optimize.least_squares` shallow-ridge sensitivity (`ellis_chi2` diff `+0.0177`) moved `lovo_al_improvement` across `6.25` (`6.2881` vs hosted `6.1231`).
- Witness 2 (`4066757511557068928/p22_bench_th4`): tiny `Gaia_G` background shift (`rel 1.67e-5`, `wa_bg` diff `0.0`) flipped the nearly tied top AL visit gap from visit `0` (`2.293` vs `1.779` → `9.398 PASS`) to visit `3` (`2.246` vs `1.857` → `5.049 FAIL`). Replaying hosted `.npz` reproduced hosted `5.0488` vs `5.0487`.
- **Official conservative Phase 22 result retained:** `24/96` (`25.00%`) fresh benchmark (`θ4`: `5/48`, `θ10`: `19/48`), `25/64` orig, `5/96` overlap, `13/192` grid, `0/891` explicit nulls, `Survey-ready: NO`, `V4 real-sky: NOT_RUN`.

## 6. Recommended Next Pivot (Phase 29)

Do not repeat VVV 2015 bulge tiles expecting dense simultaneous Gaia DR4 coverage. Either:
1. Pivot to a ground survey whose dense bulge cadence overlaps **2017–2018** (`t0 ≈ 2680–2900`, where Gaia DR4 hits `6–10` distinct days in `b310/b295/b296`!), such as **non-event-selected OGLE-IV / KMTNet / MOA bulk** light curves or **Rubin/LSST** prospective epochs; or
2. Explicitly preregister a **separate new prospective protocol** (e.g., Gaia-peak `t0=2760` + non-event-selected 2017 ground photometry, or a separately validated `brightening-only` 5-Gaia-day channel — never retroactively changing Phase 28's frozen gate!).

## 7. Reproduction

```sh
python3 tests/test_phase28.py
python3 02_code/phase28_verify.py
(cd 03_validation/phase28/results && sha256sum -c ENROLLMENT_LOCK.sha256 IR_LOCK.sha256 JOINT_COVERAGE_LOCK.sha256)
```

Release assets (`v0.28.0`) include zipped raw HTTP byte receipts (`raw`, `raw_ir`, `raw_gaia`), all locked CSV tables, `info_limit_sim` synthetic `.npz` injections/fits/scores/manifest, code, configs, figure, logs, and `SHA256SUMS_v0.28.0.txt`.
