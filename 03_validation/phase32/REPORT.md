# Phase 32 — Public ZTF DR (`zg`/`zr`/`zi`) + Gaia DR4 `ruwe`/`nss_multiplicity` Scaling & Release-Asset Fix

**Complete (`N = 160` newly enrolled, strictly isolated `f_frac_16as ≥ 0.80`, `n_nbr_2as = 0`, `G = 13.51–15.98`, northern/equatorial `|b| = 14°` stars; `15,840` locked `WINDOWS_99` source-windows; zero anonymous daily rate cap). Stage B signal-blind coverage gate: `160/160` Gaia DR4 `OK` + `157/160` ZTF DR `OK` (`3` `NO_CLEAN_ZTF_OID`, `0` HTTP errors) → `621` unique joint-rich windows (`1,375` window-bands: `563 zg + 609 zr + 203 zi`, `1,367/1,375` with `≥ 10` baseline nights even inside `t_tcb ≤ 3576`), unlocking `97 / 160` (`60.62%`) newly isolated stars (`G060p14: 40/40 = 100.0%`, `G040p14: 37/40 = 92.5%`, `G040m14: 12/40 = 30.0%`, `G060m14: 8/40 = 20.0%`; `63/160` remain sealed; `233` unique full-band curves: `91 zg + 96 zr + 46 zi`). Stage C hash-locked Detector v5 `zg`/`zr` validation gate: `PASS` (`0/176` errors, `0/76` FP, `31/32 = 96.9%` bright `θ4,10` [`zg: 16/16`, `zr: 15/16`], `15/16 = 93.8%` `θ4`, `14/16 = 87.5%` isolated `f16 ≥ 0.80`, `14/16 = 87.5%` physical `sim_ellis_dim_wing` [`zr: 8/8`], `4/4` ideal control; `alt_single_nonagis_glitch` median `Δχ²_AL: 4,544.6 → 5.334`). Stage D one-shot frozen Detector v5 real-data search (`97` stars, `233` full-band curves, `1,375` locked window-bands, `0` errors): EXPLICIT NULL (`0/97` P32 stars, `0/233` curves, `0/1,375` window-bands). Exact one-sided 95% IID UB: `3.04%` Phase 32 alone (`N = 97`), `1.40%` combined multi-survey (`P31 ASAS-SN V3 [115] + P32 ZTF DR [97] = 212` unique strictly isolated `|b| = 14°` stars; `1.83×` tighter than P31 `2.57%`, `6.2×` tighter than P30 `8.68%`, `45.1×` tighter than P29 `63.2%`). Survey-ready: `NO`. Detection claim: `FALSE`.**

- Preregistration locked prior to collecting any Phase 32 data or inspecting any real `mag`/`flux`/`centroid_pos_al`: [PROTOCOL.md](PROTOCOL.md) (commit `7cf4c32`).
- Base commit on `main`: `341d2b3` (PR #25 merge commit, tag/release `v0.31.0`).
- Environment: Python `3.12.16`, NumPy `2.3.5`, Pandas `2.2.3`, SciPy `1.17.0`, Matplotlib `3.10.8`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`.
- Frozen predecessor modules (`phase22_detector.py`, `phase22_config.json`, `phase30_detector.py`, `phase31_*.py`, Phases 22–31 results) remain **strictly untouched**.

## 0. Phase 31 Release-Asset Blocker Diagnosis & Fix (`v0.31.0` `assets=[]`)

- **Root-cause diagnosis:** GitHub API checks confirmed `api.github.com` returned `HTTP 200` with `admin/push` permissions on `SSJ2024/ellis-wormhole-gaia-dr4` (`user: SSJ2024`), whereas direct `gh release upload v0.31.0 archives/v0.31.0/SHA256SUMS_v0.31.0.txt` returned `HTTP 401: Bad credentials` specifically from **`uploads.github.com`** (explaining why `v0.18.0`–`v0.31.0` all had `assets: []`: the remote GitHub plugin credential proxies `api.github.com`/`github.com` rather than `uploads.github.com`).
- **Permanent fix:** Added [`.github/workflows/release-assets.yml`](../../.github/workflows/release-assets.yml) (`permissions: contents: write`, triggered on `push: tags: ['v0.*']` and `workflow_dispatch` with `tag` input). It checks out the target tag, verifies `archives/<tag>/SHA256SUMS_<tag>.txt`, stages `archives/<tag>/*` plus `03_validation/phase<N>/REPORT.md` as `Phase<N>_REPORT.md`, uploads via GitHub's native `${{ github.token }}` (`gh release upload --clobber`), and asserts non-empty `assets` via `gh release view --json assets`. Used to populate **both `v0.31.0` and `v0.32.0`**.
- **Honest Phase 31 baseline preserved (unchanged from repo artifacts):** `115/120` unique bright isolated stars (`180` curves: `114 V + 66 g`, `718` window-bands; `5` remain sealed), Stage C `PASS` (`0/176` errors, `0/76` FP, `27/32 = 84.4%` bright `θ4,10`, `12/16 = 75.0%` `θ4`, `13/16 = 81.25%` isolated `f16 ≥ 0.80`, `9/16 = 56.25%` physical `sim_ellis_dim_wing`, `4/4` ideal control; glitch median `Δχ²_AL: 4,005.4 → 4.004`), Stage D **EXPLICIT NULL (`0/115` total, `0/82` new, `0/180` curves, `0/718` window-bands; 95% IID UB `2.57%` combined, `3.59%` new)**. Note: parenthetical prompt text mentioning `0/1,000,000 MC`, `14/17 recovery`, `0/5 false positives`, and `0/17 vetoes` does **not** match any committed Phase 31 artifact in this repository; exact verified Phase 31 repo values are preserved unchanged.

## 1. Stage A — Metadata-Only Enrollment (`N = 160`, `ruwe`, `nss_multiplicity`, Multi-Radius Crowding)

- **Shared helper promoted:** `02_code/phase32_common.py` exports unit-tested `resolve_receipt_path`, `exact_one_sided_95_ub`, `galactic_to_icrs`, and `compute_crowding_multiradius` (`2″`, `4″`, `8″`, `16″`, `24″`).
- **Disjoint enrollment (`3,809` historical Gaia IDs excluded, including all `120` Phase 30/31 stars):** `40` stars each in `G040p14`, `G040m14`, `G060p14`, `G060m14` (`dec ∈ [-0.23°, +30.22°]`, `G = 13.509–15.976`, median `14.955`, `f_frac_16as ∈ [0.8048, 1.0000]`, median `0.9390`, median `f_frac_4as = 1.0000`, `n_brighter_16as = 0`, `n_nbr_2as = 0`).
- **ESA TAP engineering note:** Splitting `gaiadr4.all_source_flags` and `gaiadr4.nss_multiplicity` into indexed `WHERE source_id IN (...)` UWS queries eliminated the initial 60 s double-join timeout and completed all `4` fields with zero errors.
- **Catalog multiplicity metadata (non-gating):** `ruwe` present on `152/160` stars (median `0.9991`, max `30.0772`; `7` stars `> 1.4`), `4` stars with `astrometric_excess_noise > 0.5 mas`, and **`11` stars flagged in `gaiadr4.nss_multiplicity`**.

## 2. Stage B — Signal-Blind ZTF DR (`zg`/`zr`/`zi`) + Gaia DR4 v5 `WINDOWS_99` Audit

Strict allowlists (`SAFE_ZTF_COLS` omits `mag`/`flux`; `AA_SAFE`/`PP_SAFE` omit `centroid_pos_al`/`g_flux`), single richest clean `oid` per `(source_id, filtercode)` within `1.0″` median separation of Gaia DR4 (never mixing overlapping ZTF field zeropoints), unchanged `12/3/3/10` single-band unmixed & `6/2/2/10` Gaia DR4 v5 rules across `160 × 99 = 15,840` source-windows:

- **Retrieval:** `160/160` Gaia DR4 `OK` (`0` errors) + `157/160` ZTF DR `OK` (`3` `NO_CLEAN_ZTF_OID`, `0` HTTP errors; `5` read timeouts recovered cleanly via `_r1` retries).
- **Totals:** `3,051` ZTF single-band rich, `2,331` Gaia DR4 rich → **`621` unique joint-rich windows** (`619` at `tE=120 d`, `2` at `tE=60 d`, `0` at `tE=30 d`), **`1,375` window-bands (`563 zg + 609 zr + 203 zi`, `1,367/1,375` with `≥ 10` baseline nights inside `t_tcb ≤ 3576`)**, **`233` unique full-band curves (`91 zg + 96 zr + 46 zi`)**, **`97 / 160` (`60.62%`) newly unlocked stars** (`63` remain sealed).
- **Peak `t0` distribution:** `3500` (`92`), `3400` (`75`), `3100` (`74`), `3450` (`74`), `3050` (`71`), `3350` (`64`), `3300` (`50`).

| Field | `(l, b)` / `dec` | Enrolled | Gaia OK | ZTF OK | **Qualified Stars** | Yield | Window-bands (`zg / zr / zi`) | Star-bands (`zg / zr / zi`) |
|---|---|---:|---:|---:|---:|---:|---|---|
| `G040p14` | `(40°, +14°)` / `+12.51°` | 40 | 40 | 39 | **37** | **92.5%** | `176 / 187 / 0` | `37 / 37 / 0` |
| `G040m14` | `(40°, -14°)` / `-0.23°` | 40 | 40 | 38 | **12** | `30.0%` | `17 / 33 / 0` | `12 / 12 / 0` |
| `G060p14` | `(60°, +14°)` / `+30.22°` | 40 | 40 | 40 | **40** | **100.0%** | `358 / 372 / 197` | `36 / 39 / 40` |
| `G060m14` | `(60°, -14°)` / `+16.42°` | 40 | 40 | 40 | **8** | `20.0%` | `12 / 17 / 6` | `6 / 8 / 6` |
| **Total** | **`|b| = 14°` North/Eq** | **160** | **160** | **157** | **97** | **`60.62%`** | **`563 / 609 / 203 = 1,375`** | **`91 / 96 / 46 = 233`** |

**Key scaling discovery:** Northern **`b = +14°` (`G060p14`, `G040p14`)** achieved **`77 / 80` (`96.25%`) joint-rich yield** in `2018–2019.8` overlap with **zero daily request cap**, directly unlocking rapid scaling to `N = 2,995`!

## 3. Stage C — Hash-Locked Synthetic Validation Gate (`zg` + `zr`, Frozen Detector v5)

`8` distinct `(field, band)` real-timing witnesses (`4 zg + 4 zr`, `f_frac_16as ∈ [0.874, 1.000]`, `t0 ∈ {3050..3400}`) + `1` ideal control. All `176` `.npz` injections + `draws.csv` hash-locked in `sim_gate/SIM_LOCK.sha256` strictly **before** scoring (zero real `mag`/`centroid_pos_al` read).

| Suite | Flags / Trials | Rate | Errors | Primary outcome / reject |
|---|---:|---:|---:|---|
| `sim_ellis_bright` (`f_s = 1.0`, `θE = 1,2,4,10 mas`) | `44 / 64` | `68.75%` | 0 | **`θ4,10`: `31/32` (`96.88%` ≥ `50%`)**, **`θ4`: `15/16` (`93.75%` ≥ `30%`)** |
| `sim_ellis_crowded` (`f_s = f_frac_16as ≥ 0.80`, `θE = 4,10`) | `14 / 16` | **`87.50%`** | 0 | `PASS_ALL_GATES` (≥ `50%`) |
| `sim_ellis_dim_wing` (physical `lens.ellis`, `|u0| ∈ [1.15, 1.85]`) | `14 / 16` | **`87.50%`** | 0 | `PASS_ALL_GATES` (`zg: 6/8`, **`zr: 8/8 = 100%`**) |
| `alt_single_nonagis_glitch` (synthetic `0x210` `+15 mas` / `−3.5% G`) | **`0 / 8`** | **`0.0%`** | 0 | **med `Δχ²_AL`: `4,544.596` (v4) → `5.334` (v5)** (`852×` drop) |
| `null_pure` / `alt_point` / `alt_smooth_bump` / `alt_compound` | `0 / 64` | `0.0%` | 0 | `failed_joint_epoch_evidence` / `failed_joint_point` / `failed_abs_chi2_cal` |
| `sanity_ideal_ellis` (`θE = 4, 10 mas`) | `4 / 4` | `100.0%` | 0 | `PASS_ALL_GATES` |
| `sanity_ideal_null` + `sanity_ideal_point` | `0 / 4` | `0.0%` | 0 | `failed_joint_epoch_evidence` / `failed_joint_point` |

- **Per-band parity (`zg` vs `zr`):** `zg`: `bright θ4,10 = 16/16` (`100%`), `crowded = 7/8` (`87.5%`), `dim_wing = 6/8` (`75.0%`), `neg_fp = 0/36`. `zr`: `bright θ4,10 = 15/16` (`93.75%`), `crowded = 7/8` (`87.5%`), `dim_wing = 8/8` (`100%`), `neg_fp = 0/36`.
- **Total false positives:** **`0 / 76` (`0.00%`)**. **Errors:** **`0 / 176`**. All pre-registered gates: **`PASS`** (`real_data_unseal_allowed = True`).

## 4. Stage D — One-Shot Real-Data Search (`WINDOWS_99`, Frozen Detector v5 + `ruwe`/NSS Diagnostics)

- **Full-band curves (`233 / 233` evaluated, `0` errors):** **`0 / 233` candidates** (`0/91 zg`, `0/96 zr`, `0/46 zi`). Reject stages: `174 failed_joint_epoch_evidence`, `44 failed_joint_point`, `7 failed_point_trend_equal`, `4 failed_cv_null`, `1 failed_competitor_point_plus_orbit`, `1 failed_in_event_chi2`, `1 failed_competitor_spline_null`, `1 failed_wing_coverage`.
- **Locked `±3·tE` window-bands (`1,375 / 1,375` evaluated, `0` errors):** **`0 / 1,375` candidates** (`1,232 failed_joint_epoch_evidence`, `123 failed_joint_point`, `13 failed_point_trend_equal`, `3 failed_wing_coverage`, `2 failed_competitor_spline_null`, `2 failed_cv_null`).
- **Exact one-sided 95% IID upper bounds (0 detections):**
  - **Phase 32 ZTF DR alone (`N = 97`):** **`3.04%`** (`0.03041`).
  - **Combined unique strictly isolated `|b| = 14°` (`P31 ASAS-SN V3 [115] + P32 ZTF DR [97] = 212`):** **`1.40%`** (`0.01403`) — **`1.83×` tighter than Phase 31 (`2.57%`)**, **`6.2×` tighter than Phase 30 (`8.68%`)**, **`45.1×` tighter than Phase 29 (`63.2%`)**.

### 4.1 Secondary Diagnostics (Non-Gating)
1. **Catalog `RUWE` + `nss_multiplicity` vs `phase31_binary_diag.py` ([binary_ruwe_diagnostic.csv](results/real_search/binary_ruwe_diagnostic.csv)):** Across `97` scored stars: `4` had `RUWE > 1.4` (`max 3.5341`), `4` were flagged in `gaiadr4.nss_multiplicity`, and `6` triggered `phase31_binary_diag.py` (`1` both `RUWE > 1.4` & `P31`, `5` `P31`-only, `3` `RUWE`-only, `88` neither). Two stars (`G040p14 4496894363091196800`, `RUWE = 0.992`, `null_red_χ²_AL = 11.60`; `G060p14 2041675243181215232`, `RUWE = 0.971`, `null_red_χ²_AL = 5.51`) show high residual `null_red_χ²_AL` despite nominal `RUWE`, while `G040p14 4484975480945641216` (`RUWE = 2.093`) and `G040p14 4496861309021959424` (`RUWE = 2.116`) appear `"clean"` in `P31` because AGIS inflated `e_agis_mas` (`0.399`, `0.333 mas`), and `G060p14 2041654180661483776` (`nss_multiplicity = True`) has `RUWE = 1.005`. All three indicators are complementary and non-redundant.
2. **Legacy Detector v4 replay ([v4_diagnostic_comparison.csv](results/real_search/v4_diagnostic_comparison.csv), `56` curves):** **`0 / 56` v4 candidates**. **`4 / 56` curves suppressed `> 10×`**, led by:
   - **`G040p14 4484974072196305792` (`zr`):** two `0x210` (`528`) non-AGIS transits eliminated (**`48888679995073452`**, **`79321676724577416`**, both `ccd_proc_flags = [512, 8720, 528, …, 528]`, `used_by_agis_al = all false`), **`null χ²_AL: 1,528.964 → 13.987` (`109.3×` drop)**, **`Δχ²_AL: 1,003.673 → 0.313` (`3,207×` drop)**, **`Δχ²_joint_pt: 599.439 → 17.427`**.
   - **`G060m14 1811640814893619968` (`zg`, `zr`):** `null χ²_AL: 335.158 → 15.142` (`22.1×` drop).
   - **`G060m14 1811635278675319296` (`zr`):** `null χ²_AL: 329.424 → 18.850` (`17.5×` drop).
   - **`G060p14 2041675243181215232` (`zg`, `zr`, `zi`):** `null χ²_AL: 1,783.452 → 556.631` (`3.2×` drop; residual excess remains flagged).

- Summary figure: [phase32_ztf_ruwe_results.png](results/phase32_ztf_ruwe_results.png).
- **Verdict:** **EXPLICIT NULL — `0 / 97` Phase 32 ZTF stars (`0 / 233` full-band curves, `0 / 1,375` locked window-bands), `0 / 212` combined isolated multi-survey stars (`P31 + P32`). `Survey-ready: NO`. `Detection claim: FALSE`.**
