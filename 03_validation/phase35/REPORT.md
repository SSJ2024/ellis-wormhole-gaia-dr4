# Phase 35 Part A Report — Archived-Data Real-Background Transfer Challenge

**Decision (frozen rule, Part A only): `PASS_CONSIDER_PART_B`.**  
**Part B status: NOT AUTHORIZED / NOT EXECUTED.** No new sky queries, no real-star rescoring beyond the unchanged 1-star parity fixture, no detector changes, no merge, tag, release, or 10,000-star expansion.

> **Distinguishing evidence classes:**
> - **Simulated reference (Trial A):** synthetic noise on archived timing (`A_synth_ellis`).
> - **Injections on real backgrounds (Trials B & C):** coherent physical models added to immutable-derived working copies of actual archived Gaia DR4 + ZTF DR measurements prior to production filtering, AGIS fit, 5σ CCD residual clip, binning, and MAD error calibration (`B_real_ellis`, `C_real_point`). **No simulation or real-background injection counts as a newly searched star.**
> - **Real-sky search outcomes (unchanged):** Phase 33 remains closed (`2,900` enrolled, `2,548` complete, `348` cadence-sealed, `4` incomplete; `0` candidates across `2,548` Phase 33 complete stars, `0/2,760` combined including `115` P30/31 ASAS-SN + `97` P32 Gaia+ZTF). All older seals (`5/120` P30/31, `63/160` P32) remain closed.

## 1. Plain-English Outcome

Frozen Detector v5 (`02_code/phase30_detector.py:screen_joint_v5`, unchanged `03_validation/phase22/phase22_config.json`, `delta_chi2_min = 25.0`) passed every preregistered Part A transfer gate on `40` deterministically selected northern stars (`2`/field across `20` cones, `120` trials, `2,520/2,520` jobs evaluated, `0` errors, `0` missing, `0` unmatched flags):

- **Unchanged production parity fixture (`G041p14 4497050012706530944`, `zg`/`zr`):** **PASS** (`abs_diff_null_chi2_AL = 0.0` in both bands; `abs_diff_dchi2_joint_point = 2.08e-17` `zg`, `0.0` `zr`; exact count/status/reject matches).
- **Trial A (synthetic noise + Ellis, `θE = 4 mas`, `tE = 120 d`, `TCB 3050–3500`):** **`39/40` (`97.5%`, 95% field-cluster CI `[92.5%, 100.0%]`)** — `36` both full+window, `3` window-only, `0` full-only, `1` missed.
- **Trial B (real archived background + same Ellis + production prep):** **`40/40` (`100.0%`, 95% CI `[100.0%, 100.0%]`, degenerate CI flagged)** — **`40/40` both full+window**, `0` missed.
- **Paired transfer (`B − A`):** **`+1/40` (`+2.5 pp`, 95% field-cluster CI `[0.0, +7.5 pp]`)** — `39` both, `0` lost on real background (`A_only`), `1` gained on real background (`B_only`: `G057p14 4539087846928576512`), `0` neither.
- **Trial C (real archived background + ordinary point lens, same geometry):** **`0/40` false flags (`0/840` passing jobs)**. Exact one-sided 95% IID upper bound: **`7.22%`** (`0.072158`). This pilot can catch a major transfer failure, **not** prove rare-event specificity.

## 2. Paired Summary & Rejection Breakdown

![Phase 35 Part A paired transfer summary](results/paired_transfer.png)

| Trial | Background & Signal | Complete | Recovered / False Flag | Rate (95% field-cluster CI) | Full / Win / Both | Passing Jobs | Leading Non-Passing Stage (Jobs) |
| --- | --- | ---: | ---: | --- | --- | ---: | --- |
| **A** (`A_synth_ellis`) | Synthetic noise + Ellis (`120 d`) | `40/40` | `39/40` recovered (`1` miss) | `97.5%` `[92.5%, 100.0%]` | `0 / 3 / 36` | `673/840` (`78/90` full) | `failed_cv_point` (`75`) |
| **B** (`B_real_ellis`) | Real bg + Ellis (`120 d`, prod prep) | `40/40` | `40/40` recovered (`0` miss) | `100.0%` `[100.0%, 100.0%]`* | `0 / 0 / 40` | `699/840` (`85/90` full) | `failed_point_trend_equal` (`63`) |
| **C** (`C_real_point`) | Real bg + Point lens (`120 d`, prod prep) | `40/40` | `0/40` false flags (`0/840` jobs) | `0.0%` (`95% IID UB 7.22%`)* | — | `0/840` (`0/90` full) | `failed_joint_point` (`838`) |

\*Collapsed field-cluster bootstrap CI (`boot_std = 0.0`) flagged as degenerate in `results/summary.json`.

### Key Diagnostic Observations
1. **Why B slightly outperformed A (`40/40` vs `39/40`; `699` vs `673` passing jobs):**
   - On these bright, isolated real backgrounds, formal Gaia/ZTF uncertainties plus systematic floors (`FLOOR_A_G = 0.15 mas`, `FLOOR_F_OPT = 0.005`) are conservative: median `null_chi2_AL` was **`159.11` (B)** vs **`229.86` (A)** (median `B/A` ratio **`0.70`**), and median `mad_scale` was **`1.000` (B/C)** vs **`1.051` (A)**. Trial A drew full unit-variance Gaussian noise scaled by `hypot(sigma, FLOOR, e_agis)` plus post-bin `FLOOR_F_OPT` noise.
   - Gaia's 5σ CCD residual clip removed **only 1 transit across all 40 stars** (`G047p14 4523555321040944384`: `116 → 115` transits in both B and C).
   - **Leading miss / sole A-only miss (`G057p14 4539087846928576512`, `t0 = 3221.14`, `u0 = 0.194`, `piE = 0.260`):** `0/22` A jobs passed (all `22` failed `failed_cv_point` despite strong `dchi2_joint_point = 938.8 zg / 1581.9 zr` and accurate `ellis_t0 = 3220.7–3221.0`), whereas `22/22` B jobs passed (`dchi2_joint_point = 1385.6 zg / 1973.8 zr`).
2. **Notable real-background point-lens near-miss (`C_real_point`):**
   - Across `840` C jobs, `838` rejected at `failed_joint_point`, `1` at `failed_joint_epoch_evidence` (`G053p14 4535581092030923136`, `WINDOW_3TE zg t0=3050 tE=60`, `dchi2_joint_point = -39.13`), and `1` at `failed_point_trend_equal` (`G079p14 2128335451145945088`, `FULL_BAND_CURVE zg`).
   - That `G079p14 2128335451145945088` `zg` curve showed genuine baseline scatter/drift (`red_chi2_ground = 1.70`, `red_chi2_G = 1.99`) that initially drove `dchi2_joint_point = +734.93` (`ground +861.88`, `G -113.34`, `AL -13.61`), but Detector v5's equal-flexibility point+trend fit reduced `point_chi2` from `2079.91 → 1049.42` (`et_trend_chi2 = 1132.47`), rejecting cleanly at `dchi2_joint_pt_trend_eq = -83.05` (while `zr` rejected at `-132.04` and all `12/12` `WINDOW_3TE` jobs rejected at `<= -106.61`).
3. **Zero non-positive injected fluxes:** `g_nonpos = 0` (`4,540` Gaia G rows shifted per trial kind) and `ztf_nonpos_kept = 0` (`84,325` ZTF rows shifted per trial kind); `38,396` AF CCD slots shifted per trial kind (`median max |ΔAL| = 0.673 mas` Ellis, `1.357 mas` point).

Per-star side-by-side outcomes (`40` rows) are in [results/star_level_paired.csv](results/star_level_paired.csv); per-trial records (`120` rows) in [results/trial_outcomes.csv](results/trial_outcomes.csv); full rejection counts in [results/rejection_stages.csv](results/rejection_stages.csv); blind job table in [results/raw_scores_blind.csv.gz](results/raw_scores_blind.csv.gz).

## 3. Limitations & Clarifications Preserved

- **Time & Phase 34 clarifications:** `TCB 3050–3500` corresponds to ~May 2018 – August 2019 (`MJD = TCB + 55197.0`). In Phase 34, only `12` early injections fell in `2800–3050` (exploratory), and `0/49` before TCB `2500` is an observation with uncertainty, not a sharp physical cutoff. Phase 34's `99/100` applies strictly to bright unblended `θE = 4 mas, tE = 120 d` synthetic events on selected schedules without the real CCD clip; its `229` `compound_late_120` near-misses were job rows, all rejected.
- **Injection limitations:** Archived `magerr`, `g_flux_error`, and `centroid_pos_error_al` remain fixed at observed values (peak photon-noise inflation and saturation/nonlinearity are unmodeled); upstream isolation and catalog selections (`f_frac_16as >= 0.80`, `n_brighter_16as = 0`, `n_nbr_2as = 0`, `catflags == 0`, `magerr < 1`) remain baked into archived backgrounds.
- **No abundance / readiness claim:** Neither Part A nor the `2,995` milestone establishes a physical wormhole abundance limit, rare-event specificity, or survey readiness.

## 4. Reproducibility, Hashes, Compute & Artifacts

- **PR #32 (stacked on open PR #31 at `1bff303f4f4d601dec87ec80eeff915ef636289a`):** https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/pull/32
- **GitHub Actions run (`13/13` jobs `success`):** https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/53106974619
- **CI checks:** `Phase 35 Part A checks` (`53106974577`, `success`), `Smoke Tests` (`53106974477`, `success`).
- **Environment (`blind_manifest.json`):** Python `3.12.16`, `numpy==2.3.5`, `pandas==2.2.3`, `scipy==1.17.0`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`.
- **Actual compute:** **`27,135.2` CPU-s (`7.54` CPU-hr)** across `2,520` jobs (`A`: mean `16.47 s`, `B`: mean `14.95 s`, `C`: mean `0.88 s`); **`128.35` GitHub runner-minutes** across `13` jobs (`124.12` min across 10 scoring shards); **`31.57` min** end-to-end wall time (`07:28:48Z`–`08:00:22Z`).
- **Durable final bundle (90-day retention, incl. `flagged_fits/` Ellis A/B `.npz` fits, `42.5 MB`):** `phase35-final-results-53106974619` (artifact ID `18389309422`). Separate cryptographic inputs: `phase35-blind-inputs-53106974619` (`18389105565`) and `phase35-truth-hidden-53106974619` (`18387968268`).
- **SHA-256 locks (all verified `OK`):**
  - `cohort_40_key.csv`: `6b058afecff5d201562bf31cc430e69194ce9f621f87ab33c15e4c9635b08323`
  - `BLIND_INPUT_LOCK.sha256`: `3502e5f0ead59fad5569ba9513a53ecc03fb9d732f5d1db759d4877d40f05e2f`
  - `SCORES_LOCK.sha256`: `efab15a7646411ef87f7ac71858345af0dad1509fbddb6009a4b5ffb256ce2d9`
  - `TRUTH_LOCK.sha256`: `0a5de903ea647483dad96c4f4e9e4f926f0a528b1ec4e512412f560c242b1dfb`
  - `OUTPUT_MANIFEST.sha256`: `674fd80d5b5816e7f6d37ea3b1c1356aa0529d6299c1f869302daf6b8aa75639`
  - `raw_scores_blind.csv.gz`: `aaad0ffa5c140350e2a54c85f7d255e922da333ade7091b872df97149c40c69c`
  - `paired_transfer.png`: `fb7b137900afcbad810083ed08173e3365ac82107d6de85d7416d7b296312e05`

## 5. Single Recommended Next Action

Review PR #31 and PR #32, then **decide explicitly whether to authorize Phase 35 Part B** under [PROTOCOL_PART_B_DRAFT.md](PROTOCOL_PART_B_DRAFT.md): a fresh northern cohort of **`27` new eligible stars per field × `20` cones = `540` maximum enrollments** (excluding the verified union of **`6,869`** historical IDs, rank namespace `phase35-northern-completion-v1:{field}:{gaia_source_id}`, stopping immediately on the first passing real job). At Phase 33's `2,548/2,900` completion rate, `540` enrollments project `~474` new completions (`~3,022` primary same-20-cone total, `~3,119` all Gaia+ZTF incl. Phase 32, `~3,234` descriptive incl. ASAS-SN), with no guarantee. **Do not begin acquisition until Part B and the `540` cap are explicitly approved.**
