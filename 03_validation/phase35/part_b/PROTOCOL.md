# Phase 35 Part B — Prospective Northern Gaia DR4 + ZTF DR Completion Search (Frozen Protocol)

**Status:** **AUTHORIZED & FROZEN** prior to any Phase 35 Part B catalogue query, epoch acquisition, or scoring.  
**Authorization:** Explicit user approval granted `2027-01-01T12:03:31Z` (maximum `540` new enrollments across the `20` established northern cones; frozen Detector v5; GitHub Actions execution; reviewable PR; **no merge, tag, release, detector retuning, or expansion beyond `540`**).  
**Base stack:** `main` (`88ba15e017fa8f63365b9d33ca567db7449013ab`) ← PR #31 (`1bff303f4f4d601dec87ec80eeff915ef636289a`) ← PR #32 (`9e55faceed51ef774caadc97964ce34557e9de63`, Part A `PASS_CONSIDER_PART_B`) ← this branch (`phase35-part-b-northern-completion`).  
**Detector (frozen, unchanged):** `02_code/phase30_detector.py:screen_joint_v5` (`1146d1bc90b064e03044db7f39d4d3fad9687798a1dd282f20ef088615ea41eb`), `03_validation/phase22/phase22_config.json` (`90231b478a5c6ce97ff9aa8f0d8c28627b9c1276605e42f08fcc70f303546ce9`), `delta_chi2_min = 25.0`.  
**Historical draft preserved untouched:** [../PROTOCOL_PART_B_DRAFT.md](../PROTOCOL_PART_B_DRAFT.md).

## 1. Frozen Enrollment, Exclusions & Domain

- **Cones (exact Phase 33 order):** `20` fixed ICRS cones centred at Galactic `b = +14°`, `l = 41,51,61,71,43,53,63,73,45,55,65,75,47,57,67,77,49,59,69,79`, radius `0.40°`.
- **Selection & isolation:** `40° <= l <= 80°`, `13.6° <= b <= 14.4°`, `dec > +10°`, `13.5 <= G <= 16.0`, finite `PM <= 50 mas/yr`, `has_epoch_astrometry = true`, `has_epoch_photometry = true`, `f_frac_16as >= 0.80`, `n_brighter_16as = 0`, `n_nbr_2as = 0` (`24"` crowding metrics).
- **Exact cap:** **`27` new eligible stars per field × `20` cones = `540` maximum enrollments.** No inter-field replacement, no substitution after outcomes, no cap change.
- **Ranking namespace:** Ascending hex SHA-256 of ASCII `phase35-northern-completion-v1:{field}:{gaia_source_id}`.
- **Exact historical exclusions:** **`6,869`** Gaia DR4 source IDs (`3,809` pre-P32 + `160` P32 enrolled + `100` P33 commissioning + `2,800` P33 expansion), integer-sorted newline-delimited SHA-256 **`223d1e0a495d3152201d130bfcd3b86bae7a05c382422088b9cf4f81277f3f08`**. Phase 33 remains closed (`2,900` enrolled, `2,548` complete, `348` cadence-sealed, `4` incomplete); all Phase 30/31 (`5/120`) and Phase 32 (`63/160`) seals remain closed.
- **Metadata queries:** Separate `gaiadr4.all_source_flags` (`<= 50`/query) and `gaiadr4.nss_multiplicity` (`<= 100`/query) `IN (...)` queries; no multi-table joins. Keep `RUWE > 1.4`, `nss_multiplicity_flag`, and `phase31_binary_diag.classify_astrometric_excess` separate and non-gating.
- **Batching:** Split Stage A cohort into immutable batches of `<= 100` IDs (`batch_000`..`batch_005`, max `100, 100, 100, 100, 100, 40`).

## 2. Stage B Transport, Sealing & Stage C Gate Applicability

- **Transport:** Reuse audited `phase33_resume_transport.py --hats-first` (batched Gaia DR4 DataLink `EPOCH_ASTROMETRY`/`EPOCH_PHOTOMETRY` + indexed IRSA DR24 HATS/parquet ZTF `zg`/`zr`/`zi`, `BAD_CATFLAGS_MASK = 32768`, `<= 4` workers/endpoint, verified SHA-256 raw receipts) and `phase33_stage_b.py --receipts-only --offline` (single richest clean `oid` per band within `1.0"`, allowlist-only signal-blind parsing, unchanged `WINDOWS_99`, Gaia v5 `6/2/2/10`, ZTF `12/3/3/10`).
- **Separate locks:** `STAGE_A_LOCK.sha256` before epoch access; `STAGE_B_LOCK.sha256` before real scoring.
- **Gate applicability check (`GATE_APPLICABILITY.json`):** Restore and verify immutable Phase 33 commissioning archive (`commissioning_run_52697801601_1.zip`, run `52697801601`), run `phase33_real_search.authorize`, and explicitly confirm unchanged domain, supported bands (`zg`, `zr`, `zi`), `WINDOWS_99`, frozen `phase30_detector.py` & `phase22_config.json` SHA-256, and zero overlap with all `6,869` historical exclusions. If any check fails, **hold scoring**.

## 3. Stage D Execution & Stop-on-First-Candidate Rule

- **Execution:** Sequential guarded chain `stage_a` → `batch_000` → `batch_001` → `batch_002` → `batch_003` → `batch_004` → `batch_005` → `reduce` in one bounded GitHub Actions workflow (`.github/workflows/phase35-part-b.yml`).
- **Immediate stop safeguard:** Inside each batch, jobs submit in small waves (`<= score_workers`). On the **first passing real job (`candidate == True`)**, including on an incomplete source:
  1. Immediately cancel/skip all unstarted jobs in that batch and record them in `real_search/outstanding_jobs.csv`.
  2. Preserve the passing job's `.npz` fit (even for `WINDOW_3TE` jobs), full score JSON, raw receipts, and `CANDIDATE_STOP.json`.
  3. Block all subsequent batches via workflow `if: needs.batch_k.outputs.stop != 'true'`.
  4. Report strictly as **one unexplained candidate requiring independent vetting** (CCD/AGIS, transit, lens/variability, nearby sources, external photometry) — **never a detection claim**.

## 4. Reporting Populations, Sensitivity Benchmark & Null Bounds

| Reporting Population | Prior Complete (`0` flags) | Additional Needed for `2,995` |
| --- | ---: | ---: |
| **Primary:** same 20 cones (`Phase 33 + Phase 35 Part B`) | `2,548` | `447` |
| **Secondary:** all Gaia + ZTF (`Phase 32 + Phase 33 + Phase 35 Part B`) | `2,645` | `350` |
| **Descriptive:** all surveys incl. ASAS-SN (`Phase 30/31 + Phase 32 + Phase 33 + Phase 35 Part B`) | `2,760` | `235` |

- **Benchmark & coverage:** Freeze `tE = 120 d`, `TCB 3050–3500` (~May 2018 – August 2019) as the sensitivity benchmark; report actual qualifying window coverage (`tE=120` windows inside `[3050, 3500]`) separately from total completed stars.
- **Counting rule:** Unique stars counted as complete **only** when every locked job has `status == 'evaluated'`. Report exclusions, cadence-sealed, incomplete, and complete separately for Phase 35 Part B alone and all three populations, with per-field counts.
- **Zero-flag bound & shared-field dependence:** If `0` flags across all evaluated jobs, label `1 - 0.05^(1/N)` strictly as the one-sided 95% bound on the selected-star flag probability under independent, equal-probability trials, paired with an explicit design-effect sensitivity table (`DEFF(rho) = 1 + (m_w - 1) * rho`, `N_eff = N / DEFF(rho)`) for `rho in {0, 0.01, 0.05, 0.10, 0.25, 0.50, 1.0}` and the cone-level bound `1 - 0.05^(1/K)` (noting an all-zero bootstrap cannot estimate shared-field dependence).
- **No physical wormhole abundance limit or survey-readiness claim.**
