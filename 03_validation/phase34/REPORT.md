# Phase 34 — Paired Blind Recovery & Timing-Hidden Experiment (Frozen Detector v5)

## Plain-English Answer

**Decision: `EXPANSION_SUPPORTED_FOR_120D_BENCHMARK`** (late-mission northern ZTF window only; separate approval required for any new acquisition).

On 100 hash-selected Phase 33 expansion schedules (`900` source trials, `18,594 / 18,594` jobs evaluated, `0` errors, `0` missing), **frozen Detector v5 recovered `99 / 100` bright 120-day Ellis-like events (`θE = 4 mas`, `fs_ground = 1`) when their peak time was drawn at random across TCB `3050–3500`**, giving a field-weighted recovery rate of **`99.1%` (95% bootstrap CI `97.4%–100.0%`; LOFO `99.1%–100.0%`, non-degenerate)**. All three ordinary control families produced **`0 / 300` false flags (`0 / 6,198` jobs; exact one-sided 95% IID upper bound `2.95%` per family under independence)**.

**Important scope limit (why time coverage still matters):** recovery drops sharply for events peaking earlier in the Gaia DR4 mission (**`40 / 100` = `40.7%` over TCB `[1900, 3050)`**, and **`0 / 49` = `0.0%` before TCB `2500`**), because ZTF DR begins in 2018 (~TCB `2998`). Even with `0` 30-day qualifying windows in Phase 33, full-band curves and longer windows still recovered **`86 / 100` (`86.6%`)** bright late 30-day events and **`95 / 100` (`95.9%`)** bright late 60-day events.

**Recommended next action:** Keep Phase 33 closed. If pursuing the `2,995` conditional zero-flag milestone for the **late-mission (`TCB 2800–3500`)** northern benchmark, review and separately approve the drafted [Phase 35 prospective protocol](DRAFT_PHASE35_PROTOCOL.md) (`22` new eligible stars per field across 20 fields, cap `440`, projected `~387` completions). Do **not** extrapolate this null to `2014–2017` (TCB `< 2500`); probing earlier peaks requires earlier ground-based time coverage rather than more northern ZTF stars.

---

## Run Provenance & Execution Ledger

- **Base commit:** `88ba15e017fa8f63365b9d33ca567db7449013ab` (merged PR #30, `v0.34.0`).
- **Frozen protocol:** [PROTOCOL.md](PROTOCOL.md) (SHA-256 locked in `SHA256SUMS_PRE_RUN.txt` before scoring).
- **Phase 33 reconciliation:** [RECONCILIATION.md](RECONCILIATION.md) (`46,010` expansion + `1,456` commissioning = `47,466` window-band jobs, `4` errors; `NEXT_STEPS.md` line 11 double-counted commissioning as `48,922`). Original Phase 33 evidence and all seals remain untouched.
- **Cohort & job lock:** `cohort_100_key.csv` SHA-256 `e2381f757e66e7e993c2c3a2a29ff867e746e2aaf7abf85d63febd760c1909cc` (`100` unique stars, `0` commissioning overlap, `224` full-band curves [`97 zg`, `99 zr`, `28 zi`], `897` distinct windows [`875` at `120 d`, `22` at `60 d`, `0` at `30 d`], `1,842` window-band jobs → `18,594` jobs across `900` opaque trials).
- **First attempt (`p34_paired_v1`, run [53076909357](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/53076909357)):** Verified all 29 batch archives and built separated blind/truth locks, but **`0 / 18,594` jobs were evaluated** (`INCOMPLETE_OR_INVALID`) because pandas 2.2.3 / numpy 2.3.5 serialized `ga_tid` as an `object` array rejected by `allow_pickle=False`. No Detector v5 scores were computed or viewed.
- **Fix (`de9e7f7`):** Serialized `ga_tid` as Unicode (`'U'`), added `ga_t_native` (caught by new end-to-end regression test in `tests/test_phase34.py`), and added a fail-fast preflight loader check in `phase34_score.py`. Protocol, cohort, random streams, and detector remained unchanged.
- **Science run (`p34_paired_v2`, run [53078136857](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/53078136857)):** `23 / 23` jobs succeeded (`gate`, `prepare`, `20` field shards, `reduce`), **`18,594 / 18,594` jobs evaluated**, `0` errors, `0` missing, `0` duplicates, `0` shard lock mismatches, `7,512` passing jobs (all on Ellis trials).
- **Compute used:** `258,367.0` `runner_seconds` (**`71.77` CPU-hours**, mean `13.9 s/job`: `35.1–35.7 s` on late `30/60 d`, `18.8–19.9 s` on late/ref `120 d`, `7.1 s` on dim wing, `5.3 s` on early `120 d`, `0.85–1.32 s` on controls).
- **Environment:** Python `3.12.16`, `numpy 2.3.5`, `pandas 2.2.3`, `scipy 1.17.0`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`.
- **Blinding locks:** `BLIND_INPUT_LOCK.sha256` = `b6a9773243baba457ee0359956afff57fa9c081ea28f1c26ad438c07b4f4668d`; outputs locked in `SCORES_LOCK.sha256` strictly before downloading or joining `truth_hidden.csv` (`TRUTH_LOCK.sha256`).

---

## 9-Row Paired Recovery & Control Table

Field weights use each field's share of the `2,469` complete Phase 33 expansion stars (`10,000` stratified bootstrap draws, resampling `5` whole stars/field with replacement, keeping all `9` trials paired).

| Trial | Complete / Total | Matched / False Flag | Missed | Unmatched Flags | Recovery Source (full / win / both) | Weighted Rate | 95% Bootstrap CI | LOFO Range | 0-Flag 95% IID UB* |
| --- | ---: | ---: | ---: | ---: | :---: | ---: | :---: | :---: | ---: |
| `bright_ref_120` (anchored) | 100/100 | 97/100 | 3 | 0 | 2 / 4 / 91 | 97.2% | [94.2%, 100.0%] | [97.0%, 98.2%] | — |
| **`bright_late_120` (primary)** | **100/100** | **99/100** | **1** | **0** | **5 / 3 / 91** | **99.1%** | **[97.4%, 100.0%]** | **[99.1%, 100.0%]** | — |
| `bright_late_60` | 100/100 | 95/100 | 5 | 0 | 0 / 0 / 95 | 95.9% | [92.5%, 98.8%] | [95.6%, 97.4%] | — |
| `bright_late_30` | 100/100 | 86/100 | 14 | 0 | 1 / 5 / 80 | 86.6% | [80.5%, 92.4%] | [85.8%, 88.6%] | — |
| `bright_early_120` (`[1900, 3050)`) | 100/100 | 40/100 | 60 | 0 | 7 / 1 / 32 | 40.7% | [31.9%, 49.9%] | [38.3%, 41.9%] | — |
| `dim_wing_late_120` (`u0 1.15–1.85`) | 100/100 | 93/100 | 7 | 1 | 42 / 1 / 50 | 92.9% | [88.0%, 97.2%] | [92.4%, 94.9%] | — |
| `pure_null` (control) | 100/100 | 0/100 FF (`0` jobs) | — | — | — | 0.0% | [0.0%, 0.0%] (deg.) | [0.0%, 0.0%] | 2.95% |
| `point_late_120` (control) | 100/100 | 0/100 FF (`0` jobs) | — | — | — | 0.0% | [0.0%, 0.0%] (deg.) | [0.0%, 0.0%] | 2.95% |
| `compound_late_120` (control) | 100/100 | 0/100 FF (`0` jobs) | — | — | — | 0.0% | [0.0%, 0.0%] (deg.) | [0.0%, 0.0%] | 2.95% |

*Exact one-sided 95% IID upper bound `1 - 0.05^(1/100) = 2.95%` per control family under an explicit independence assumption across the 100 stars. Repeated trials and windows do not create additional independent stars.

Note on the 1 unmatched Ellis flag: `dim_wing_late_120` on `G067p14 2092905441288338560` (`zi` full curve; `true_t0 = 3494.3`, fitted `ellis_t0 = 3637.1`, `|Δt0| = 142.7 d > 60 d`, edge-of-mission dimming wing).

![Phase 34 Paired Blind Recovery Plot](results/paired_recovery.svg)

## Paired Contrasts vs. `bright_late_120`

| Contrast (`A − B`) | A only | B only | Both | Neither | Weighted Diff (pp) | 95% Bootstrap CI (pp) | LOFO Range (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | :---: | :---: |
| Random late 120 − Anchored 120 | 3 | 1 | 96 | 0 | +1.9 | [−1.4, +5.6] | [+0.9, +2.1] |
| Random late 120 − Early 120 | 59 | 0 | 40 | 1 | **+58.5** | **[+49.2, +67.3]** | [+57.2, +60.8] |
| Random late 120 − Late 60 | 5 | 1 | 94 | 0 | +3.3 | [−0.2, +6.9] | [+1.7, +4.3] |
| Random late 120 − Late 30 | 14 | 1 | 85 | 0 | +12.6 | [+6.5, +18.9] | [+10.5, +14.0] |
| Random late 120 − Dim wing 120 | 7 | 1 | 92 | 0 | +6.3 | [+1.6, +11.3] | [+4.2, +7.5] |

Timing-anchor inflation is **not** responsible for Phase 33's bright 120-day late-window sensitivity (random late 120 d vs anchored 120 d differs by `+1.9 pp`, CI spanning 0). Note also that `dim_wing_late_120` relies heavily on full-band curves (`42 / 93` recovered by `full_only`).

## Early-Mission Blind Spot (`bright_early_120` by `true_t0`)

| `true_t0` Range (TCB days) | Trials | Recovered | Recovery Rate |
| --- | ---: | ---: | ---: |
| `[1900, 2200)` | 25 | 0 | **0.0%** |
| `[2200, 2500)` | 24 | 0 | **0.0%** |
| `[2500, 2800)` | 39 | 28 | 71.8% |
| `[2800, 2950)` | 7 | 7 | 100.0% |
| `[2950, 3050)` | 5 | 5 | 100.0% |

All `49 / 49` bright 120-day events peaking before TCB `2500` (~early 2017) were missed because ZTF DR starts in 2018 (~TCB `2998`).

## Most Common Reason for Missed Injections & Control Vetoes

- **All 90 missed complete Ellis trials (of 600):** **`failed_joint_epoch_evidence` (`61 / 90`, `67.8%`; `58` from `bright_early_120`)**, followed by `failed_cv_point` (`11`), `failed_point_trend_equal` (`5`), `failed_lovo` (`4`), `failed_cv_null` (`4`), and 1 each of `failed_competitor_smooth_bump_dip_tied`, `failed_cv_point_trend`, `failed_joint_point`, `failed_cv_smooth`, and `failed_wing_coverage`.
- **Non-early missed trials (30 of 500):** `failed_cv_point` (`10`), `failed_point_trend_equal` (`5`), `failed_lovo` (`4`), `failed_cv_null` (`4`), `failed_joint_epoch_evidence` (`3`).
- **Single missed `bright_late_120` trial:** `G045p14 4522173028768913280` (`t0 = 3301.4`, `u0 = 0.342`, `piE = 0.108`) had strong photometry (`dchi2_ground_null = 12,529–91,445`, `dchi2_G_null = 5,473`, `dchi2_joint_point = 712–2,004`) and moderate AL signal (`dchi2_AL_null = 24.1`), rejected at **`failed_cv_point`** (held-out Gaia AL CV vs. point lens).
- **Control rejections (`0 / 6,198` passing jobs):**
  - `pure_null`: `2,066 / 2,066` rejected at `failed_joint_epoch_evidence` (max `dchi2_joint_point = 21.12`, `0` near misses).
  - `point_late_120`: `2,040 / 2,066` rejected at `failed_joint_point` (max `dchi2_joint_point = -50.33`, `0` near misses), `26` at `failed_joint_epoch_evidence`.
  - `compound_late_120`: `1,861` rejected at `failed_joint_point`, **`178` (all `FULL_BAND_CURVE`) at `failed_abs_chi2_cal`**, `24` at `failed_joint_epoch_evidence`, `3` at `failed_in_event_chi2` (`229` Stage-1 `near_miss` rows passed `joint_gate` with `dchi2_joint_point` up to `6,583.88`, then all `229` were cleanly vetoed by goodness-of-fit and point-lens checks).

## Limitations & Non-Claim Statement

The `2,995` milestone concerns a conditional zero-flag bound under independence assumptions. Phase 34 measures simulated recovery of bright `θE = 4 mas`, unblended (`fs_ground = 1`) Ellis-like events and three synthetic control models on `100` selected northern observing schedules. Real-sky confounds outside these three synthetic control families (e.g., variable binaries, flares, unmodeled instrumental systematics) are not excluded by `0 / 300` synthetic false flags. Neither result establishes a physical wormhole abundance limit, survey readiness, or a discovery.

## Reproducible Artifacts (`03_validation/phase34/results/`)

- `summary.json`, `summary_9_trials.csv`, `paired_differences.csv`, `lofo_checks.csv`, `rejection_stages.csv`
- `trial_outcomes.csv` (900 source-trial rows), `raw_scores_blind.csv.gz` (18,594 job rows; uncompressed SHA-256 locked in `SCORES_LOCK.sha256`), `truth_hidden.csv`, `false_flag_details.csv`, `unmatched_ellis_flags.csv`, `unfinished_jobs.csv`
- `paired_recovery.svg`, `paired_recovery.png`
- `BLIND_INPUT_LOCK.sha256`, `SCORES_LOCK.sha256`, `TRUTH_LOCK.sha256`, `OUTPUT_MANIFEST.sha256`, `RESULTS_SHA256SUMS.txt`
- Full GitHub Actions artifact (including `flagged_fits/`): `phase34-final-results-53078136857` on run [53078136857](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/53078136857).
