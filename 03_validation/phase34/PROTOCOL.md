# Phase 34 — Paired Blind Recovery & Timing-Hidden Experiment (Preregistration)

**Status:** Frozen before any new synthetic scoring or inspection of Phase 34 outcomes.  
**Base commit:** `88ba15e017fa8f63365b9d33ca567db7449013ab` (merged PR #30, `v0.34.0`).  
**Namespace:** `ellis-p34-sim-v1` (cohort rank namespace `ellis-p34-cadence-v1`).  
**Detector:** Frozen Detector v5 (`02_code/phase30_detector.py:screen_joint_v5`), unchanged `03_validation/phase22/phase22_config.json`, `delta_chi2_min = 25.0`. All Phase 33 locks remain untouched.  
**Scope restrictions:** No new sky queries, no real-star rescoring, no detector edits, no merge/tag/release, and no 10,000-star search. RUWE, NSS multiplicity, and astrometric excess remain separate and non-gating.

## 1. Cohort & Job Lock (Frozen)

- Eligible pool: union of `complete_source_ids` across the 29 expansion `real_search/summary.json` files listed in `03_validation/phase33/expansion/PROGRESS_SUMMARY.json` (`2,469` stars across 20 fields; commissioning — including all 12 Stage C validation schedules — is completely excluded, verified 0 overlap with all 100 commissioning enrollees).
- Within each field, rank by ascending hex SHA-256 of ASCII `ellis-p34-cadence-v1:{field}:{gaia_source_id}`. Select first 5 per field. Concatenate fields alphabetically keeping rank order.
- ASCII `field,gaia_source_id\n` (no header, LF endings) SHA-256: `e2381f757e66e7e993c2c3a2a29ff867e746e2aaf7abf85d63febd760c1909cc` (`cohort_100_key.csv`, exact match verified).
- Exact locked counts: **100** unique stars, **224** full-band curves (`zg: 97`, `zr: 99`, `zi: 28`), **897** distinct windows (`120 d: 875`, `60 d: 22`, `30 d: 0`), **1,842** window-band jobs (`zg: 883`, `zr: 837`, `zi: 122`).
- Total base jobs per trial: `224 + 1,842 = 2,066` (`job_lock.csv`). Across 9 trials per star: **900 source trials** and **18,594 scoring jobs**.
- Every star has `>= 2` qualifying 120-day windows (min 2, max 10). No failed star may be replaced.

## 2. Signal-Blind Inputs, Synthesis & Preprocessing Parity

- **Allowlisted inputs only:** From verified Phase 33 archives (`BATCH_SOURCES.json`; 20 local `full_archive.zip.part-*` + 9 unexpired GitHub Actions `result` artifacts verified against `STAGE_A_LOCK.sha256`, `STAGE_B_LOCK.sha256`, `RAW_RECEIPTS.sha256`), extract only:
  - Gaia DR4 `raw_gaia/` via `usecols=AA_SAFE` and `PP_SAFE` (never `centroid_pos_al` or `g_flux`), resolved via `phase32_common.resolve_receipt_path`.
  - ZTF DR `ztf_times.csv` via `usecols=['gaia_source_id','oid','band','mjd','mag_err']` (never `raw_ztf/`, never `mag` or `flux`).
  - Permitted metadata from `cohort_lock.csv` (`gaia_ra`, `gaia_dec`, `gaia_g_mag`, `f_frac_16as`, `gaia_ruwe`, `gaia_aen_mas`, `nss_multiplicity_flag`).
- **Random streams & paired design:**
  - Per-star independent RNG streams: `SHA-256('ellis-p34-sim-v1:geo:{sid}')[:8]` and `SHA-256('ellis-p34-sim-v1:noise:{sid}')[:8]` (big-endian uint64 seed).
  - Shared per-star geometry: `u0 ~ U[0.10, 0.35]`, `phi ~ U[0, 2π)`, `piE ~ U[0.05, 0.35]`, `sign ~ Choice(+1, -1)`, `thetaE = 4.0 mas`, `fs_ground = 1.0`.
  - Peak draws (never snapped to passing windows except the explicit reference row):
    - `anchor`: uniformly choose one distinct qualifying 120-day centre `t0_c` for that star, add `U[-8, +8]` days.
    - `t0_late ~ U[3050, 3500]` TCB days.
    - `t0_early ~ U[1900, 3050)` TCB days.
    - `u0_dim ~ U[1.15, 1.85]` (physical `lens.ellis` dimming wing, never sign-flipped).
  - Shared underlying unit-normal noise vectors per star (`z_al`, `z_g`, per-band `z_ztf_raw`, post-bin `z_ztf_floor`) held fixed across all 9 paired trials of that star.
- **9 trials per star (900 total):**
  1. `bright_ref_120` — Bright Ellis, `t0 = anchor`, `tE = 120`.
  2. `bright_late_30` — Bright Ellis, `t0 = t0_late`, `tE = 30`.
  3. `bright_late_60` — Bright Ellis, `t0 = t0_late`, `tE = 60`.
  4. `bright_late_120` — Bright Ellis, `t0 = t0_late`, `tE = 120` (**primary outcome**).
  5. `bright_early_120` — Bright Ellis, `t0 = t0_early`, `tE = 120`.
  6. `dim_wing_late_120` — Physical Ellis dimming wing (`u0_dim`), `t0 = t0_late`, `tE = 120`.
  7. `pure_null` — Pure noise.
  8. `point_late_120` — Ordinary point lens (`thetaE = 4.0`, `fs_ground = 1.0`), `t0 = t0_late`, `tE = 120`.
  9. `compound_late_120` — Ordinary point lens + chromatic quadratic flux drift (`1.6x` Gaia G) + `sin/cos(3*psi)` AL scan drift (matching `phase29_sim_gate.synthesize`), `t0 = t0_late`, `tE = 120`.
- **Coherence & preprocessing parity:**
  - One coherent event is generated per star per trial; Gaia AL and G arrays are reused across bands; each ZTF band is generated once at unbinned clean timestamps with its own noise vector and reused across overlapping `FULL_BAND_CURVE` and `WINDOW_3TE` jobs.
  - Exact production `phase32_real_search.load_ztf_real_band` math is applied: 0.5-day inverse-variance binning, `t = mjd - 55197.0`, per-window `f_ref = median(|t - t0_ref| > tE_ref)` (if `>= 20`, else full median), `fe_rel = hypot(fe_b / f_ref, 0.005 * max(f_rel, 1.0))`, `p2p_norm_mad` scaling clipped to `[1, 20]`, `earth_parallax_en` on TCB days (never adding `JD_GAIA_EPOCH`), and `±3*tE` ZTF window cut (Gaia stays full-mission).
  - Logged expected sim-vs-production differences:
    1. Real `centroid_pos_al` AGIS 5-sigma CCD residual clip is omitted because real centroids are sealed; `ccd_df['agis']` is set True for all selected clean transits (`cf in {0, 8192}`, `n_ccd >= 2`).
    2. Real `g_flux` baseline is approximated with `f0_approx = 10**(-0.4 * (G - 25.6873668671))` matching `phase32_sim_gate.py`.
    3. Synthetic ZTF unbinned photon noise uses constant baseline `fe_raw = LN10_OVER_2P5 * mag_err` (not scaled by `ratio` at bright peaks) plus post-bin `0.005 * z_ztf_floor` so baseline noise variance matches `hypot(fe_b, 0.005)` without correlating intra-bin exposures.
    4. Synthetic `load_ztf_real_band` operates directly in flux space rather than magnitude space to prevent `log10(<=0)` on noisy faint epochs.
- **Cryptographic blinding & job keys:**
  - Each `(sid, trial_kind)` receives an opaque ID `T_{sha256('ellis-p34-sim-v1:opaque:{sid}:{trial_kind}')[:16]}`.
  - Scoring job key: `{opaque_trial_id}_{base_job_key}`.
  - `blind_inputs/` (uploaded as `phase34-blind-inputs-<run_id>`) contains zero truth columns or signal templates and is locked by `BLIND_INPUT_LOCK.sha256`.
  - `truth/` (uploaded separately as `phase34-truth-hidden-<run_id>`) is never downloaded by scoring shards and is locked by `TRUTH_LOCK.sha256`.
  - Reduction locks `raw_scores_blind.csv` into `SCORES_LOCK.sha256` strictly before downloading or joining `truth_hidden.csv`.
  - Full `.npz` fits are saved for all `FULL_BAND_CURVE` jobs and any flagged `WINDOW_3TE` job.

## 3. Software Environment & Compute Budget

- Pinned environment (`02_code/requirements.txt`): Python `3.12`, `numpy==2.3.5`, `pandas==2.2.3`, `scipy==1.17.0`, `matplotlib==3.10.8`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`.
- Runtime estimate from Phase 33 expansion logs (`51,538` real-star jobs, `mean = 2.721 s`, `FULL = 3.078 s`, `WIN = 2.679 s`) and Stage C commissioning synthetic scores (`sim_ellis_bright mean = 27.62 s`, `dim_wing = 17.03 s`, negative controls `= 1.0–3.9 s`):
  - Real-star-only floor for `18,594` jobs: `~50,609` CPU-s (`~14.1` CPU-hr).
  - With passing Ellis trials running Stage 2a–4 competitors/CV/LOVO: estimated **`19–40` CPU-hours** (`~4.7–10` wall-hours on one 4-vCPU runner).
- Execution plan: **one bounded GitHub Actions workflow** (`.github/workflows/phase34-blind-recovery.yml`) with 1 `prepare` job (`timeout-minutes: 45`), 20 field shards (`G041p14..G079p14`, 5 stars = 45 trials = 621–1,260 jobs each, 4 workers, `timeout-minutes: 150`, expected ~25–60 wall-min/shard), and 1 `reduce` job (`if: always()`, `timeout-minutes: 20`). No self-dispatch, no repeated polling. Checkpointed per job key.

## 4. Evaluation & Decision Rules (Frozen)

- Source-trial completeness: complete iff every assigned job has `status == 'evaluated'`. Any `candidate == True` flag is recorded even on incomplete trials.
- Ellis matched recovery (complete trials only): 1 recovery if any passing fit (`status == 'evaluated' and candidate == True`) satisfies `abs(ellis_t0 - true_t0) <= 0.5 * true_tE`. Record `both`, `full_only`, `window_only`, or `none`. Unmatched flags reported separately.
- Control false flag: any passing control job (`candidate == True`, regardless of completeness). Failed fits are never counted as clean negatives.
- Primary metric: weighted `bright_late_120` matched recovery across the 20 fields with weights `w_f = N_eligible_f / 2,469`.
- Uncertainty: `10,000` fixed-seed (`SHA-256('ellis-p34-bootstrap-v1')`) stratified bootstrap draws resampling whole stars (5 per field with replacement) keeping all 9 trials paired. Report percentile 95% CI conditional on these 20 fields, raw counts, leave-one-field-out range, paired differences vs `bright_late_120`, and a degeneracy flag (`ci_hi == ci_lo` or zero bootstrap std). For zero false flags in a control family, report exact one-sided 95% IID upper bound `1 - 0.05^(1/n_complete_clean)` under an explicit independence assumption.
- Decision hierarchy (no detector threshold changes):
  1. **Incomplete or invalid** — Lock, blinding, job parity, or completion failure -> report affected counts and smallest reproducible fix; withhold scaling recommendation.
  2. **False flag** — Any ordinary control passes -> preserve full fit, name confound, recommend one independent challenge test; do not tune on this pilot.
  3. **Coverage decision** — Complete with clean controls:
     - Lower 95% CI > `30%` (non-degenerate) -> recommend a fresh northern cohort for the specific 120-day benchmark (draft separate prospective protocol requiring separate approval).
     - Upper 95% CI < `30%` -> identify dominant loss from paired trials and rejection stages.
     - CI spans `30%` (or degenerate) -> report uncertainty and estimate extra independent schedules needed.
     - If `30 d`, `60 d`, or early (`[1900, 3050)`) events show poor recovery, explicitly limit the scope of the null result. No automatic expansion.
- Interpretation caveat: The 2,995 milestone concerns a conditional zero-flag bound under independence assumptions; Phase 34 measures simulated recovery on selected schedules. Neither result establishes a physical wormhole abundance limit, survey readiness, or a discovery.
