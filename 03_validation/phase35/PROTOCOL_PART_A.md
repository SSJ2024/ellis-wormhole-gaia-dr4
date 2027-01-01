# Phase 35 Part A — Archived-Data Real-Background Transfer Challenge (Preregistration)

**Status:** Frozen before generating or scoring any Phase 35 outcome. Part A covers the archived-data challenge **only**; Part B requires separate explicit user approval for new acquisition and real scoring.  
**Base commit:** `1bff303f4f4d601dec87ec80eeff915ef636289a` (open PR #31, Phase 34 head; `main` at `88ba15e017fa8f63365b9d33ca567db7449013ab`).  
**Namespace:** `ellis-p35-transfer-sim-v1` (cohort rank namespace `ellis-p35-transfer-v1`).  
**Detector (frozen, unchanged):** `02_code/phase30_detector.py:screen_joint_v5` (SHA-256 `1146d1bc90b064e03044db7f39d4d3fad9687798a1dd282f20ef088615ea41eb`), `03_validation/phase22/phase22_config.json` (SHA-256 `90231b478a5c6ce97ff9aa8f0d8c28627b9c1276605e42f08fcc70f303546ce9`), `delta_chi2_min = 25.0`.  
**No detector retuning, no new sky queries, no earlier-epoch survey, no merge/tag/release, no 10,000-star expansion.**

## 1. Clarifications Carried Forward from Phase 34 (Preserving Original Records)

Original Phase 33 and Phase 34 documents remain untouched. The following clarifications govern Phase 35:

1. **Time range:** Random late peak times span TCB days `3050–3500` (~2018-05-09 to ~2019-08-02 under `MJD = TCB + 55197.0`). In Phase 34, only `12` early injections fell in `2800–3050` (keep exploratory), and `0/49` before TCB `2500` is an empirical observation with uncertainty — do not infer a sharp physical cutoff.
2. **Phase 34 scope:** The `99/100` (`99.1%`) result applies to bright, unblended (`fs_ground = 1.0`) simulated Ellis events with `θE = 4 mas` and `tE = 120 d` on 100 selected schedules using synthetic noise and omitting the real Gaia CCD residual clip. The `229` `compound_late_120` near-misses were **job rows** (not independent stars); all `229` were rejected.
3. **Closed Phase 33 & preserved seals:** Phase 33 remains closed (`2,900` enrolled, `2,548` complete, `348` cadence-sealed, `4` incomplete). All Phase 30/31 (`5/120`) and Phase 32 (`63/160`) seals remain closed. No simulation is ever counted as a newly searched star.

## 2. Locked 40-Star Cohort & Jobs

- **Eligible pool:** `2,469` fully scored Phase 33 expansion stars across the `29` batch summaries minus all `100` Phase 34 IDs = `2,369` stars. Commissioning, sealed, and incomplete stars are excluded (`0` overlap).
- **Deterministic selection:** Within each of the 20 fields, rank by ascending hex SHA-256 of ASCII `ellis-p35-transfer-v1:{field}:{gaia_source_id}`. Select first `2` per field. No selection by diagnostic, residual, fit, or noise level.
- **Exact key hash (`cohort_40_key.csv`, alphabetical field then rank, no header, LF endings):** `6b058afecff5d201562bf31cc430e69194ce9f621f87ab33c15e4c9635b08323` (exact match verified).
- **Exact counts:** **40** distinct stars, **90** full-band curves (`39 zg`, `40 zr`, `11 zi`), **750** window-band jobs (`362 zg`, `342 zr`, `46 zi`), **840** base jobs/trial → **120 source trials, 2,520 scoring jobs**.
- **Archive sources:** `23` Phase 33 batches (`16` committed `full_archive.zip.part-*` + `7` GitHub Actions `result` artifacts). Originals remain immutable; injections are applied to separate working copies only. No substitution of failed stars.

## 3. Paired Experimental Design (3 Trials per Star)

Independent per-star RNG streams: `SHA-256('ellis-p35-transfer-sim-v1:geo:{sid}')[:8]` and `SHA-256('ellis-p35-transfer-sim-v1:noise:{sid}')[:8]`.  
Shared geometry per star: `t0 ~ U[3050, 3500]` TCB days (never snapped to qualifying window centres), `tE = 120 d`, `θE = 4.0 mas`, `fs_ground = 1.0`, `u0 ~ U[0.10, 0.35]`, `phi ~ U[0, 2π)`, `piE ~ U[0.05, 0.35]`, `sign ~ Choice(+1, -1)`.

| Trial | Background | Injected Signal | Preprocessing Path |
| --- | --- | --- | --- |
| **A** | Phase 34 timing + synthetic noise | Ellis (`θE=4, tE=120, fs=1`) | Phase 34 synthetic path (no real CCD clip) |
| **B** | Actual archived Gaia DR4 + ZTF DR measurements | **Same** Ellis event added before filtering/normalisation | Production `load_gaia_real_v5` (AGIS fit + 5σ CCD clip + pairing) & `load_ztf_real_band` (0.5d bin, `f_ref`, floor, `p2p_norm_mad`, `±3tE` cut) |
| **C** | Same actual archived Gaia DR4 + ZTF DR measurements | Ordinary point lens (`θE=4, tE=120, fs=1`, same geometry) | Same production path as B |

- **Injection rules for B & C (zero extra synthetic noise added):**
  - **Gaia AL (`raw_gaia/..._gaia_al.response`):** Project `thetaE * sc * (ue * sin(phi) + un * cos(phi))` (mas) onto each AF CCD slot `i=1..9` using `t_bary_i = obs_time_tcb[i]/DAY_NS + obs_time_bary_corr/DAY_NS` and `earth_parallax_en(..., observer_au_scale=1.01)` (exact TCB days, no `JD_GAIA_EPOCH`). Add to finite `centroid_pos_al[i]`. Preserve all flags, errors, and non-finite entries.
  - **Gaia G (`raw_gaia/..._gaia_g.response`):** Compute fixed robust baseline `F0_G = median(finite positive g_flux)`. Add `F0_G * (mu_g - 1.0)` in linear flux units to finite positive `g_flux` rows. Preserve `g_flux_error` and `g_n_obs`.
  - **ZTF DR (`raw_ztf/..._ztf.response`):** Per locked `(oid, band)`, compute fixed robust baseline `mag_base = median(clean mag)`. In linear flux space `f_orig = 10**(-0.4*(mag - mag_base))`, form `f_new = f_orig + (mu_z - 1.0)`, convert back `mag_new = mag_base - 2.5*log10(f_new)` when `f_new > 0` (preserve row and log if `f_new <= 0`). Preserve `mjd`, `magerr`, `catflags`, `filtercode`, `oid`.
- **Coherence:** One Gaia realisation reused across bands; one ZTF realisation per `(oid, band)` reused across overlapping full and window jobs.
- **Documented limitations of real-background injection:**
  1. Archived `magerr`, `g_flux_error`, and `centroid_pos_error_al` remain fixed at their observed baseline/original values (photon-noise inflation at bright peak flux is not simulated).
  2. Saturation/nonlinearity ceilings at bright peak magnitudes are not modeled.
  3. Existing upstream Gaia/ZTF source blending and catalog selection (`f_frac_16as >= 0.80`, `n_brighter_16as = 0`, `n_nbr_2as = 0`, `catflags == 0`, `magerr < 1`) remain baked into the archived backgrounds.
  4. Real `centroid_pos_al` may contain unmodeled binary/variability motion; injecting onto it tests whether the 5σ AGIS residual clip and downstream gates preserve or reject the added lens signal under actual correlated residuals.
- **Validation & parity checks before scoring:**
  - Unit tests for zero injection (bit-for-bit parity within `1e-12`) and known constant offset (`+2.0 mas` AL shift, `+0.25×` flux excess).
  - Unchanged fixture parity check comparing production reprocessing (`load_gaia_real_v5`, `load_ztf_real_band`, `screen_joint_v5`) on 1 unmodified archived star (`G041p14`, rank 1) directly against its published unmodified Phase 33 `real_search/scores.csv` rows. Any unexplained parity failure blocks interpretation.

## 4. Blinding, Locking, Evaluation & Proposed Decision Rule (Frozen)

- **Blinding:** Opaque trial IDs `T_{sha256('ellis-p35-transfer-sim-v1:opaque:{sid}:{trial_kind}')[:16]}`. `B` and `C` share identical `raw_csv` format on disk so workers cannot distinguish Ellis from point lens. `truth/` is uploaded separately from `blind_inputs/` and never downloaded by scoring shards. `raw_scores_blind.csv` is locked in `SCORES_LOCK.sha256` strictly before downloading or joining `truth_hidden.csv`.
- **Recovery & false-flag definitions:**
  - Complete trial iff every assigned job has `status == 'evaluated'`.
  - For A and B (complete): count 1 recovery if any passing fit satisfies `abs(ellis_t0 - true_t0) <= 0.5 * true_tE`. Report unmatched flags, failed jobs, and incomplete trials separately.
  - For C: ANY passing job (`candidate == True`, regardless of completeness) is a **false flag**.
- **Proposed decision rule (resource gate for considering Part B; does NOT change Detector v5):**
  - Advance to consideration of Part B **only if**:
    1. Complete, verified results (`120/120` trials, `2,520/2,520` jobs evaluated, `0` errors, `0` missing, parity check PASS, locks valid);
    2. `recovered_A >= 32 / 40`;
    3. `recovered_B >= 32 / 40`;
    4. `recovered_A - recovered_B <= 4`;
    5. `false_flags_C == 0` (`0` passing jobs across all `840` C jobs).
  - Report paired losses/gains (`both`, `A_only`, `B_only`, `neither`), **10,000-draw field-cluster bootstrap 95% CI** for `B - A` (resampling whole fields with replacement), rejection-stage counts, and exact one-sided 95% IID upper bound for `0/40` C flags (`1 - 0.05^(1/40) = 7.22%`, noting this pilot can catch a major failure but cannot prove rare-event specificity).
  - If failed, isolate the dominant cause and stop with one reproducible example. If passed without Part B approval, report results and keep Part B unexecuted.

## 5. Software Environment & Compute Budget

- Pinned (`02_code/requirements.txt`): Python `3.12`, `numpy==2.3.5`, `pandas==2.2.3`, `scipy==1.17.0`, `matplotlib==3.10.8`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`.
- Runtime estimate from Phase 34 (`bright_late_120` mean `19.94 s/job`, `point_late_120` mean `0.85 s/job`):
  - `840 A + 840 B + 840 C` ≈ **`35,000–45,000` CPU-s (`9.7–12.5` CPU-hours)**.
- Execution: **one bounded GitHub Actions run** (`.github/workflows/phase35-part-a.yml`): `gate`, `prepare` (`timeout-minutes: 40`), `10` paired-field shards (2 fields = 4 stars = 12 trials ≈ `252` jobs/shard, `4` workers, `timeout-minutes: 90`, expected `~15–25` wall-min), `reduce` (`if: always()`, `timeout-minutes: 20`). Immutable per-job checkpoints, zero auto-queued repeats, zero self-dispatch.
