# Phase 35 (DRAFT) — Prospective Northern Gaia DR4 + ZTF DR Completion Cohort

**STATUS: DRAFT ONLY — REQUIRES SEPARATE EXPLICIT USER APPROVAL BEFORE ANY CATALOGUE QUERY, EPOCH ACQUISITION, OR EXECUTION.**  
Phase 33 remains permanently closed (`2,900` enrolled, `2,548` complete, `348` cadence-sealed, `4` incomplete).

## 1. Scientific Rationale & Scope Limit (from Phase 34)

- Phase 34 ([REPORT.md](REPORT.md), run [53078136857](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/53078136857)) passed all preregistered checks on 100 Phase 33 schedules (`18,594 / 18,594` evaluated, `0` errors, `0 / 300` control false flags, `99 / 100` = **`99.1%`**, 95% CI `[97.4%, 100.0%]` for random late `120 d` bright `θE = 4 mas` Ellis-like events; `86 / 100` at `30 d`; `95 / 100` at `60 d`; `93 / 100` dim wing).
- **Explicit temporal scope limit:** Northern Gaia DR4 + ZTF DR has **`0 / 49` (`0.0%`)** recovery for `bright_early_120` peaking before TCB `2500` (~early 2017) because ZTF starts in 2018. Phase 35 tests **only the late-mission (2018–2020, TCB ~`2800–3500`) window** for the `θE = 4 mas`, isolated (`f_frac_16as >= 0.80`) benchmark. Covering `2014–2017` requires a separate protocol using pre-2018 ground photometry.

## 2. Exact Gap to 2,995 & Frozen Enrollment Cap

| Sample Definition | Completed Baseline (`0` flags) | Remaining to `2,995` |
| --- | ---: | ---: |
| Mixed-survey (`P30/31 ASAS-SN [115] + P32 ZTF [97] + P33 ZTF [2,548]`) | **2,760** | **235** |
| Gaia DR4 + ZTF DR subset (`P32 [97] + P33 [2,548]`) | **2,645** | **350** |

- **Proposed enrollment cap:** **`22` new eligible stars per field across the same 20 northern cones = `440` enrolled maximum** (no replacement from other fields, no extension after inspecting outcomes).
- **Projection (not a guarantee):** At Phase 33's overall completion fraction (`2,548 / 2,900 = 87.86%`), `440` newly enrolled stars project **`~387` complete stars**:
  - Projected mixed-survey total: `~3,147` (`>= 2,995`).
  - Projected Gaia + ZTF-only total: `~3,032` (`>= 2,995`).
- Actual completion may fall short if transport, cadence yield, or fit errors differ; shortfall must be reported honestly without post-hoc replacement or cap expansion.

## 3. Domain, Exclusions & Immutable Ranking

- **Domain:** Same 20 ICRS cones at Galactic `b = +14°`, `l = 41°, 43°, ..., 79°` (`radius = 0.40°`), parent rows satisfying `40° <= l <= 80°`, `13.6° <= b <= 14.4°`, `dec > +10°`, `13.5 <= phot_g_mean_mag <= 16.0`, finite `PM <= 50 mas/yr`, `has_epoch_astrometry = true`, `has_epoch_photometry = true`, `f_frac_16as >= 0.80`, `n_brighter_16as = 0`, `n_nbr_2as = 0`.
- **Historical exclusions (exact string union):** All `3,969` pre-Phase-33 IDs (`3,809` historical + `160` Phase 32 enrollees, including `5 / 120` Phase 30/31 sealed and `63 / 160` Phase 32 sealed) **plus ALL `2,900` Phase 33 enrollees** (`348` cadence-sealed + `4` incomplete + `2,548` complete) = **`6,869` excluded exact `gaia_source_id` strings** (disjointness asserted in Stage A before epoch access).
- **Proposed immutable ranking namespace:** `phase35-northern-completion-v1:{field}:{gaia_source_id}` (ascending hex SHA-256). Take the first `22` newly eligible non-excluded stars per field.
- **Metadata queries:** Separate `gaiadr4.all_source_flags` and `gaiadr4.nss_multiplicity` `IN (...)` queries (`<= 100` IDs); preserve `RUWE`, `astrometric_excess_noise`, `nss_number_of_pairs`, `nss_multiplicity_flag` as non-gating diagnostics.

## 4. Transport, Cadence, Validation Gate & Frozen Detector

- **Transport:** Reuse Phase 33's verified indexed IRSA HATS/parquet ZTF DR (`zg`/`zr`/`zi`, `BAD_CATFLAGS_MASK=32768`, single richest primary `oid` per band within `1.0"`) and batched Gaia DR4 DataLink (`EPOCH_ASTROMETRY`, `EPOCH_PHOTOMETRY`) with SHA-256 raw receipt verification and signal-blind Stage B parsing.
- **Cadence:** Unchanged `WINDOWS_99`, Gaia `6/2/2/10` (`scan diversity >= 30°`, median conservative AL sigma `<= 1 mas`), ZTF independent single-band `12/3/3/10`. All non-qualifying stars stay sealed.
- **Validation:** Lock `STAGE_A_LOCK.sha256` and `STAGE_B_LOCK.sha256` before any scoring. Either reuse the verified Phase 33 commissioning Stage C gate (if eligibility/bands unchanged) or run a fresh preregistered synthetic gate on Phase 35 signal-blind timing **plus** an independent real-sky/empirical-drift confound challenge inspired by Phase 34's `229` Stage-1 `compound_late_120` near-misses before unsealing real scores.
- **Detector:** Frozen Detector v5 (`phase30_detector.screen_joint_v5`, unchanged `03_validation/phase22/phase22_config.json`, `delta_chi2_min = 25.0`). Zero threshold tuning.

## 5. Stopping Rules, Shared-Field Dependence & Survey Pooling Policy

- **Stopping rules:**
  1. Stop immediately if **any** real-sky job passes Detector v5 (`candidate == True`), even on an incomplete star; preserve full fit and hold all remaining batches for independent follow-up/vetting (CCD/AGIS, RUWE/NSS, external photometry/astrometry).
  2. Stop once the `440` enrollment cap is exhausted (no extension, no replacement of failed/no-match/incomplete/sealed stars).
  3. Preserve all `4` incomplete Phase 33 stars and all prior seals separately; never re-open sealed stars.
- **Shared-field dependence:** Stars within the same `0.40°` cone share Gaia scan-law epochs, ZTF field scheduling, and Galactic line-of-sight systematics. Alongside the conditional IID exact one-sided 95% bound (`1 - 0.05^(1/N)`), Phase 35 **must** report per-field counts, the number of distinct fields (`20`), and a field-level cluster-adjusted sensitivity summary (noting `N_eff` can be substantially smaller than `N` if systematics correlate within cones).
- **Survey pooling policy:** Report **Gaia + ZTF DR (`P32 + P33 + P35`)** and **Gaia + ASAS-SN V3 (`P30/31`)** **separately** as primary tables; report the mixed-survey union (`2,760 + N_P35_complete`) only as a secondary heterogeneous aggregate with explicit caveats on survey depth, passband, blending aperture (`16"` crowding cut), and epoch baseline differences.

## 6. Non-Claim Statement

Reaching `2,995` completed stars with zero flags yields only a conditional zero-flag upper bound under explicit independence assumptions within the selected isolated bright northern late-mission domain. It does **not** establish a physical wormhole abundance limit, survey readiness across the full Gaia DR4 mission, or a discovery.
