# Phase 35 Part B (DRAFT) — Prospective Northern Gaia DR4 + ZTF DR Completion Search

**STATUS: NOT AUTHORISED / NOT EXECUTED.**  
Executing Part B requires **explicit separate user approval** for new catalogue/epoch acquisition, real scoring, and the revised **`540`-star enrollment cap** (`27` per field × `20` cones). Passing Part A alone never triggers Part B.

## 1. Reporting Populations & Revised Cap

Phase 33 remains closed (`2,900` enrolled, `2,548` complete, `348` cadence-sealed, `4` incomplete). Phase 32 covers **4 different cones** (`G040p14` `37`, `G060p14` `40`, `G040m14` `12`, `G060m14` `8`), including `20` completed stars at negative Galactic latitude.

| Reporting Population | Previous Complete (`0` flags) | Additional Needed for `2,995` |
| --- | ---: | ---: |
| **Primary:** same 20 cones (`Phase 33 + Phase 35`) | **2,548** | **447** |
| **Secondary:** all Gaia + ZTF (`Phase 32 + Phase 33 + Phase 35`) | **2,645** | **350** |
| **Descriptive:** all surveys including ASAS-SN (`Phase 30/31 + Phase 32 + Phase 33 + Phase 35`) | **2,760** | **235** |

- The earlier `440` cap in Phase 34's draft could reach only the secondary target (if `>= 350` completed) and yielded at most `2,988` in the primary population even at 100% completion.
- **Proposed revised cap:** **`27` new eligible stars per field × `20` fields = `540` maximum enrollments** (no inter-field replacement, no cap change after outcomes).
- **Projection (not a guarantee):** At Phase 33's `2,548 / 2,900 = 87.86%` completion fraction, `540` enrollments project `~474` new completions (`~3,022` primary, `~3,119` secondary, `~3,234` descriptive).

## 2. Frozen Design Rules (If Approved)

- **Domain & isolation:** Identical to Phase 33 (`20` cones at `b=+14°, l=41°–79°, r=0.40°`, `40°<=l<=80°, 13.6°<=b<=14.4°, dec>+10°`, `13.5<=G<=16.0`, `PM<=50 mas/yr`, both epoch flags true, `f_frac_16as>=0.80`, `n_brighter_16as=0`, `n_nbr_2as=0`).
- **Exclusions (`part_b_exclusions_summary.json`):** Exact union of **`6,869`** Gaia DR4 source IDs (`3,809` pre-P32 historical + `160` P32 enrolled + `100` P33 commissioning + `2,800` P33 expansion), SHA-256 of sorted newline-delimited IDs verified against repo records plus any later enrollments discovered since PR #31. No overlap, replacement, or reopening of sealed stars.
- **Ranking namespace:** Ascending hex SHA-256 of ASCII `phase35-northern-completion-v1:{field}:{gaia_source_id}`.
- **Metadata & transport:** Split `all_source_flags` and `nss_multiplicity` `IN (...)` queries (`<= 100` IDs); indexed IRSA HATS/parquet ZTF DR (`zg`/`zr`/`zi`, `BAD_CATFLAGS_MASK=32768`, single richest primary `oid` per band within `1.0"`); batched Gaia DR4 DataLink; SHA-256 verified raw receipts; unchanged `WINDOWS_99` (`6/2/2/10` Gaia v5, `12/3/3/10` ZTF single-band). Keep `RUWE`, `NSS`, and astrometric-excess diagnostics separate and non-gating.
- **Locking & gate applicability:** Lock cohort (`STAGE_A_LOCK.sha256`) and signal-blind cadence (`STAGE_B_LOCK.sha256`) separately. Revalidate the verified Phase 33 commissioning Stage C gate and confirm applicability to unchanged domain, bands, code, and config before unsealing; if applicability fails, hold scoring.
- **Execution & stopping rules:** Run frozen Detector v5 (`phase30_detector.screen_joint_v5`, unchanged `phase22_config.json`, `delta_chi2_min=25.0`) once in batches of `<= 100` IDs. **Pause further dispatch immediately on the first passing real job** (including on an incomplete source); preserve all fits and outstanding jobs, report one unexplained candidate for independent CCD/transit, lens/variability, nearby-source, and external follow-up vetting. Do not claim a detection.
- **Sensitivity benchmark & coverage reporting:** Freeze `tE = 120 d`, `TCB 3050–3500` (~May 2018–August 2019) as the sensitivity benchmark; report actual qualifying coverage separately (a fully scored star does not imply uniform sensitivity at every peak time).
- **Reporting & caveats:** Count unique stars only after all locked jobs evaluate; report exclusions, sealed, incomplete, and complete separately for Phase 35 alone and each population above, with per-field counts. For zero flags, label `1 - 0.05^(1/N)` strictly as the one-sided 95% bound on the selected-star flag probability under independent, equal-probability trials, paired with an explicit shared-field dependence sensitivity analysis (noting an all-zero bootstrap cannot estimate that dependence). No physical wormhole abundance or survey-readiness claim.
