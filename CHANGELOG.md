## v0.34.0 — 2026-12-31 (Phase 33 closure: 2,900 Enrolled, 2,548 Fully Scored, 0/2,760 Combined, Survey-Ready NO)

- Repaired Phase 33 commissioning acquisition by replacing routine per-object ZTF CGI calls with indexed IRSA HATS/parquet and bounded exact-object recovery; Gaia DR4 AL/G epochs use batched DataLink. The original CGI path returned only 48/100 clean ZTF receipts with 51 transport errors, and a separate shell heredoc error stopped a retry before acquisition. Thresholds and cadence rules were unchanged.
- Scaled the frozen northern b=+14°, l=40°–80°, dec>+10° cohort to the 2,900 enrollment cap across 20 cones. Final Gaia receipts: AL 2,899/2,900, G 2,895/2,900, both 2,894/2,900. ZTF clean exact-object receipts: 2,860/2,900, with 40 no-match and 0 transport errors in successful bulk acquisition.
- Locked 23,295 unique joint-rich windows and 47,466 window-band jobs (zg 22,540; zr 21,718; zi 3,208). Of 2,552 cadence-qualified stars, 2,548 completed scoring, 348 were cadence-sealed, and 4 were incomplete due to window-fit errors.
- Blind Stage C passed before real scoring: 117/144 non-ideal Ellis-like injections found, 27 missed; 0/112 negative-control false alarms; 4/4 ideal controls found; 0/260 errors. The frozen thresholds were not changed.
- Real search: 0/2,548 fully scored Phase 33 stars; combined with the Phase 30/31/32 baseline, 0/2,760. No candidate or discovery claim. Survey-ready: NO. The frozen cap is exhausted and actual completed N is 235 below the 2,995 target.
- Kept Phase 32 sealed 63/160 and Phase 30/31 sealed 5/120 sealed. RUWE, NSS multiplicity, and astrometric-excess diagnostics remain distinct and non-gating; all_source_flags and nss_multiplicity queries remain split.
- Added the final report, handover, updated summary figure and README, and release packaging for all 30 successful run artifact pairs with GitHub API non-empty asset verification.

# Changelog

## v0.33.0 — 2026-12-31 (Phase 33: Northern Bulk ZTF DR + Gaia DR4 Scaling — 1,023 Phase 33 Stars Scored, 0/1,235 Combined, Survey-Ready NO)

- Diagnosed commissioning under-yield: direct per-object ZTF CGI had 51/100 transport errors and no qualifying zi windows; a separate workflow heredoc error stopped one retry before transport. Replaced normal acquisition with indexed IRSA HATS/parquet and bounded exact-object recovery, and kept Gaia AL/G epoch acquisition batched. No thresholds changed.
- Blind Stage C passed before real scoring: **117/144** non-ideal Ellis-like injections found, **27 missed**, **0/112** negative-control false alarms, **4/4** ideal Ellis controls, **0/260** errors.
- Totals: **1,160 enrolled**, Gaia **1,160/1,160**, ZTF **1,153/1,160** clean (7 no-match, 0 HTTP errors), **9,480 joint-rich windows**, **18,942 band-window jobs**, **1,023/1,160 fully scored**, **137 sealed**.
- Real search: **2,235/2,235** full-curve and **18,942/18,942** window jobs complete, 0 errors, 0 flags, **0/1,023** Phase 33 candidates; combined with baseline **0/1,235**. No candidate or discovery claim.
- Kept P32 63/160 and P30/31 5/120 sealed; RUWE/NSS/astrometric-excess diagnostics remain separate and non-gating; all_source_flags/nss_multiplicity queries remain split.
- The frozen cap plus 137 sealed limits combined complete N to 2,975, below 2,995. Added report, handover, summary SVG, restored the readable README, and extended release packaging for all 12 successful run artifact pairs.

## v0.32.0 — 2026-12-30 (Phase 32: Public ZTF DR `zg`/`zr`/`zi` + Gaia DR4 `ruwe`/`nss_multiplicity` Scaling & Release-Asset Fix — `97/160` New Stars, `212` Combined, `0/212` Explicit Null, 95% UB `1.40%`, Survey-Ready `NO`)

- **Release-asset blocker fixed (`.github/workflows/release-assets.yml`):** Diagnosed `uploads.github.com` `HTTP 401: Bad credentials` (while `api.github.com` returned `HTTP 200` with `admin/push` permissions), and added a checksum-verifying GitHub Actions release uploader using native `GITHUB_TOKEN` (`permissions: contents: write`) to populate both `v0.31.0` and `v0.32.0`.
- **Preregistration (`7cf4c32`, `03_validation/phase32/PROTOCOL.md`):** Locked 4 northern/equatorial `|b| = 14°` cones (`G040p14`, `G040m14`, `G060p14`, `G060m14`), `G ∈ [13.5, 16.0]`, `f_frac_16as ≥ 0.80`, `n_brighter_16as = 0`, `n_nbr_2as = 0`, `WINDOWS_99`, single richest primary `oid` per band, shared `phase32_common.resolve_receipt_path`, and `ruwe` + `nss_multiplicity` metadata collection.
- **Stage A/B (`phase32_stage_a.py`, `phase32_stage_b.py`):** Split `all_source_flags` & `nss_multiplicity` into indexed `IN (...)` UWS queries (avoiding ESA TAP 60 s double-join timeouts). Enrolled `160/160` disjoint stars (`3,809` historical exclusions; `7` `RUWE > 1.4`, `11` `nss_multiplicity`), achieved `160/160` Gaia DR4 `OK` + `157/160` ZTF DR `OK` (`0` HTTP errors, zero daily cap) → **`621` unique joint-rich windows, `1,375` window-bands (`563 zg + 609 zr + 203 zi`), `97/160` (`60.62%`) newly unlocked stars (`G060p14: 40/40 = 100%`, `G040p14: 37/40 = 92.5%`), `233` full-band curves**. `13/13` outputs byte-identical offline.
- **Stage C (`phase32_sim_gate.py`, `SIM_LOCK.sha256`):** `176` hash-locked trials (`4 zg + 4 zr` witnesses + `1` ideal control): **PASS** (`0/176` errors, `0/76` FP, `31/32 = 96.9%` bright `θ4,10` [`zg: 16/16`, `zr: 15/16`], `15/16 = 93.8%` `θ4`, `14/16 = 87.5%` isolated `f16 ≥ 0.80`, `14/16 = 87.5%` dim wing [`zr: 8/8`], `4/4` ideal control; `alt_single_nonagis_glitch` median `Δχ²_AL: 4,544.596 → 5.334`).
- **Stage D (`phase32_real_search.py`):** One-shot frozen Detector v5: **EXPLICIT NULL — `0/97` Phase 32 stars (`0/233` curves, `0/1,375` window-bands, `0` errors); exact one-sided 95% IID UB `3.04%` P32 alone, `1.40%` combined (`P31 ASAS-SN V3 [115] + P32 ZTF DR [97] = 212`, `0/212`)**. Suppressed `4/56` diagnostic curves `>10×` (`G040p14 4484974072196305792`: `1,528.96 → 13.99` [`109.3×`], `Δχ²_AL: 1,003.67 → 0.313` [`3,207×`]). `RUWE`/`nss_multiplicity`/`phase31_binary_diag.py` proved complementary (`1` both, `5` `P31`-only, `3` `RUWE`-only, `4` NSS). `Survey-ready: NO`, `Detection claim: FALSE`.
- **Verification & archive:** `ruff check` clean, `8/8` Phase 32 (`49/49` total) tests PASS, `13/13` Stage A/B outputs byte-identical offline, `.github/workflows/phase32-checks.yml`, checksummed `archives/v0.32.0/`.

## v0.31.0 — 2026-12-30 (Phase 31: Zero-Download Full-Mission `2015–2019` `WINDOWS_99` Bright Isolated `|b|=14°` Search & Binary Diagnostic — `115/120` Stars, Real Search `0/115` / `0/718` Explicit Null, 95% UB `2.57%`, Survey-Ready `NO`)

- **Preregistration (`0ee9ac6`, `03_validation/phase31/PROTOCOL.md`):** Locked regular `50 d` full-mission grid `WINDOWS_99` (`t0 ∈ [1900, 3500]`, `tE ∈ {30, 60, 120} d`, `11,880` source-windows), separate `V`/`g` emission (never dropping `g`), `8`-witness `V+g` Stage C validation, and non-gating astrometric-excess binary diagnostic before unsealing any of the `87/120` sealed Phase 30 stars. Zero new network requests (`archives/v0.30.0/` reused).
- **Stage B (`phase31_stage_b.py`, `STAGE_B_LOCK.sha256`):** **`688` unique joint-rich windows** (`602` at `tE=120`, `86` at `tE=60`, `0` at `tE=30`), **`718` `(source_id, band, t0, tE)` window-bands (`334 V + 384 g`, `30` both-band)**, unlocking **`82/87` newly unsealed stars → `115/120` (`95.8%`) unique bright isolated stars (`180` full-band curves: `114 V + 66 g`, `147` new pairs; `5/120` remain sealed)**. `7/7` outputs byte-identical offline.
- **Stage C (`phase31_sim_gate.py`, `SIM_LOCK.sha256`):** `176` hash-locked trials across `4 V + 4 g` distinct real-timing witnesses (`7/8` newly unlocked, `t0 ∈ {2000–3250}`) + `1` ideal control: **PASS** (`0/176` errors, `0/76` FP, `40/64` bright all, `27/32 = 84.4%` `θ4,10` [`V: 13/16`, `g: 14/16`], `12/16 = 75.0%` `θ4`, `13/16 = 81.25%` isolated `f16 ≥ 0.80`, `9/16 = 56.25%` physical `sim_ellis_dim_wing`, `4/4` ideal control; `alt_single_nonagis_glitch` `0/8` FP, med `Δχ²_AL: 4,005.388 → 4.004`).
- **Stage D (`phase31_real_search.py`, `phase31_binary_diag.py`):** Fixed retry-receipt resolution (`resolve_receipt_path` / `score_curve_task_p31`) so `G350m14 6720406766257920640` reads valid `_gaia_g_r1.response` instead of transient HTTP `503` base file (with regression test). One-shot frozen Detector v5: **EXPLICIT NULL — `0/115` total unique stars (`0/82` new), `0/180` full-band curves (`0` err), `0/718` locked window-bands (`0` err); exact one-sided 95% IID UB `2.57%` combined (`3.59%` new alone).** Eliminated a third real-sky `0x210` (`528`) transit (`G350m14 6720209816237827712`, `38751132496437386`: `null χ²_AL: 890.36 → 14.52`, `Δχ²_AL: 310.92 → 0.89`). Secondary binary-excess diagnostic flagged `6/180` curves (`3/115` stars). Legacy v4 replay: `0/57` candidates. `33/33` P30 curve replay exact candidate agreement (`max |Δ(null χ²_AL)| = 0.0`). `Survey-ready: NO`, `Detection claim: FALSE`.
- **Verification & archive:** `8/8` Phase 31 unit tests PASS, `7/7` Stage B outputs byte-identical offline, `.github/workflows/phase31-checks.yml`, checksummed `archives/v0.31.0/`.

## v0.30.0 — 2026-12-29 (Phase 30: Bright Isolated `|b|=14°` ASAS-SN V3 + Gaia DR4 Search & Detector v5 — `33/120` Isolated Stars, Real Search `0/33` / `0/37` Explicit Null, 95% UB `8.68%`, Survey-Ready `NO`)

- **Preregistration (`89ff78f`, `03_validation/phase30/PROTOCOL.md`):** Locked 4 fixed symmetric intermediate-latitude southern fields (`G010p14`, `G010m14`, `G350p14`, `G350m14`), `12.0 ≤ G ≤ 15.0`, `f_frac_16as ≥ 0.80`, `n_brighter_16as = 0`, exact `WINDOWS_14` grid, and Detector v5 before querying any Phase 30 catalog or epoch data.
- **Stage 0 (`phase30_audit_s0.py`, `stage0_audit.json`):** Flag-only census across all `75` Phase 28 witnesses confirmed GDR4 NSS `ccd_proc_flags ∈ {0, 8192}` + `n_ccd ≥ 2` equals `not (cf & 0x270)` (`4,466/4,529 = 98.61%` retained; zero `used_by_agis_al` cut). Replay of Phase 29's `3` unsealed stars eliminated `117411436704600158` (`b310 4065901468740408448` `Δχ²_AL: 123.09 → 0.013 V`, `123.00 → 1.185 g`).
- **Stage A/B (`phase30_stage_a.py`, `phase30_stage_b.py`):** Enrolled `120/120` bright isolated stars (`median G = 14.232`, `median f_frac_16as = 0.94651`, `3,689` historical exclusions). Achieved **`120/120` Gaia DR4 `OK` (`6,932` v5 vs `6,972` v4 transits; `48` dropped)** and **`120/120` ASAS-SN V3 `UNIQUE_DR4_MATCH`/`lc=OK` (`0` HTTP `429`s, `0` unknowns)** → **`37/1,680` `WINDOWS_14` joint-rich across `33/120` strictly isolated stars (`32 V + 5 g`; `11×` vs P29 `N=3`)**. Diagnostic full-DR4 scan showed `50–55` stars peak at `t0 = 2500 / 3200 / 3300` outside `WINDOWS_14` (ready for zero-download Phase 31).
- **Stage C (`phase30_sim_gate.py`, `SIM_LOCK.sha256`):** `176` hash-locked trials (Detector v5): **PASSED all gates** (`0/176` errors, `0/76` FP, `28/32 = 87.5%` bright `θ4,10`, `14/16 = 87.5%` `θ4`, `14/16 = 87.5%` isolated `f16 ≥ 0.80`, `12/16 = 75.0%` physical `sim_ellis_dim_wing`, `4/4` ideal control; `alt_single_nonagis_glitch` `0/8` FP, med `Δχ²_AL: 4,258.3 → 3.035`).
- **Stage D (`phase30_real_search.py`):** One-shot frozen Detector v5 on `33` isolated stars (`87/120` sealed): **EXPLICIT NULL — `0/33` stars, `0/33` full-band curves, `0/37` locked windows, `0` errors; exact one-sided 95% IID UB `8.68%`**. Cut real-sky `G010m14 6763740301906691200` `null χ²_AL` `45×` (`311.55 → 6.92`). `Survey-ready: NO`, `Detection claim: FALSE`.
- **Verification & archive:** `7/7` Phase 30 tests PASS, `12/12` Stage A/B outputs byte-identical offline, `.github/workflows/phase30-checks.yml`, checksummed `archives/v0.30.0/`.

## v0.29.0 — 2026-12-29 (Phase 29: ASAS-SN Sky Patrol V3 + Gaia DR4 Overlap, P28 Gate Audit & One-Shot Search — `61/1,050` Joint-Rich, Real Search `0/3` / `0/14` Explicit Null, Survey-Ready `NO`)

- **Stage 0 audit (`02_code/phase29_audit_p28.py`, `p28_gate_audit.json`):** Confirmed Phase 28 `0/1,050` is `GENUINE_SURVEY_CADENCE_ANTIPHASE_NOT_PIPELINE_BUG` (raw Gaia DR4 genuinely has only `5` distinct days in `t0=2000, tE=120`; `0/84,564` VVVX windows reach `12` nights at `t0≥2300`, max `11`). Clarified `sim_ellis_dim` (`1-(m-1)` mirror vs physical `4.2203%` Ellis demagnification wing at `u=1.671`). Found and fixed an inherited double-`JD_GAIA_EPOCH` bug in `earth_parallax_en` calls (`phase28_sim_check.py`: `RMS 0.1862 → 0.00170`, `r=0.999994`) with regression test `test_earth_parallax_matches_gaia_dr4_al`. Reconciled repo SemVer series (`v0.28.0 → v0.29.0`).
- **Stage A (`phase29_stage_a.py`, `STAGE_A_LOCK.sha256`):** Locked exact `75 × 14 = 1,050` 2017–2019 Gaia-peak windows across Phase 28's unexamined stars and completed Gaia DR4 `24″` neighbor crowding audit (`median f_frac_16as = 0.0688`; `5/75` stars `≥0.50`, `1/75` `≥0.80`).
- **Stage B (`phase29_stage_b.py`, `STAGE_B_LOCK.sha256`, flux-blind allowlist):** Pinned ASAS-SN Sky Patrol V3 (`release 85548276addd484b`, `serve_id 59a069d24cd114b7`, Q5 mask `0x617`). Resolved `15/75` `UNIQUE_DR4_MATCH` (`15/15` `lc=OK`, `0` HTTP unknowns after polite `_r1` retries of `6` transient `429`s) and `60/75` genuine `NO_MATCH_404`. Unchanged `12/3/3/10` + `6/2/2/10` rules yielded **`61/1,050` (`5.81%`, `12/75` stars; `58 V + 3 g`) joint-rich windows** and **`14/1,050` (`3` stars)** at `f_frac_16as ≥ 0.50`.
- **Stage C (`phase29_sim_gate.py`, `SIM_LOCK.sha256`):** `128` hash-locked synthetic trials (fixed parallax, zero real fluxes/centroids read) scored with frozen Detector v4: **PASSED all gates** (`0/128` errors, `0/52` FP, `16/24` `sim_ellis_bright θ4,10`, `6/12` `θ4`, `4/4` `sim_ellis_crowded f16≥0.50`, `3/12` physical `sim_ellis_dim_wing`, `4/4` `sanity_ideal_ellis`).
- **Stage D (`phase29_real_search.py`):** One-shot frozen Detector v4 search on `3` crowding-qualified stars (`72/75` remain sealed): **EXPLICIT NULL — `0/3` stars, `0/5` full-band curves, `0/14` locked windows, `0` errors**. Top residual (`b310 4065901468740408448`, `Δχ²_pt=+64.9..+71.3`) traced to 1 non-AGIS Gaia transit (`117411436704600158`, `ccd_proc_flags=512`), independently flat in ASAS-SN `g` 47 min later (`1.0195 ± 0.0250`). `Survey-ready: NO`, `Detection claim: FALSE`.
- **Verification & archive:** `6/6` Phase 29 tests, `9/9` Stage A/B files byte-identical offline, Phase 10–28 regression tests PASS, `.github/workflows/phase29-checks.yml`, `archives/v0.29.0/`.

## v0.28.0 — 2026-12-29 (Phase 28 Astra Steps & Phase 22 Discrepancy Resolution — Real Search `NOT RUN`, Survey-Ready `NO`)

- **Phase 22 discrepancy resolution (`03_validation/phase22/DISCREPANCY_RESOLUTION.md`):** Isolated all `124/1,517` lock hash mismatches to the `124` re-ingested v0.18.0 `derived_ogle/*.csv` files; re-ingesting both witnesses matched `CANONICAL_LOCK.sha256` bit-for-bit and reproduced canonical local LOVO outputs to 15+ digits (`6.295443912434699`, `9.397814385526232`). Both runs give `0/891` explicit nulls, `Survey-ready: NO`, `V4 real-sky: NOT_RUN`. Official conservative hosted CI result `24/96` retained.
- **Stage A (`967478f`):** Reconciled `5,934` VIRAC2 `Ks` observations for `b310`/`b295`/`b296` against Phase 27 (`max_mjd_diff=0.0`); excluded `3,614` Gaia + `61` VIRAC2 historical IDs; enrolled `75` disjoint unexamined 1-to-1 sources (`25`/tile; `737` reserve) from `2,682` Gaia DR4 (`G 12–18`) and `33,223` VIRAC2 filtered parents.
- **Stage B (`450666a`, `mag` excluded from SQL):** `75/75` OK, `1,022/1,050` (`97.3%`) IR-rich (`b310=337/350` max `45`n, `b295=345/350` max `44`n, `b296=340/350` max `41`n).
- **Stage C (`c4387df`, timing/error/scan/flags only):** `75/75` Gaia DR4 OK (`0` unknown), **`0/1,050` Gaia-rich** (max `5/6` days) → **`0/1,050` joint-rich**. All-DR4 diagnostic (`21,150` windows): `877` Gaia-rich (2017 peak) vs `1,022` IR-rich (2015 peak) → **`0/21,150` joint-rich**.
- **Info-limit simulation (`90` hash-locked synthetic trials, `0` errors, zero real fluxes/centroids read):** `locked_2000_120`: `14/24` `sim_ellis_bright` (`θ4=6/6`, `θ10=5/6`), `0/24` `sim_ellis_dim` (inverted dip), `0/24` FP across nulls/point/smooth/compound; `expl_gaia_peak_2760_120`: `4/6` bright, `0/6` dim, `0/6` FP. Real-data search `NOT RUN`. Survivors `N/A`.
- **Verification & release:** `5/5` unit tests PASS, `18/18` Stage A/B/C files byte-identical offline, `v0.28.0` release assets checksummed.

## Unreleased — Phase 27 (observing-footprint-first)

- Preregistered complete VIRAC2 Ks tile/night schedule grid, fixed independent-night rule. ESO aggregate parser failed; equivalent exact catid/MJD transport locked before timestamp results. All 174,340 observation IDs reconciled, 348/348 complete tiles, 25,160 tile-nights, 84,564 windows.
- 8/348 tiles, 108/84,564 tile-windows potentially qualify; all duration subsets reported. Three fixed nominated tiles b310/b295/b296 and 42 windows for future individual-source geometry and Gaia/IR verification. No real signal or new simulation run, survey-ready NO.
- All 26 raw receipts (22 successful, 4 failed parser attempts), full tile/night/window tables, hash manifest, figure, tests and offline reconstruction. No detector tuning. Phase 28 handoff for genuine source-level opportunity.

## Unreleased — Phase 26 (independent archive-first cadence)

- Preregistered before new metadata; 12,022 eligible VIRAC2 parent, 50 ranked, 27 provisional new Gaia matches, 20 fixed IR witnesses and 7 metadata-only reserves.
- 20/20 public light curves retrieved; 9,570 usable measurements, only 77–78 distinct nights/source. 0/20 independent-rich sources; 0/480 information-rich windows. No identity/AL/G requests after empty lock. No real signal scoring, new sensitivity or detection.
- Archive all 22 raw byte receipts, complete source/window/time ledgers, plot, parser correction note, tests, SHA256 manifest and offline exact recreation. Next: archive footprint and overlap time windows first. Survey-ready NO.

## Unreleased — Phase 25 (prospective cadence witness)

- Recovered the fixed Gaia DR4 parent metadata via UWS and explicit flag reconciliation: 4,009 parents, 3,998 both-flag-positive, 11 confirmed absent flag records, 100 new source IDs with zero known historical overlap; committed enrollment before epoch access.
- Real-sky observation-quality pilot only: 19/20 Gaia retrievals complete, 7/20 Gaia-rich sources, 13/456 evaluable Gaia-rich windows all tE=120 d, 0 verified jointly-rich windows. One incomplete retrieval; 80 source reserves remain untouched. No new detector fit, simulated sensitivity, or detection.
- 160 byte-verified raw receipts (90 metadata, 70 cadence), metadata/epoch arrays, per-window and source tables, figures, logs and offline recreation. Next: independent archive-first coverage; survey-ready NO.

## Unreleased — Phase 24 (independent real-sky follow-up)

- Committed fixed-queue protocol and VIRAC2 addendum before target observations; queried all 20 historical rejects, no new detector scoring or tuning.
- Two published binary-lens explanations use independent Spitzer photometry; retrieved three alternate public reductions for OGLE-2015-BLG-0196 (66 epochs per reduction, not independent replicates).
- Independent ZTF/VIRAC2 photometric coverage eligibility 0/20; eight unique positional VIRAC2 sources with returned epoch arrays. Two prospective Gaia metadata queries HTTP 503; no new cohort.
- Archived 96 HTTP receipts/raw bytes, per-source/band results, literature search receipts, figures, logs, SHA256 manifest, offline exact recreation, tests and next-phase handover. Survey-ready NO, no detection. Unreleased pending stacked PR review.

## Unreleased — Phase 23 (exploratory discovery-first)

- Canonical simulated high-information recovery 36/100 versus 8/284 other trials; 20 fixed historical real rejected sources for follow-up, not candidates. Archived information map and all 20 epoch reconstructions. Both Phase 23 CI checks passed.

## v0.22.0 — Detector v4 (archive v0.22.0; discrepancies RESOLVED, merged)

**Survey-ready: NO.** No wormhole detection claimed.

[Preregistration](03_validation/phase22/PREREGISTRATION.md) · [Complete checksummed archive](archives/v0.22.0/) · [Report](archives/v0.22.0/Phase22_REPORT.md)

Positive trials are simulated; the original 64 are a historical replay. OCVS is reused real-sky variable control; all other explicit nulls are simulated on survey cadences.

| Subset | Flags / trials | Rate | Errors |
|---|---:|---:|---:|
| explicit_null_adversarial | 0/384 | 0.00% | 0 |
| explicit_null_canonical | 0/96 | 0.00% | 0 |
| explicit_null_compound | 0/96 | 0.00% | 0 |
| explicit_null_ocvs | 0/219 | 0.00% | 0 |
| explicit_null_pure | 0/96 | 0.00% | 0 |
| fresh_benchmark | 24/96 | 25.00% | 0 |
| fresh_sensitivity_grid | 13/192 | 6.77% | 0 |
| fresh_signal_in_overlap | 5/96 | 5.21% | 0 |
| orig_p19_benchmark_64 | 25/64 | 39.06% | 0 |
| fresh_benchmark_theta4 | 5/48 | 10.42% | 0 |
| fresh_benchmark_theta10 | 19/48 | 39.58% | 0 |
| original_theta4 | 5/32 | 15.62% | 0 |
| original_theta10 | 20/32 | 62.50% | 0 |
| explicit_null_all | 0/891 | 0.00% | 0 |

Real sky: {"status": "NOT_RUN", "reason": "prospective gate did not pass", "primary_n": null, "extended_n": null, "detection_claim": false}

Gate outcomes: {"complete": true, "error_free": true, "null_zero": true, "original_floor": true, "fresh_benchmark": false, "theta4": false, "overlap": false, "grid": true, "all_arrays": true}

Historical audit and frozen protocol are unchanged. No tuning on real outcomes. Confidence intervals in archive are IID descriptive; finite and clustered controls do not prove zero false-alarm probability.

## v0.21.0 — 2026-12-29 (Phase 21: Detector v3, Dimming-Aware Gate & Locked Validation — Gate `PASS` 7/7, Survey-Ready `NO`, Real Search `0/613` & `0/884`)

- **v0.20.0 release asset check:** Attempted attaching `archives/v0.20.0/SHA256SUMS_v0.20.0.txt` to release `v0.20.0`; failed with `HTTP 401: Bad credentials` on `uploads.github.com` (remote proxy token limitation). Moved on per plan; all 36 `v0.20.0` files remain intact under `archives/v0.20.0/`.
- **Phase 20 blind-miss audit (`02_code/phase21_audit.py`, `03_validation/phase21/audit/`):** Audited all `448` Phase 20 blind Ellis **simulated** injections (`378` misses), `795` explicit nulls, and `613` **real-sky** `BWSB G <= 18.0` diagnostics. Dominant `fresh_benchmark` misses (`62`): `al_snr_agis_excess_noise` (`17`), `al_snr_intrinsic_small_thetaE_or_u0` (`11`), `cv_model_or_fold_instability` (`9`), `cv_marginal_al_snr` (`5`), `residual_gof` (`5`), `lovo_*` (`5`), `al_noise_fluctuation_down` (`3`), `al_joint_param_or_chirality_loss` (`2`). In `fresh_signal_in_overlap` (`2/96`), **43/44** `failed_ground_brightening` misses already passed `dchi2_ground_null >= 16` & `dchi2_phot_null >= 50` (rejected by `peak_ratio_ground < 1.010` on dimming-dominated Ellis curves; min flux `0.9578` = 4.22% dimming at `u = 1.671`). Real-sky `DEV` covariance audit (`N=76`, `e_agis > 0`) confirmed diagonal `hypot(formal, 0.15, e_agis)` (`med red_chi2_AL = 1.174`) outperforms block-GLS (`1.330`) and raw errors (`2.166`); `agis_source_excess_noise` retained.
- **Pre-registration (`2033441`) & blind lock (`54a69e9`, `LOCK.sha256`):** Froze Detector v3 (`phase21_models.py`, `phase21_detector.py`, `phase21_runner.py`, `phase21_tests.py` `6/6` OK wired into CI) with **zero significance-threshold loosening** before locking `1,243` trials (`48` completely untouched `BLIND` sources disjoint from P19 & P20, `219` real `BLIND` OCVS, `64` verbatim P19 `.npz`). Targeted fixes: symmetric photometric excursion gate (`abs_excursion`), trough-aware wing core (`core_or_trough`), 10×7 dimming-capable template bank (`tE ∈ [5, 1500] d`, `|u0| ∈ [0.08, 2.30]`), 8-angle vectorized `phi` scan breaking `ReLU` `thetaE = 0` dead gradient, dual-chirality seeding, post-convergence `thetaE = 0` recovery (`allow_sign_flip_recovery = False` on `*_opp` CV fits), and hardened zero-leakage CV (`cv_n_grid_seeds = 4`, `cv_max_nfev = 100`).
- **Locked blind validation (`1,243/1,243`, `0` errors, `1,243/1,243` `.npz` reconstructed `max_abs_err = 0.0`, `103` CV tables verified; validation gate `PASS` 7/7):**
  - `orig_p19_benchmark_64` [SIMULATED]: **`25/64` (`39.06%`, 95% CI `[27.10%, 52.07%]`)** — `θE=10 mas`: `20/32 (62.50%)`, `θE=4 mas`: `5/32 (15.62%)`. Exact tie vs P20 (`25/64`: `both_hit=25, gained=0, lost=0`), vs P19 `8/64 (12.50%)`.
  - `fresh_benchmark` [SIMULATED, 48 untouched BLIND cadences]: **`30/96` (`31.25%`, 95% CI `[22.18%, 41.52%]`)** — `θE=10 mas`: `26/48 (54.17%)`, `θE=4 mas`: `4/48 (8.33%)`. vs P20 `34/96 (35.42%)` (honest non-improvement, overlapping 95% CIs).
  - `fresh_sensitivity_grid` [SIMULATED]: **`7/192` (`3.65%`, 95% CI `[1.48%, 7.37%]`)** vs P20 `9/192 (4.69%)`, P19 `10/384 (2.60%)`.
  - `fresh_signal_in_overlap` [SIMULATED, Galactic prior]: **`2/96` (`2.08%`, 95% CI `[0.25%, 7.32%]`)** vs P20 `2/96 (2.08%)`, P19 `6/180 (3.33%)`.
  - `explicit_null_all` (`N=795`): **`0/795` (`0.000%`, 95% UB IID `0.376%`, source-cluster `1.116%`)** — `0/219` real-sky OCVS, `0/96` canonical point, `0/384` adversarial, `0/96` pure null.
- **Gate-shift post-mortem:** Symmetric excursion cut dropped `failed_ground_brightening` from `44/96 -> 2/96` (`fresh_signal_in_overlap`) and `43/192 -> 3/192` (`fresh_sensitivity_grid`) with `0/795` null FPs, yet newly-cleared dimming events immediately hit **`failed_al_wobble`** (`28 -> 48` overlap, `77 -> 117` grid, `42/96` fresh bench) or **`failed_gaia_excursion`** (`7 -> 30` overlap), proving Gaia DR4 astrometric SNR under `agis_source_excess_noise` and sparse Gaia G photometry are the hard ceiling.
- **Real-sky search (`884/884` scored once, `0` errors) [REAL-SKY]:** **`0/613` primary `BWSB (G <= 18.0)`** (95% UB IID `0.488%`), **`0/884` extended `BWSB (G <= 18.5)`** (95% UB IID `0.338%`), **`0/10` `p19_top10_nearmiss`**. Funnel (G1–G10) reported in `phase21_discovery_funnel.csv` (`G1: 613/884 -> G2: 504/701 -> G3: 63/95 -> G4: 9/11 -> G5: 7/9 -> G6: 6/8 -> G7: 1/2 -> G8: 0/0 -> G9: 0/0 -> G10: 0/0`). No Ellis wormhole detection is claimed.
- **Pre-registered go/no-go verdict:** **Survey-ready = NO** (`fresh_benchmark` `31.25%` < `50%`, `θE=4 mas` `8.33%` < `30%`, `fresh_signal_in_overlap` `2.08%` < `10%`; null ceilings all pass at `0/795`). Next step: epoch/CCD-level Gaia DR4 astrometry jointly modeled with lensing (avoiding self-inflated 5-parameter `agis_source_excess_noise`) plus *Roman*/*Rubin*/MOA-II epoch data.
- **Archive (`archives/v0.21.0/`):** 33 files (`74.68 MB`), 100% SHA-256 verified (`SHA256SUMS_v0.21.0.txt`).

## v0.20.0 — 2026-12-29 (Phase 20: Blind-Miss Audit, Pre-Registered Detector v2 & Re-Validation — Gate `PASS` 7/7, Real Search Explicit Null)

- **Repository verification vs. context (`v0.19.0`):** confirmed explicit null `0/613` (`0/884` at `G<=18.5`), blind `sensitivity_benchmark` `8/64` (`12.50%`), MOA-II `UNAVAILABLE_EXTERNAL_ENDPOINTS`, and Rubin `0` microlensing matches (`1` Cepheid control ~6 yr post-Gaia DR4). Documented discrepancies: `v0.19.0` has **0 retained candidates** (25 `near_miss` rows in `bwsb_g18`, 41 in `bwsb_g185`, not 10 retained SNR 3–5 candidates), **no `1e6` cap on `red_chi2`** (`any_red_chi2_capped_1e6 = 0`; the binding cap was uncalibrated `abs_red_chi2 <= 2.5`), and GitHub Release `v0.19.0` had `assets: []` (archives live under `archives/v0.19.0/`).
- **Task 1 — Per-injection audit of the 56 blind misses (`02_code/phase20_audit.py`, `03_validation/phase20/audit/`):** `red_chi2_noise_model` **29/56 (51.8%)** (`phase19_ephem.py` saved Gaia DR4 `agis_source_excess_noise` — nonzero on `76.7%` of `BWSB`, median `0.226 mas` — but discarded it from transit `sigma`, giving `Spearman r(oracle_red_chi2_AL, agis_excess_noise) = 0.78`; `39/64` fitted and `39/64` oracle fits exceeded `2.5`), `snr_amplitude` **14/56 (25.0%)**, `sampling_cadence` **6/56 (10.7%)**, `colour_achromaticity` **4/56 (7.1%)**, `thresholding_cv_veto` **3/56 (5.4%)**, `fit_failure_optimizer` **0/56** on benchmark (**108/744 = 14.5%** across wider Ellis suites).
- **Task 2 — Pre-registered Detector v2 (commit `e7ab7eb7b8ee5b92bc8fabb47da49893f8c15d4e`, frozen strictly before blind lock/scoring):** added `phase20_models.py`, `phase20_detector.py`, `phase20_runner.py`, `phase20_batch_val.py`, `phase20_followup.py`, `phase20_verify_and_report.py`, `phase20_pack.py`, and `phase20_tests.py` (`6/6` OK; wired into `.github/workflows/smoke-tests.yml`). Upgrades: `agis_source_excess_noise` in quadrature on Gaia AL (`use_gaia_al_mad=false`), peak-immune lower-tail quantile Gaia `G` scale `(q35-q10)/0.89623`, 90%-trimmed global & in-event GoF (`<= 2.5`) with uncapped `raw_red_chi2_*` logging, 9×6 log-spaced `(tE, u0)` exact linear matched-filter template bank + 32× faster `CubicSpline` `ellis_fast` (`<1e-9` err; exact `lens.ellis` on `detail=True`), `dchi2_AL_null >= 9.0` (3σ), `wing_mode='joint_all'`, `noncontra_scope='survey'` (`-4.0`), equal-freedom `ellis_trend vs point_trend`, FWER `delta_chi2_min = 25.0` (`alpha=0.01`), 1-sided `chi2_1` Bonferroni/BH FDR columns, and zero-leakage 5-fold bimodal conditional AL CV.
- **Task 3 — Hash-locked blind validation (`LOCK.sha256`, `1,243/1,243` trials, `0` errors, `1,243/1,243` `.npz` reconstructed `max_abs_err = 0.0`, `113` CV tables verified; Gate `PASS` 7/7):**
  - `orig_p19_benchmark_64` (verbatim P19 `.npz`): **`25/64` (`39.06%`, 95% CI `[27.10%, 52.07%]`)** vs P19 `8/64` (`12.50%`) — paired: `both_hit=6`, `gained=19`, `lost=2`, `both_miss=37`; `θE=10 mas`: `20/32 (62.5%)`, `θE=4 mas`: `5/32 (15.6%)`.
  - `fresh_benchmark` (48 untouched `BLIND` sources): **`34/96` (`35.42%`, 95% CI `[25.92%, 45.84%]`)** (`θE=10 mas`: `26/48 = 54.2%`, `θE=4 mas`: `8/48 = 16.7%`).
  - `fresh_sensitivity_grid`: **`9/192` (`4.69%`, 95% CI `[2.17%, 8.71%]`)** vs P19 `10/384` (`2.60%`).
  - `fresh_signal_in_overlap` (Galactic prior): **`2/96` (`2.08%`, 95% CI `[0.25%, 7.32%]`)** vs P19 `6/180` (`3.33%`) — honest non-improvement in point estimate (overlapping 95% CIs).
  - `explicit_null_all` (`N=795 >= 613`): **`0/795` (`0.00%`; 95% UB IID `0.376%`, source-cluster `1.116%`, field-cluster `1.465%`)** — `0/219` real `BLIND` OCVS, `0/96` canonical point, `0/384` adversarial (8 families), `0/96` pure null.
- **Task 4 — Conditional real-sample discovery (`884/884` scored once, `0` errors) & follow-up:** **EXPLICIT NULL — `0/613` primary `BWSB (G <= 18.0)`** (95% UB IID `0.488%`, field-cluster `2.951%`), **`0/884` extended `BWSB (G <= 18.5)`** (95% UB IID `0.338%`, field-cluster `2.736%`), **`0/10` `p19_top10_nearmiss`**. `136/884` had unvetoed `dchi2_joint_point >= 25.0`, `14/884` passed all 3 per-channel SNR gates + `dchi2 >= 25.0`, and `0/884` survived trend/GoF/competitor gates to reach Stage-3 CV. Exported `15` light-curve/fit `.npz` arrays (`10` P19 near-misses + top `5` by `dchi2_joint_point`). No wormhole detection is claimed.
- **Release assets (`v0.20.0`):** 34 packed raw/score/array/figure/report/lock assets (CSV + Parquet + NPZ + ZIPs, `65.31 MB`) + `ARTEFACT_MANIFEST_v0.20.0.json` + `SHA256SUMS_v0.20.0.txt` (all SHA-256 verified).
- **Historical Phases 1–19 (`v0.19.0`) frozen modules, protocols, archives, and verdicts left untouched.**

## v0.19.0 — 2026-12-28 (Phase 19: Multi-Survey Integration OGLE-IV + KMTNet + Gaia DR4)

- Added in PR #11 (merged at `24e3bdd`); see `README.md`, `03_validation/phase19/report/Phase19_REPORT.md`, and `archives/v0.19.0/` (`SHA256SUMS_v0.19.0.txt`). Note: this entry was absent from `CHANGELOG.md` in `v0.19.0`.

## v0.18.0 — 2026-12-28 (Phase 18: Joint OGLE-IV + Gaia DR4 Search — Explicit Null, Blind Technical Gate `FAIL` 6/8)

- **Added Phase 18 joint OGLE-IV `I` + Gaia DR4 `G` + Gaia DR4 `AL` pipeline:** `phase18_ephem.py`, `phase18_acquire.py`, `phase18_fetch_fast.py`, `phase18_models.py`, `phase18_detector.py`, `phase18_blind.py`, `phase18_verify_and_report.py`, `phase18_pack.py`, and `phase18_tests.py` (9/9 deterministic tests incl. real Gaia DR4 parallax sign check and zero-leakage CV; wired into `.github/workflows/smoke-tests.yml`).
- **Pre-registered & hash-locked (`03_validation/phase18/PROTOCOL.md`, `LOCK.sha256`):** crossmatched `3,357` OGLE-IV targets (`2,607` EWS 2014–2019 `I_bl <= 18.0, tau >= 5 d`, `460` GD B1, `170` GD B2, `60` OCVS ECL, `60` OCVS LPV) directly against `gaiadr4.gaia_source` + `all_source_flags` (`84/84` chunks ok, `2,200` unambiguous unique matches; `434/2,200` in `vari_microlensing`). Fetched `4,400/4,400` Gaia DR4 epoch CSVs + `2,199/2,200` OGLE-IV light curves (`1,866` eligible post-ingest; `N_micro = 1,758`, `Δχ²_joint >= 25.0` at `α_FWER = 0.01`).
- **Blind sky-disjoint `VAL_SKY` (`3,340/3,340` trials; `3,340/3,340` `.npz` reconstructed `max_abs_err = 0.0`):** `0/2,424` synthetic non-Ellis flags, `0/108` real OCVS variable flags, `0/202` real `VAL_SKY_GD` flags, `0/606` locked synthetic Ellis recoveries (`1` error: `5882451358234169984/r5_ellis` `ValueError('missing AGIS CCDs for transit projection')`). Technical Gate honestly evaluated `FAIL` (`6/8`).
- **Real `DISCOVERY` (`1,556/1,556`, `0` errors): EXPLICIT NULL (`0` candidates).** Combined real microlensing: `0/1,758` (exact 95% UB `0.170%` on detected candidates; not a wormhole population exclusion due to `0/606` locked sensitivity). Sole Stage-1 survivor `OGLE-2016-BLG-0059` (`4064049685012894080`, `Δχ²_joint_point = +26.65`) was decisively rejected by `point_trend` (`Δχ² = -54.84`, negative across `I`, `G`, and `AL`).
- **Post-lock read-only diagnostic (does NOT alter locked verdict):** `5882451358234169984/r5_ellis` passes all 8 gates (`PASS_ALL_GATES`, `Δχ²_pt_trend = +26.22`, `lovo_joint_delta_point = +181.33`) under transit-level fallback projection (`ccd_df=None`).
- **Frozen Phases 1–17 modules, protocols, archives, and NO-GO verdicts left untouched.**

## v0.17.0 — 2026-12-28 (Phase 17: Detector Technical Gate `PASS`, Survey Gate `NO-GO`)

- **Added `02_code/phase17_identifiability.py`:** leakage-free, training-AL-only `point_trend` (`point_lens + quadratic G baseline`) visit-balanced 5-fold CV veto strictly cascading from Phase 16, with AL-only rectilinear multi-start and multi-`piE` seeding and semantic boundary classification (`pie_zero_limit` vs `artificial_cap` vs `t0_edge`).
- **Added `02_code/phase17_tests.py`:** 6 deterministic unit and held-out AL non-leakage regression tests; wired into `.github/workflows/smoke-tests.yml`.
- **Added `02_code/phase17_acquire.py` & `02_code/phase17_blind.py`:** pre-registered, hash-locked sky-disjoint validation across 6 new cones (`Q01–Q06`, `>= 20.6 deg` from all prior cones; 88/96 selected, 88/88 paired, 87/88 ingested, 1,653/1,653 locked trials scored, 0 errors/unevaluable).
  - Blind Ellis: P13b `49` → P15R `47` → P16 `40` → **P17 `32/261` (`80.0%` retained; stable `23`, variable `9`)**.
  - Blind synthetic non-Ellis (incl. 4 new adversarial drift/spot/parallax families): **P17 `0/1,305`** (vs P13b `4`, P15R `1`, P16 `0`).
  - Blind real uninjected Gaia DR4 (`Q01–Q06`): **P17 `0/87`**.
- **Completed `R03/R04` addendum retrieval:** retrieved all `10/10` previously timed-out `epoch_astrometry` files from Phase 16's fresh pilot (`90/90` complete) and ran uninjected real scoring (`0/90` flags, `0` errors).
- **Retrospective Phase 17 replay (not blind):**
  - `archive`: Ellis `63 -> 54/360` (vs old boundary prototype `41/360`), non-Ellis `1 -> 0/3,240` (`3096079956177547008/r4_point` rejected: `visit_gap = -8.045`, `delete_best_gap = -8.349`).
  - `R06`: Ellis `7 -> 6/45`, non-Ellis `0/165`.
  - `R01–R05`: Ellis `38 -> 29/195` (vs old boundary prototype `24/195`), non-Ellis `0/715`.
- **Added `02_code/phase17_verify_and_report.py`, `02_code/phase17_pack.py`, `docs/REPRODUCTION.md`, and `03_validation/phase17/`** (protocol, summary, report, PDF, figures, lock, artefact manifest, SHA-256 sums).
- **Preserved negative/null and statistical honesty:** 10,000-source Survey Scale-Up Gate remains `NO-GO` (`1/4`; `1,231` disjoint uninjected real zero-flag sources yield exact 95% upper bound `0.243%` vs `< 0.1%` requiring `N >= 2,995`; original Antigravity Phase 15 A/B `4700349128558770560` remains externally unavailable).
- **Frozen Phase 1–16 modules, protocols, archives, and historical NO-GO verdicts left untouched.**

## v0.16.0 — 2026-12-28 (Phase 16 NO-GO & Phase 17 boundary-development checkpoint)
- See `03_validation/phase16/REPORT.md` and `archives/v0.16.0/`.

## v0.15.0-r — 2026-12-28 (Phase 15R NO-GO)
- See `03_validation/phase15/REPORT.md` and `archives/v0.15.0-r/`.
