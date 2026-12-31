# Ellis Wormhole — Gaia DR4 Lensing Research

## Phase 33 — Northern bulk ZTF DR + Gaia DR4 search (v0.33.0; 31 December 2026)

Frozen northern scope: 20 cones at Galactic b=+14°, l=41° through 79°, parent rows 40°≤l≤80°, 13.6°≤b≤14.4°, declination >+10°. Gaia DR4 bulk epochs and indexed ZTF DR zg/zr/zi transport were used. **1,160 enrolled**, Gaia AL/G **1,160/1,160**, ZTF clean exact-object receipts **1,153/1,160** (7 no-match, 0 HTTP errors). The fixed 99-window grid produced **9,480 unique joint-rich windows** and **18,942 qualified window-band jobs** (zg 9,131; zr 8,686; zi 1,125). **1,023/1,160 stars were fully scored; 137 remained sealed** under frozen cadence rules.

**Blind validation passed before real scoring:** 260 synthetic trials, 0 errors; non-ideal Ellis-like injections found **117/144** (27 missed), 0 false alarms across **112/112** negative controls, and 4/4 ideal Ellis controls found. The frozen real search evaluated **2,235 full-curve jobs and 18,942 windows**, with 0 errors, 0 flags, and **0/1,023 Phase 33 candidate stars**. Phase 31/32 remains 0/212; combined result **0/1,235**. Survey-ready: **NO**; no discovery claim.

The prospective Phase 33 cap is 2,900 enrolled. With 137 already sealed and no outcome-based replacement, the maximum combined complete sample is 2,975 (2,763 Phase 33 plus 212 baseline), below 2,995. Reaching 2,995 requires a new prospective protocol. Phase 32 sealed 63/160 and Phase 30/31 sealed 5/120 remain sealed.

- [Frozen protocol](03_validation/phase33/PROTOCOL.md) · [Full report](03_validation/phase33/REPORT.md) · [Closure handover](03_validation/phase33/NEXT_STEPS.md) · [Summary figure](03_validation/phase33/results/phase33_summary.svg) · [Progress ledger](03_validation/phase33/expansion/PROGRESS_SUMMARY.json)
- The report records commissioning failures and recovery, batch ledgers, separate Gaia all_source_flags/nss_multiplicity queries, RUWE/NSS/astrometric-excess diagnostics, exact denominators, and checksums. The release packages tracked provenance and all 12 successful run artifact pairs.

## Phase 32 — Public ZTF DR (`zg`/`zr`/`zi`) + Gaia DR4 `ruwe`/`nss_multiplicity` Scaling & Release-Asset Fix (`v0.32.0`, 30 December 2026)

**Cohort & coverage (`WINDOWS_99`, zero anonymous daily cap):** `N = 160` newly enrolled isolated (`f_frac_16as ≥ 0.80`, median `0.939`, `f_frac_4as` median `1.000`, `n_nbr_2as = 0`, `G = 13.51–15.98`) northern/equatorial `|b| = 14°` stars (`3,809` historical Gaia IDs excluded; `160/160` Gaia DR4 `OK` + `157/160` ZTF DR `OK`, `0` HTTP errors) yielded **`621` unique joint-rich windows (`1,375` window-bands: `563 zg + 609 zr + 203 zi`, `1,367/1,375` with `≥ 10` pre-DR4 baseline nights)**, unlocking **`97 / 160` (`60.62%`) newly isolated stars** (`G060p14: 40/40 = 100.0%`, `G040p14: 37/40 = 92.5%`, `G040m14: 12/40`, `G060m14: 8/40`; `63/160` sealed; `233` full-band curves). **Stage C hash-locked Detector v5 `zg`/`zr` validation: `PASS`** (`0/176` errors, `0/76` FP, **`31/32 = 96.9%` bright `θ4,10`** [`zg: 16/16`, `zr: 15/16`], **`15/16 = 93.8%` `θ4`**, **`14/16 = 87.5%` isolated `f16 ≥ 0.80`**, **`14/16 = 87.5%` physical `sim_ellis_dim_wing`** [`zr: 8/8`], `4/4` ideal control; `alt_single_nonagis_glitch` median `Δχ²_AL: 4,544.6 → 5.334`). **Stage D one-shot frozen Detector v5 real-data search (`0` errors): EXPLICIT NULL** (`0/97` P32 stars, `0/233` full-band curves, `0/1,375` locked window-bands). **Exact one-sided 95% IID UB: `3.04%` Phase 32 alone (`N = 97`), `1.40%` combined multi-survey (`P31 ASAS-SN V3 [115] + P32 ZTF DR [97] = 212` unique strictly isolated `|b| = 14°` stars; `1.83×` tighter than P31 `2.57%`). Survey-ready: `NO`. Detection claim: `FALSE`.**

- [Protocol](03_validation/phase32/PROTOCOL.md) · [Report](03_validation/phase32/REPORT.md) · [Handover](03_validation/phase32/NEXT_STEPS.md) · [Summary figure](03_validation/phase32/results/phase32_ztf_ruwe_results.png) · [Results & checksums](03_validation/phase32/results/) · [Release archive](archives/v0.32.0/)
- **Release-asset blocker resolved (`v0.31.0` & `v0.32.0`):** Diagnosed `uploads.github.com` `HTTP 401: Bad credentials` from the remote environment and added [`.github/workflows/release-assets.yml`](.github/workflows/release-assets.yml) (`permissions: contents: write`) to checksum-verify and attach archive bundles plus `REPORT.md` using native `GITHUB_TOKEN`.
- **Additional real-sky `0x210` (`528`) artifacts eliminated:** `G040p14 4484974072196305792` (`zr`, transits `48888679995073452` & `79321676724577416`): `null χ²_AL: 1,528.96 → 13.99` (`109.3×`), `Δχ²_AL: 1,003.67 → 0.313` (`3,207×`). `4/56` diagnostic curves suppressed `>10×`; legacy v4 replay: `0/56` candidates.
- **Complementary multiplicity diagnostics:** `RUWE > 1.4` (`4/97`), `gaiadr4.nss_multiplicity` (`4/97`), and `phase31_binary_diag.py` (`6/97`) agreed on `1` star (`5` `P31`-only, `3` `RUWE`-only, `88` neither).
- **Verification:** `ruff check` clean, `8/8` Phase 32 tests (`49/49` total) PASS, `13/13` Stage A/B outputs byte-identical offline.

## Phase 31 — Zero-Download Full-Mission (`2015–2019`, `WINDOWS_99`) Bright Isolated `|b| = 14°` Search & Binary Diagnostic (`v0.31.0`, 30 December 2026)

**Cohort & coverage (`WINDOWS_99`, zero new network requests):** Reusing SHA-256-verified `archives/v0.30.0/` receipts across all `N = 120` bright (`G = 12.05–15.00`), strictly isolated (`f_frac_16as ≥ 0.80`) `|b| = 14°` stars on the regular `50 d` grid `t0 ∈ [1900, 3500] × tE ∈ {30, 60, 120} d` (`11,880` source-windows) yielded **`688` unique joint-rich windows (`718` `(source_id, band, t0, tE)` window-bands: `334 V + 384 g`, `30` both-band)**, unlocking **`82 / 87` newly unsealed stars → `115 / 120` (`95.8%`) unique strictly isolated stars** (`180` full-band curves: `114 V + 66 g`, `147` new pairs; `5/120` remain sealed). **Stage C hash-locked Detector v5 `V+g` validation: `PASS`** (`0/176` errors, `0/76` FP, `27/32 = 84.4%` bright `θ4,10` [`V: 13/16`, `g: 14/16`], `12/16 = 75.0%` `θ4`, `13/16 = 81.25%` isolated `f16 ≥ 0.80`, `9/16 = 56.25%` physical `sim_ellis_dim_wing`, `4/4` ideal control; `alt_single_nonagis_glitch` median `Δχ²_AL: 4,005.4 → 4.004`). **One-shot real-data search (`0` errors after `_gaia_g_r1.response` retry-receipt fix on `G350m14 6720406766257920640`): EXPLICIT NULL** (`0/115` total unique stars, `0/82` new, `0/180` full-band curves, `0/718` locked window-bands). **Exact one-sided 95% IID UB: `2.57%` combined (`N = 115`; `3.4×` tighter than P30 `8.68%`, `24.6×` tighter than P29 `63.2%`), `3.59%` newly unlocked alone (`N = 82`). Survey-ready: `NO`. Detection claim: `FALSE`.**

- [Protocol](03_validation/phase31/PROTOCOL.md) · [Report](03_validation/phase31/REPORT.md) · [Handover](03_validation/phase31/NEXT_STEPS.md) · [Summary figure](03_validation/phase31/results/phase31_full_mission_results.png) · [Results & checksums](03_validation/phase31/results/) · [Release archive](archives/v0.31.0/)
- **Third real-sky `0x210` (`528`) artifact eliminated by Detector v5:** `G350m14 6720209816237827712` (`g`), transit `38751132496437386` (`ccd_proc_flags=(512,8720,528,…,528)`, `used_by_agis_al=all false`): `null χ²_AL: 890.36 → 14.52` (`61.3×`), `Δχ²_AL: 310.92 → 0.89` (`350×`), `Δχ²_joint_pt: 73.93 → 18.76`.
- **Secondary astrometric-excess / binary diagnostic (`phase31_binary_diag.py`):** Flagged `6/180` curves (`3/115` unique stars: `G010m14 6764144308013799936` `null_red_χ²_AL = 61.24`, `G350m14 6721645121283876224` `54.80`, `G010m14 6763810846758345344` `e_agis = 0.825 mas`). Legacy v4 secondary replay: `0/57` candidates.
- **Verification:** `8/8` Phase 31 unit tests PASS; `7/7` Stage B outputs byte-identical offline; `33/33` Phase 30 full-band replay exact candidate agreement (`max |Δ(null χ²_AL)| = 0.0`).

## Phase 30 — Bright Isolated `|b| = 14°` ASAS-SN V3 + Gaia DR4 Search & Detector v5 (`v0.30.0`, 29 December 2026)

**Cohort & coverage (`WINDOWS_14`):** `N = 120` bright (`G = 12.05–15.00`), strictly isolated (`f_frac_16as ≥ 0.80`, median `0.947`, `n_brighter_16as = 0`) stars across 4 symmetric `|b| = 14°` fields (`120/120` Gaia DR4 `OK` + `120/120` ASAS-SN V3 `OK`, `0` unknowns) → **`37 / 1,680` joint-rich windows across `33 / 120` stars** (`32 V + 5 g`; `11×` jump vs Phase 29 `N = 3`). **Stage C hash-locked Detector v5 validation: `PASS`** (`0/176` errors, `0/76` FP, `28/32 = 87.5%` bright `θ4,10`, `14/16 = 87.5%` `θ4`, `14/16 = 87.5%` isolated `f16 ≥ 0.80`, `12/16 = 75.0%` physical `sim_ellis_dim_wing`, `4/4` ideal control; `alt_single_nonagis_glitch` median `Δχ²_AL: 4,258.3 → 3.035`). **One-shot real-data search: EXPLICIT NULL** (`0/33` stars, `0/33` full-band curves, `0/37` locked windows, `0` errors; `87/120` remain sealed; exact one-sided 95% IID UB **`8.68%`** vs Phase 29's `63.2%`). **Survey-ready: `NO`. Detection claim: `FALSE`.**

- [Protocol](03_validation/phase30/PROTOCOL.md) · [Report](03_validation/phase30/REPORT.md) · [Handover](03_validation/phase30/NEXT_STEPS.md) · [Summary figure](03_validation/phase30/results/phase30_isolated_v5_results.png) · [Results & checksums](03_validation/phase30/results/) · [Release archive](archives/v0.30.0/)
- **Detector v5 (`phase30_detector.py`):** Aligns Gaia DR4 AF CCD cleaning with ESA GDR4 NSS preprocessing (`ccd_proc_flags ∈ {0, 8192}`, `n_ccd ≥ 2`, zero `used_by_agis_al` cut; `98.61%` retained across Phase 28's `75` stars), eliminating Phase 29 artifact `117411436704600158` (`b310 4065901468740408448` `Δχ²_AL: 123.09 → 0.013 V`, `123.00 → 1.185 g`), cutting real-sky `G010m14 6763740301906691200` `null χ²_AL` `45×` (`311.55 → 6.92`), and suppressing synthetic `0x210` glitches `1,403×`.
- **Phase 31 zero-download opportunity:** Signal-blind full-DR4 timing shows the remaining `87/120` already-cached stars peak at `t0 = 2500` (`50`), `3200` (`52`), and `3300` (`55`) outside `WINDOWS_14` — ready for a preregistered full-mission rerun with zero new network fetches.
- **Verification:** `7/7` Phase 30 unit tests PASS; `12/12` Stage A/B outputs byte-identical offline; `6/6` Phase 29 tests PASS.

## Phase 29 — Gaia-Peak Non-Event-Selected Ground Overlap (ASAS-SN Sky Patrol V3 + Gaia DR4) & Phase 28 Gate Audit (`v0.29.0`, 29 December 2026)

**Joint-rich coverage gate: `61 / 1,050` (`5.81%`, `12/75` stars; `14/1,050` isolated `f_frac_16as ≥ 0.50` across `3` stars). Stage C hash-locked validation gate: `PASS` (`0/128` errors, `0/52` FP, `16/24` `sim_ellis_bright θ4,10`, `6/12` `θ4`, `4/4` `sim_ellis_crowded f16 ≥ 0.50`, `3/12` physical `sim_ellis_dim_wing`, `4/4` ideal control). One-shot real-data search: EXPLICIT NULL (`0/3` stars, `0/5` curves, `0/14` locked windows; `72/75` stars remain sealed). Survey-ready: `NO`. Detection claim: `FALSE`.**

- [Protocol](03_validation/phase29/PROTOCOL.md) · [Report](03_validation/phase29/REPORT.md) · [Handover](03_validation/phase29/NEXT_STEPS.md) · [Summary figure](03_validation/phase29/results/phase29_overlap_crowding_sim.png) · [Results & checksums](03_validation/phase29/results/)
- **Stage 0 (Phase 28 `0/1,050` audit):** `GENUINE_SURVEY_CADENCE_ANTIPHASE_NOT_PIPELINE_BUG` (all 3 best witnesses genuinely have only `5` raw Gaia days in `t0=2000, tE=120`; `0/84,564` VVVX windows reach `12` nights at `t0≥2300`, max `11`). Clarified `sim_ellis_dim` (`1-(m-1)` mirror vs physical `4.2203%` Ellis demagnification wing at `u=1.671`). Caught and fixed an inherited double-`JD_GAIA_EPOCH` bug in `earth_parallax_en` calls (`phase28_sim_check.py`: `RMS 0.1862 → 0.00170`, `r=0.999994`).
- **Stage A/B (`75 × 14 = 1,050` 2017–2019 Gaia-peak windows, pinned ASAS-SN V3 `serve_id 59a069d24cd114b7`, flux-blind allowlist):** `15/75` `UNIQUE_DR4_MATCH` (`15/15` `lc=OK`, `0` HTTP unknowns after retrying `6` transient `429`s), `60/75` genuine `NO_MATCH_404`. Unchanged `12/3/3/10` + `6/2/2/10` rules yielded **`61/1,050` (`58 V + 3 g`) joint-rich windows across `12/75` stars**, **`14/1,050` (`3` stars)** at `f_frac_16as ≥ 0.50` (bulge median `0.0688`).
- **Stage D (one-shot frozen Detector v4):** **`0/3` stars, `0/5` curves, `0/14` windows, `0` errors** (`failed_joint_epoch_evidence`). Top residual (`b310 4065901468740408448`, `Δχ²_pt=+64.9..+71.3`) was **1 non-AGIS Gaia transit (`117411436704600158`, `ccd_proc_flags=512`)**, independently flat in ASAS-SN `g` 47 min later (`1.0195 ± 0.0250`).
- **Verification:** `6/6` Phase 29 unit tests PASS; `9/9` Stage A/B outputs byte-identical offline; full Phase 10–28 regression tests PASS.

## Phase 28 — Astra Steps: Footprint-Guided Joint Cadence, Info-Limit Simulation & Honest Stop (`v0.28.0`, 29 December 2026)

**Real-data search: `NOT RUN` (blocked by Stage C coverage gate: `0/1,050` joint-rich windows; `0/75` sources). Survey-ready: `NO`. Detection claim: `FALSE`. Phase 22 discrepancies: `RESOLVED`.**

- [Protocol](03_validation/phase28/PROTOCOL.md) · [Report](03_validation/phase28/REPORT.md) · [Handover](03_validation/phase28/NEXT_STEPS.md) · [Anti-phase figure](03_validation/phase28/results/phase28_coverage_antiphase.png) · [Results & checksums](03_validation/phase28/results/)
- **Stage A (metadata only, `max_mjd_diff = 0.0` vs Phase 27):** `5,934` Ks observations (`b310=2,037`, `b295=1,930`, `b296=1,967`), `6` primary pawprints/tile, `2,682` Gaia DR4 parent (`G 12–18`, `r=0.05°`), `33,223` VIRAC2 filtered parent; `3,614` Gaia + `61` VIRAC2 historical exclusions applied; `75` unexamined 1-to-1 sources enrolled (`25`/tile; `737` untouched reserve).
- **Stage B (`mag` excluded from SQL):** `75/75` OK (`0` unknown), **`1,022/1,050` (`97.3%`) IR-rich** (`b310=337/350` max `45`n, `b295=345/350` max `44`n, `b296=340/350` max `41`n).
- **Stage C (timing/errors/scan/flags only):** `75/75` Gaia DR4 OK (`0` unknown), **`0/1,050` (`0.0%`) Gaia-rich** (max `5/6` days in `t0=2000, tE=120`) → **`0/1,050` joint-rich**. Exploratory all-DR4 timing diagnostic (`75 × 282 = 21,150` windows, `t0=1700..3560`): `877` Gaia-rich (2017 peak) vs `1,022` IR-rich (2015 peak) → **`0/21,150` joint-rich** (2-year survey anti-phase).
- **Info-limit simulation (`90` hash-locked synthetic trials, `0` errors, zero real fluxes/centroids read):** `locked_2000_120`: `14/24` `sim_ellis_bright` (`θ4=6/6`, `θ10=5/6`), `0/24` `sim_ellis_dim` (inverted `1-(m-1)` dip; frozen v4 enforces `f_s ≥ 0`), `0/24` false positives across nulls/point/smooth/compound. Combined gate `sim_benchmark_gate_would_pass = False`. `expl_gaia_peak_2760_120`: `4/6` `ellis_bright`, `0/6` `ellis_dim`, `0/6` FP.
- **Offline verification:** `5/5` unit tests PASS; `18/18` Stage A/B/C tables byte-identical offline.

## Phase 27 — observing-footprint-first schedule screen (unreleased)

**Survey-ready NO; no detection.** All 174,340 Ks observation records, 348/348 VIRAC2 tiles and 84,564 fixed schedule windows reconciled. Eight tiles and 108 windows meet optimistic independent-night criteria at tile level (24/28,188 at 30 d; 36/28,188 at 60 d; 48/28,188 at 120 d). Fixed top 3 b310, b295, b296, 42 nominated windows concentrated in 2015. This is a meaningful coverage opportunity, not actual stellar coverage: pawprints/quality/identity/Gaia AL and G still require confirmation. No source or signal scores. [Report](03_validation/phase27/REPORT.md) • [Phase 28 handover](03_validation/phase27/NEXT_STEPS.md) • [full results, raw archives and checksums](03_validation/phase27/results/).

## Phase 26 — independent archive-first cadence witness (unreleased)

**Survey-ready NO; no detection.** Fixed bulge cone: 12,022 VIRAC2 catalogue sources passing metadata cuts; 50 ranked, 27 provisional new Gaia matches. 20 fixed IR cadence witnesses (7 other matches untouched metadata reserve), 20/20 public light curves retrieved, 0/20 meet independent coverage, 0/480 frozen windows qualify. The 466–484 usable Ks visits per source span just 77–78 distinct nights; maximum in-window counts are 1, 2 and 6 at 30, 60 and 120 days versus 12 required. Full identity checks and Gaia epoch fetching NOT RUN (empty lock). Observation-only; no signal scores or new simulated sensitivity. Next: survey footprint and observation timestamps first, before selecting stars. [Report](03_validation/phase26/REPORT.md) • [Phase 27 handover](03_validation/phase26/NEXT_STEPS.md) • [results, raw archives and checksums](03_validation/phase26/results/).

## Phase 25 — Prospective Gaia DR4 cadence-only pilot (unreleased)

**No detection; survey-ready NO.** Successfully enrolled 100 new Gaia DR4 sources (50 per fixed field, zero against 3,487 historical IDs), locked before epoch access. 20 observation-only witnesses, 80 untouched reserves. Both Gaia epoch products retrieved for 19/20, seven bulge sources and 13/456 evaluable time windows meet Gaia-only coverage (all tE=120 d); **0 verified joint-rich windows** with independent archive coverage. One incomplete Gaia request (24 unknown windows). No real detector scoring or new simulated sensitivity estimate. The next route is archive-first independent nightly coverage before Gaia cadence assessment. [Report](03_validation/phase25/REPORT.md) • [Phase 26 handover](03_validation/phase25/NEXT_STEPS.md) • [results and raw checksums](03_validation/phase25/results/).

## Phase 24 — Discovery-first independent archival follow-up (unreleased)

**Survey-ready NO; no detection.** Real-sky Phase 21 result remains 0/613 primary, 0/884 extended. Phase 22 v4 was NOT RUN on real BWSB. Phase 23 explored information limits (canonical simulated high-information 36/100 recovered versus 8/284 other trials); its real queue contains 20 historical rejects, not candidates.

Phase 24 kept those 20 unchanged, obtained independent archival data, and identified two published conventional binary-lens explanations with Spitzer corroboration. ZTF/VIRAC2: 0/20 meet frozen independent photometry coverage; 8 potentially matched infrared sources have epoch arrays. New Gaia metadata-only pilot queries both returned HTTP 503; no new cohort or fit. [Report](03_validation/phase24/REPORT.md), [next-agent handover](03_validation/phase24/NEXT_STEPS.md), [archive/results](03_validation/phase24/results/). Follow `AGENTS.md` before restarting anything; prioritize an independently validated prospective information-rich, dimming-inclusive search instead of benchmark optimization. Phases 22–24 remain stacked unreleased work.

## Phase 22 — Detector v4 (archive v0.22.0; discrepancies RESOLVED, merged)

**Survey-ready: NO.** No wormhole detection claimed. Both LOVO witness discrepancies between canonical local (`26/96`) and hosted CI (`24/96`, run `52470273553`, commit `f0560cd`) are **RESOLVED** ([DISCREPANCY_RESOLUTION.md](03_validation/phase22/DISCREPANCY_RESOLUTION.md), [witness_reconciliation.json](03_validation/phase22/witness_reconciliation.json)): all `124/1,517` lock hash mismatches were the `124` re-ingested v0.18.0 `derived_ogle/*.csv` files; both witnesses reproduced to 15+ decimal digits. Conservative hosted CI (`24/96` fresh benchmark, `0/891` explicit nulls) is retained as the official clean-checkout result alongside the canonical local reproduction (`26/96`, `0/891`).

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

## Phase 20 — Blind-Miss Audit, Pre-Registered Detector v2 & Honest Re-Validation (`v0.20.0`, 29 December 2026)

**Validation gate: `PASS` (`7/7`, pre-registered at commit `e7ab7eb7b8ee5b92bc8fabb47da49893f8c15d4e`, zero post-hoc tuning, `0 / 1,243` errors, `1,243 / 1,243` `.npz` arrays bit-for-bit reconstructed `max_abs_err = 0.0`). Real-data result: EXPLICIT NULL — `0 / 613` primary `BWSB (G ≤ 18.0)` candidates (`0 / 884` extended `G ≤ 18.5`; `0 / 10` Phase 19 top near-misses; exact 95% UB IID `0.488%` primary / `0.338%` extended, field-cluster `2.95%` / `2.74%`). No candidate survives corrected significance and no wormhole detection is claimed.** Historical Phases 1–19 (`v0.19.0`) frozen modules, protocols, archives, and verdicts remain strictly untouched.

- **Verified `v0.19.0` context & discrepancies (trusted repo over prompt summary):**
  - Explicit null `0/613` (`0/884` at `G ≤ 18.5`), blind benchmark `8/64` (`12.50%`), MOA-II `UNAVAILABLE_EXTERNAL_ENDPOINTS`, and Rubin `0` microlensing matches (`1` Cepheid control `OGLE-BLG-CEP-168`, ~6 yr post-Gaia DR4): **CONFIRMED**.
  - **Discrepancy — "10 retained candidates at SNR 3–5":** `v0.19.0` actually has **0 retained candidates** (`25` `near_miss` rows in `bwsb_g18`, `41` in `bwsb_g185`, all rejected). Top 10 `bwsb_g18` near-misses by `dchi2_joint_point` were tagged `p19_top10_nearmiss`.
  - **Discrepancy — "`red_chi2` capped at `1e6`":** **no `1e6` cap exists** in `v0.19.0` (`any_red_chi2_capped_1e6 = 0`); the rejecting limit on `29/56` misses was uncalibrated `abs_red_chi2 ≤ 2.5`.
  - **Release assets note:** GitHub Release `v0.19.0` had `assets: []` (archives live inside `archives/v0.19.0/`, `SHA256SUMS_v0.19.0.txt` OK).
- **Task 1 — Per-injection audit of the 56 blind misses (`02_code/phase20_audit.py`, `03_validation/phase20/audit/`):**
  - Primary causes (`sensitivity_benchmark`, 56 misses): `red_chi2_noise_model` **`29/56` (`51.8%`)**, `snr_amplitude` **`14/56` (`25.0%`)**, `sampling_cadence` **`6/56` (`10.7%`)**, `colour_achromaticity` **`4/56` (`7.1%`)**, `thresholding_cv_veto` **`3/56` (`5.4%`)**, `fit_failure_optimizer` **`0/56`** (but **`108/744` = `14.5%`** across wider Ellis suites: `49` grid, `33` overlap, `26` all_prior).
  - Key root cause: `phase19_ephem.py` saved Gaia DR4 `agis_source_excess_noise` (nonzero on `76.7%` of `BWSB`, median `0.226 mas`) but discarded it from transit `σ` (`Spearman r(oracle_red_chi2_AL, agis_excess_noise) = 0.78`; `39/64` fitted and `39/64` *oracle* true-parameter fits exceeded `red_chi2 ≤ 2.5`).
- **Task 2 — Pre-registered Detector v2 (`03_validation/phase20/PREREGISTRATION.md`, `phase20_config.json`, `LOCK.sha256`):**
  - Adds `agis_source_excess_noise` in quadrature on Gaia AL (`use_gaia_al_mad=false`), peak-immune lower-tail quantile Gaia `G` scale `(q35 − q10) / 0.89623`, 90%-trimmed global & in-event GoF (`≤ 2.5`) with uncapped `raw_red_chi2_*` logging, 9×6 log-spaced `(tE, u0)` exact linear matched-filter template bank + 32× faster `CubicSpline` `ellis_fast` (`<1e-9` err; exact `lens.ellis` on `detail=True`), `dchi2_AL_null ≥ 9.0` (3σ), `wing_mode='joint_all'`, `noncontra_scope='survey'` (`≥ −4.0`), equal-freedom `ellis_trend vs point_trend`, FWER `Δχ²_joint ≥ 25.0` (`α = 0.01`, `N = 884`, plus `chi2_1` Bonferroni/BH FDR), and zero-leakage 5-fold bimodal conditional Gaia AL CV.
- **Task 3 — Hash-locked blind validation (`1,243 / 1,243` trials, `0` errors, `113` CV tables verified):**
  - **`orig_p19_benchmark_64` (verbatim P19 `.npz`):** **`25/64` (`39.1%`, 95% CI `[27.1%, 52.1%]`)** vs P19 `8/64` (`12.5%`) — paired: `both_hit=6`, **`gained=19`**, `lost=2` (`4058695651868250112/sens_bench_th10` failed calibrated `dchi2_AL_null = 0.0`, `6071097694947108992/sens_bench_th4` failed `point_trend_equal`), `both_miss=37`. `θE=10 mas`: `20/32 (62.5%)`, `θE=4 mas`: `5/32 (15.6%)`.
  - **`fresh_benchmark` (`48` untouched `BLIND` sources):** **`34/96` (`35.4%`, 95% CI `[25.9%, 45.8%]`)** — `θE=10 mas`: `26/48 (54.2%)`, `θE=4 mas`: `8/48 (16.7%)`, `OGLE+Gaia`: `17/48 (35.4%)`, `OGLE+KMTNet+Gaia`: `17/48 (35.4%)`.
  - **`fresh_sensitivity_grid`:** **`9/192` (`4.7%`, 95% CI `[2.2%, 8.7%]`)** vs P19 `10/384` (`2.6%`); peaks at `tE=120 d` (`20.0%`), `|u0|=0.15` (`10.0%`), `θE=4.0 mas` (`12.2%`), `G ≤ 16` (`12.5%`).
  - **`fresh_signal_in_overlap` (Galactic prior):** **`2/96` (`2.1%`, 95% CI `[0.3%, 7.3%]`)** vs P19 `6/180` (`3.3%`) — **honest non-improvement in point estimate** (overlapping 95% CIs; limited by faint/small-`θE` Galactic-prior draws and low-amplitude ground/AL SNR).
  - **`explicit_null_all` (`N = 795 ≥ 613`):** **`0/795` (`0.00%`; 95% UB IID `0.376%`, source-cluster `1.116%`, field-cluster `1.465%`)** — `0/219` real `BLIND` OCVS, `0/96` canonical point, `0/384` adversarial (8 families), `0/96` pure null.
- **Task 4 — Real searched sample (`884/884` scored once, `0` errors) & independent follow-up:**
  - `0/613` primary `BWSB (G ≤ 18.0)`, `0/884` extended `BWSB (G ≤ 18.5)`, `0/10` `p19_top10_nearmiss` (`6` `failed_al_wobble`, `1` `failed_gaia_brightening`, `2` `failed_point_trend_bic`, `1` `failed_in_event_chi2`). `136/884` (`102/613`) had unvetoed `Δχ²_joint_point ≥ 25.0`, `14/884` passed all 3 per-channel SNR gates + `Δχ² ≥ 25.0`, and `0/884` survived trend/GoF/competitor gates to reach Stage-3 CV.
  - Exported `15` light-curve/fit `.npz` arrays (`10` P19 top near-misses + top `5` by `dchi2_joint_point`); no external ZTF/NEOWISE/MOA/Rubin triggers needed because `0` survivors passed Detector v2 (MOA-II remains unavailable; Rubin LSSTCam 2025–2026 has no temporal overlap with Gaia DR4).
- **Exact reproduction commands:**
  ```bash
  python3 -m venv .venv_p20 && .venv_p20/bin/pip install -r 02_code/requirements.txt pyarrow reportlab
  .venv_p20/bin/python 02_code/phase20_tests.py
  # After unpacking archives/v0.18.0 & archives/v0.19.0 into $WORK and running phase19_acquire.py --stage ingest-base:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv_p20/bin/python 02_code/phase20_batch_val.py --work-dir "$WORK" --lock-dir "$LOCK" --workers 4
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv_p20/bin/python 02_code/phase20_runner.py --mode audit --work-dir "$WORK" --lock-dir "$LOCK"
  .venv_p20/bin/python 02_code/phase20_verify_and_report.py --mode gate --lock-dir "$LOCK"
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv_p20/bin/python 02_code/phase20_runner.py --mode discovery --work-dir "$WORK" --lock-dir "$LOCK" --disc-dir "$DISC" --workers 4
  .venv_p20/bin/python 02_code/phase20_followup.py --work-dir "$WORK" --disc-dir "$DISC" --out-dir "$FU"
  .venv_p20/bin/python 02_code/phase20_verify_and_report.py --mode report --lock-dir "$LOCK" --disc-dir "$DISC" --out-dir 03_validation/phase20/report --followup-json "$FU/followup_summary.json" --prereg-commit e7ab7eb7b8ee5b92bc8fabb47da49893f8c15d4e
  .venv_p20/bin/python 02_code/phase20_pack.py --lock-dir "$LOCK" --disc-dir "$DISC" --followup-dir "$FU" --out-dir "$REL" --repo-archive-dir archives/v0.20.0
  ```
- [Phase 20 report (PDF)](03_validation/phase20/report/Phase20_REPORT.pdf) · [Markdown report](03_validation/phase20/report/Phase20_REPORT.md) · [Pre-registration](03_validation/phase20/PREREGISTRATION.md) · [Results JSON](03_validation/phase20/report/Phase20_RESULTS.json) · [Task 1 audit](03_validation/phase20/audit/) · [Complete `v0.20.0` raw/scores/NPZ archives & SHA-256 sums (all 36 files, `65.31 MB`)](archives/v0.20.0/) · [GitHub Release `v0.20.0`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/releases/tag/v0.20.0) (note: `uploads.github.com` returned `HTTP 401` on the remote publishing proxy, matching `v0.13.0`, so all 34 raw/score/array/figure/report/lock assets + manifest + `SHA256SUMS_v0.20.0.txt` are committed verbatim under `archives/v0.20.0/` and included in the `v0.20.0` release source archive; binary upload via `gh release upload v0.20.0` from a local token can attach them directly if desired).

## Phase 19 — Root-Cause Fix, Multi-Survey Integration (OGLE-IV + KMTNet + Gaia DR4) & Hash-Locked Blind Validation (28 December 2026)

**Sensitivity verdict: `NONZERO BLIND SENSITIVITY CONFIRMED` (zero post-hoc tuning, `0 / 1,942` errors). Real-data result: EXPLICIT NULL — `0 / 613` primary `BWSB (G ≤ 18.0)` candidates (`0 / 884` extended `G ≤ 18.5`; exact 95% UB `0.49%` primary / `0.34%` extended).** Historical Phases 1–18 (`v0.18.0`) frozen modules, protocols, archives, and NO-GO/FAIL verdicts remain strictly immutable.

- **Phase 18 zero-sensitivity root causes reproduced & fixed (`02_code/phase19_*.py`):**
  1. **Fatal `_ccd_projection_joint` crash bug (`74.2%` VAL_SKY / `79.7%` DISCOVERY armed):** replaced AGIS-only filter with per-transit fallback (`AGIS` where present, else selected CCDs, else transit-level).
  2. **Unphysical brightening floors (`peak_ratio_I ≥ 1.02`, `peak_ratio_G ≥ 1.01`):** lowered to physics-aware `1.010` / `1.005` matching blended moderate-`u0` Ellis profiles.
  3. **Asymmetric `point_trend` & draconian per-channel thresholds:** added symmetric cross-seeded `ellis ↔ point` and equal-freedom `ellis_trend ↔ point_trend` (quadratic baseline on streams with `span ≥ 400 d`), retaining `BIC(point_trend) - BIC(ellis) ≥ 10` and `channel_noncontra_min = -4.0` (verified on `DEV` to block `point_r4_sin_spot`).
  4. **Uncatalogued MAD inflation bug:** replaced full-series MAD with consecutive-pair `p2p_mad`, dropping `OGLE_GD_B2` median error scale from `1.33` (max `54.51`) to **`1.000`** (and calibrating KMTNet `pySIS` underestimation, median `err_scale = 1.764`).
  5. **Single-mode chirality-flip CV failure:** replaced single-mode MAP prediction with a strictly proper, zero-leakage, symmetric training-fold Boltzmann-mixture predictive NLL across discrete `±u0` modes (saving and verifying both single-mode and mixture scores).
  6. **Completeness & bright-baseline selection:** rebuilt search around Bright Well-Sampled Baseline (`BWSB`: `G ≤ 18.0`, `N_Gaia ≥ 30`, `visits ≥ 6`, `N_ground ≥ 150`, `OGLE span ≥ 400 d`, `N_baseline ≥ 30`, rank-5 astrometry; `613` primary, `884` at `G ≤ 18.5`, `397` at `G ≤ 17.5`), separating `all_prior` vs `in_overlap` regimes.
- **Multi-survey integration & honest access audits (zero fabrication):**
  - **OGLE-IV + Gaia DR4:** `2,005` ingested `ok` sources (incl. `175` newly fetched 100%-BLIND fresh OCVS controls across `GD_ECL`, `GD_LPV`, `GD_CEP`, `BLG_CEP`, `BLG_RRLYR`).
  - **KMTNet 2016–2019 `pySIS` I-band (PUBLIC):** `740/1,403` `OGLE_EWS ok` matched; **`448/448` (`100%`)** bright matched events (`G ≤ 18.5`) acquired (`1,840` ok streams; `428/448` carry all 3 sites `KMTA/KMTC/KMTS`); contemporaneous cross-calibration vs OGLE-IV (`1,533` streams): median `r = 0.9068` (`KMTC 0.9708`, `KMTS 0.8711`, `KMTA 0.5642`), median `err_scale = 1.764` (`0.5 d` inverse-variance binning; 1 best-sampled stream per site used in joint fits). **`312`** primary BWSB events include live KMTNet data.
  - **MOA-II (`UNAVAILABLE_EXTERNAL_ENDPOINTS`):** all 8 probed bulk 2014–2019 endpoints timed out, returned HTTP 403/404, or failed DNS/routing (`archives/v0.19.0/Phase19_moa_access_audit.json`).
  - **Rubin Observatory LSST (public HATS):** checked 7 Parquet partitions (`rubin_ppdb` + `rubin_alert_archive`; LSSTCam 2025–2026, ~6 yr post-Gaia DR4): **`1` match `≤ 2″`** (`OGLE-BLG-CEP-168`, an `OCVS_BLG_CEP_FRESH` control), **`0` microlensing matches**; core DP1/DP2 imaging requires RSP data-rights credentials (`archives/v0.19.0/Phase19_rubin_coverage_audit.json`).
- **Pre-blind DEV calibration (`split == 'DEV'`, `47` sources, `749` trials, `0` errors):** negative controls `0/403`, Ellis recovery `signal_all_prior` `1/75`, `signal_in_overlap` `5/75`, `sensitivity_grid` `5/168`, `sensitivity_benchmark` `8/28`; default config retained unmodified and locked via `LOCK.sha256` before any BLIND scoring.
- **Hash-locked BLIND validation (`split == 'BLIND'`, `1,942/1,942` trials, `0` errors, `1,942/1,942` `.npz` arrays bit-for-bit reconstructed `max_abs_err = 0.0`, `36/36` CV tables verified):**
  - **`sensitivity_benchmark` (`tE=120 d, |u0|=0.35, θE=4/10 mas`):** **`8/64` (`12.50%`; `θE=10 mas`: `6/32`, `θE=4 mas`: `2/32`)** — main cap is intrinsic Gaia baseline scatter (`29/64` rejected at `failed_abs_chi2`).
  - **`signal_in_overlap` (Galactic prior):** **`6/180` (`3.33%`; `ov6`: `5/60`, `ov5`: `1/60`, `ov4`: `0/60`)**.
  - **`sensitivity_grid` (`tE × |u0| × θE`):** **`10/384` (`2.60%`)**; peaks at `tE = 60–240 d` (`120 d`: `8.4%`), `θE ≥ 2.5 mas` (`10 mas`: `7.4%`), flat across `|u0| = 0.15–1.20`, equal rate on `OGLE+Gaia` (`2.6%`) and `OGLE+KMTNet+Gaia` (`2.6%`).
  - **`signal_all_prior` (full Gaia span):** `0/180` (`95%` UB `1.65%`).
  - **Negative controls (`canonical` + `adversarial` + old & `175` fresh OCVS):** **`0/1,059` (`0.00%`; `95%` UB IID `0.28%`, source-cluster `1.07%`)**; plus `compound`: `0/60`, `real_gd`: `0/15` (`0/1,134` total non-Ellis, `0/175` fresh OCVS).
- **Real discovery search (`0` errors, exact frozen detector):** **`0/613`** primary `BWSB (G ≤ 18.0)` and **`0/884`** extended `G ≤ 18.5` candidates (all `20` near-misses passing Gates 1–3 with `Δχ² ≥ 25` had `red_chi2_G = 2.3–49.2` / `red_chi2_AL = 1.1–125.9` with unphysical `θE = 11–100 mas`, or lacked wing coverage).
- [Phase 19 report (PDF)](archives/v0.19.0/Phase19_REPORT.pdf) · [Markdown report](03_validation/phase19/report/Phase19_REPORT.md) · [Protocol](03_validation/phase19/PROTOCOL.md) · [Results JSON](archives/v0.19.0/Phase19_RESULTS.json) · [Lock](archives/v0.19.0/Phase19_LOCK.sha256) · [Archives & SHA-256 sums](archives/v0.19.0/)

## Phase 18 — Joint OGLE-IV + Gaia DR4 Brightening + Astrometric Wobble Search (28 December 2026)

**Real-data result: EXPLICIT NULL — `0 / 1,758` surviving Ellis wormhole candidates across real OGLE-IV + Gaia DR4 microlensing events (`1,556` `DISCOVERY` [`1,402` EWS 2014–2019 + `154` GD outer Bulge] + `202` `VAL_SKY_GD`), plus `0 / 108` real `OCVS` variable-star controls (`51` ECL + `57` LPV).** Exact one-sided 95% binomial upper bound on *detected* candidate rate: **`0.170%`** (`0.192%` `DISCOVERY`, `1.47%` `VAL_SKY_GD`, `2.74%` `OCVS`). **Blind `VAL_SKY` Technical Gate: `FAIL` (`6/8`)** — `0` false flags across all `2,424` synthetic non-Ellis trials and `310` real controls, but `0/606` locked synthetic Ellis recoveries and `1` logged error (`5882451358234169984/r5_ellis`). **No astrophysical discovery or population exclusion is claimed.** Historical Phases 1–17 (`v0.17.0`) frozen modules and NO-GO verdicts remain untouched.

- **Unbiased crossmatch (`3,357` OGLE-IV targets → `84/84` indexed Gaia DR4 async TAP chunks, `0` failed chunks; NOT restricted to `vari_microlensing`):** `2,200` unambiguous (`≤ 1.0″`, PM-propagated J2017.5→J2000.0, no bright neighbor `ΔG ≤ 2.0`), unique `source_id`, both epoch products, `astrometric_matched_transits ≥ 25` (`610` ambiguous, `415` `< 25` transits, `57` no match in `2″`, `40` outside `1″`, `35` duplicate). Only `434/2,200` (`19.7%`) were in `gaiadr4.vari_microlensing`.
- **Acquisition & lock (frozen in `03_validation/phase18/blind/LOCK.sha256` strictly prior to scoring):** `4,400/4,400` Gaia DR4 epoch CSVs (`0` failures) + `2,199/2,200` OGLE-IV I-band curves (`1` HTTP 404: `OGLE-GD-ECL-007292`); `1,866` eligible after ingest (`23` `AssertionError` `≤ 5` AGIS CCDs, `209` `failed_min_coverage`, `101` `gaia_too_few_transits`, `1` missing). FWER threshold (`α = 0.01`, `N_micro = 1,758`): `Δχ²_joint ≥ 25.0`.
- **Blind sky-disjoint `VAL_SKY` (`18° ≤ l ≤ 342°`, `3,340/3,340` locked trials, `3,340/3,340` `.npz` arrays bit-for-bit reconstructed `max_abs_err = 0.0`):**
  - Synthetic non-Ellis (`2,424` across 12 families incl. chromatic drift/spot, high-`piE`, extreme chromatic blend, `scan3`, `binary_lens_proxy`, `eclipse_dip_flare`, `multivisit_confound`): **`0 / 2,424`** (95% UB: `0.124%`/event, `1.472%`/cluster).
  - Real `OCVS` variable controls: **`0 / 51` ECL, `0 / 57` LPV** (`0 / 108`, 95% UB `2.736%`).
  - Real `VAL_SKY_GD` microlensing: **`0 / 202`** (95% UB `1.472%`).
  - Synthetic Ellis (`r4/r5/r6`, chromatic blending): **`0 / 606`** (`1` error). `462/606` failed `Δχ²_I ≥ 50` due to faint `GD` `σ_I = 8.8%` vs Gaia `σ_G = 1.85%` (median true OGLE `SNR² = 4.0` vs Gaia `103.0`) and `23%` in OGLE gaps/outside OGLE span; of `11` passing Stage 1, `9` were absorbed by `point_trend`'s quadratic baselines.
- **Real `DISCOVERY` (`1,556/1,556`, `0` errors):** `295/1,556` passed Gates 1–3 (`I` + `G` brightening + `AL` wobble; `60` in `vari_microlensing`), `208/295` favored `point`-lens, `37` failed `χ²/N ≤ 2.5` (crowded/variable/binary misfits, `red_chi2 = 2.3–91.2`), `48` had `0 < Δχ²_joint < 25`, `1` (`OGLE-2014-BLG-1798`) lacked its right wing in 2014 EWS `phot.dat`, and the **sole Stage-1 survivor (`OGLE-2016-BLG-0059` / `4064049685012894080`, `Δχ²_joint_point = +26.65`, `red_chi2 = 0.93/1.27/1.21`) was rejected by `point_trend` (`Δχ² = -54.84`, negative in all three channels: `I = -45.46`, `G = -8.65`, `AL = -0.73`).**
- **Post-lock read-only diagnostic (does NOT alter locked verdict):** `5882451358234169984/r5_ellis` hit `ValueError('missing AGIS CCDs for transit projection')` because `astrometry_transit.csv` includes selected transits with `0` `agis=True` CCDs; under a transit-level fallback (`ccd_df=None`), it passed all 8 gates (`PASS_ALL_GATES`, `Δχ²_pt_trend = +26.22`, `cv_point_trend_visit_gap = +9.64`, `lovo_joint_delta_point = +181.33`).
- [Phase 18 report (PDF)](03_validation/phase18/Phase18_Validation_And_Search_Report.pdf) · [Markdown report](03_validation/phase18/REPORT.md) · [Protocol](03_validation/phase18/PROTOCOL.md) · [Results JSON](03_validation/phase18/RESULTS.json) · [Post-lock diagnostics](03_validation/phase18/post_lock_diagnostics.json) · [Lock](03_validation/phase18/blind/LOCK.sha256) · [Archives & SHA-256 sums](archives/v0.18.0/)

## Phase 17 — trend-baseline predictive identifiability & sky-disjoint validation (28 December 2026)

**Status: Detector Technical Gate `PASS` (8/8); 10,000-Source Survey Scale-Up Gate `NO-GO` (1/4).** Unreviewed exploratory research — **no confirmed astrophysical wormhole or survey-wide exclusion is claimed.**

- **Root causes diagnosed & fixed (`02_code/phase17_identifiability.py`):**
  1. Phase 16's single residual false flag (`3096079956177547008/r4_point`) occurred because the `point` comparator was restricted to a constant `G` baseline (`mag >= 1`), so the real `SOLARLIKE` star's smooth ~1% quadratic dimming drift (`poly2` G-only `chi2` drops `63.71 -> 26.94` on the *uninjected* star) hijacked the joint `G+AL` fit away from the `AL` lensing signal while `Ellis` absorbed the dimming drift in its demagnification wings.
  2. The earlier Phase 17 boundary-flag prototype (`03_validation/phase16/boundary_development/`) conflated the interior rectilinear-motion limit `piE == 0` with artificial caps, discarding 34–37% of genuine Ellis recoveries (`63 -> 41` archive, `38 -> 24` `R01–R05`).
  3. **Fix:** strictly cascading from unchanged Phase 16 (never promotes rejections), add a leakage-free training-AL-only `point_trend` (`point_lens + quadratic G baseline`) visit-balanced 5-fold CV competitor with deterministic AL-only rectilinear multi-start and multi-`piE` seeding, enforcing the exact same `visit_gap > 1e-9` and `delete_best_gap > 1e-9` rule against Phase 16's constant-baseline Ellis predictions (zero newly tuned thresholds). Separate `pie_zero_limit` from `artificial_cap` and `t0_edge` as diagnostic metadata.
- **Pre-registered, hash-locked blind sky-disjoint validation (`Q01–Q06`, `>= 20.6 deg` from all prior cones):** `88/96` selected (`Q01` unclassified/classified TAP-aborted), `88/88` paired via ESA Gaia DR4 DataLink, `87/88` ingested (`48` stable, `19` unclassified, `20` classified; `1776482659281907712` ingest error logged), **`1,653/1,653` locked trials scored, `0` errors/unevaluable, `1,653/1,653` `.npz` arrays independently reconstructed, `200/200` P17 folds verified:**
  - **Ellis recoveries:** P13b `49` → P15R `47` → P16 `40` → **P17 `32/261` (`12.26%`, `80.0%` of P16; stable `23`, variable `9`; decades `r4=1, r5=18, r6=13`)**.
  - **Synthetic non-Ellis (incl. 4 new adversarial families `point_r4_quad_drift`, `point_r4_cubic_drift`, `point_r4_sin_spot`, `point_r5_high_piE`):** P13b `4` → P15R `1` → P16 `0` → **P17 `0/1,305`** (95% UB: `0.229%`/event, `3.385%`/cluster).
  - **Real uninjected Gaia DR4 (`Q01–Q06` `observed`):** **P17 `0/87`**.
- **Development replay (retrospective — NOT blind) + `R03/R04` completion:**
  - `archive` (`3,600`): Ellis P16 `63` → old boundary proto `41` → **P17 `54/360`**; non-Ellis `1` → **`0/3,240`** (`3096079956177547008/r4_point` rejected: `visit_gap = -8.045`, `delete_best_gap = -8.349`).
  - `R06` (`210`): Ellis `7` → `6` → **P17 `6/45`**; non-Ellis **`0/165`**.
  - `R01–R05` (`910`): Ellis `38` → `24` → **P17 `29/195`**; non-Ellis **`0/715`**.
  - All 4 historical witnesses (`F28` BIC `-108.64`, both Phase 15R multivisit witnesses, Phase 16 `3096079956177547008/r4_point`) rejected.
  - Completed retrieval of all `10/10` previously timed-out `R03/R04` `epoch_astrometry` files (completing `90/90` `phase16_fresh` sources); uninjected real scoring: **`0/90` flags, `0` errors**.
- **Why 10,000-source Survey Gate stays `NO-GO` (1/4):** `1,231` disjoint uninjected real zero-flag Gaia DR4 sources (`1,054` `v0.13.0` + `90` `phase16_fresh`/addendum + `87` `Q01–Q06`) give exact one-sided 95% upper bound **`0.243%`**, vs `< 0.1%` requiring `N >= 2,995` independent real zero-flag controls. Original Antigravity Phase 15 A/B (`4700349128558770560`) was checked across repo, GitHub, Drive, and Gmail and remains externally unavailable.
- [Phase 17 report (PDF)](03_validation/phase17/Phase17_Validation_Report.pdf) · [Markdown report](03_validation/phase17/REPORT.md) · [Protocol](03_validation/phase17/PROTOCOL.md) · [Results JSON](03_validation/phase17/RESULTS.json) · [Summary CSV](03_validation/phase17/summary.csv) · [Artefact manifest](03_validation/phase17/ARTEFACT_MANIFEST_v0.17.0.json) · [Raw data, scores, arrays & SHA-256 sums](archives/v0.17.0/) · [Reproduction guide](docs/REPRODUCTION.md)

## Phase 16 — conditional predictive identifiability and abstention (28 December 2026)

**Status: 3,600/3,600 locked archive trials completed; technical gate NO-GO (6/7), survey NO-GO.** Both known Phase 15R multivisit failures abstain on retrospective replay (46/50 earlier Ellis recoveries retained). This is a new frozen draw experiment, not a fresh all-sky hunt. No discovery claim.

- **120 archived cadence backgrounds** (40 stable transfers and 80 variables with no prior draw ID in the locally available archives); independent new draws. No overlap with Phase 14/15R cohort IDs. No threshold tuning after scoring.
- **Ellis recovery:** P13b 71/360 → P15R 68/360 → Phase 16 **63/360 (17.50%)**. **Conventional flags:** P13b 5/3240 → P15R 2/3240 → Phase 16 **1/3240 (0.03%)**. 0 errors/unevaluable; 3,600 exact injection arrays independently reconstructed. Conditional visit-balanced point and tied conventional morphology; require positive predictive gap both with and without the most supportive visit.
- **Separate fresh pilot:** 90 selected disjoint catalogue targets; 80 paired/ingested (50 stable, 30 variable); 1,120/1,260 originally intended trials (1,120/1,120 eligible) scored; Ellis **45/240 (18.75%)**, conventional **0/880**. Unpaired selected sources are missing, not negatives; never pool with archive transfer.
- **Residual failure:** canonical point injection on SOLARLIKE variable source `3096079956177547008/r4_point`, all five fitted point comparators at boundaries; oracle true point displacement predicts held-out AL better than Ellis. A 65,536-sample truth-independent training search did not remove the candidate. See post-lock failure analysis.
- **Separate Phase 17 development candidate (not the Phase 16 detector):** boundary-identifiability abstention, frozen before inspecting R01–R05 outcomes (underlying P16 computation had started). Retrospective archive Ellis **41/360**, conventional **0/3240**; R06 **6/45** and **0/165**. Secondary fresh R01–R05 exploratory gate **PASS**: Ellis **24/195**, conventional **0/715**. These are developmental and secondary transfer results, not a newly blinded validation, and do not revise Phase 16 NO-GO. Original Antigravity A/B evidence remains missing and independent representative source-level specificity is not established. No 10,000-source hunt.
- [Scientific report (PDF)](03_validation/phase16/Phase16_Validation_Report.pdf) · [Phase 16 report](03_validation/phase16/REPORT.md) · [Protocol](03_validation/phase16/PROTOCOL.md) · [Results JSON](03_validation/phase16/RESULTS.json) · [Fresh pilot](03_validation/phase16/fresh/REPORT.md) · [Failure diagnosis](03_validation/phase16/diagnostics/REPORT.md) · [Phase 17 development report](03_validation/phase16/boundary_development/REPORT.md) · [Survey readiness and next steps](03_validation/phase16/NEXT_FIX.md) · [Raw data, scores, arrays and archive hashes](archives/v0.16.0/)

## Phase 15R — reconstructed composite-veto stress replication (28 December 2026)

**Status: 3,120/3,120 locked events scored; NO-GO for scale-up.** Independent replacement, not the inaccessible Antigravity Phase 15 A/B. No discovery or survey-wide exclusion claim.

- Locked Phase 13b + full-data joint point + scan harmonic (AL k=2/3) and asymmetric smooth BIC veto; no threshold adjustment after scoring. Archived Phase 14 compound witness vetoed (BIC margin -108.64).
- **120 archival classified/unclassified variable-background Gaia cadences**, excluded from locally archived prior injection lists. Fresh stable catalogue requests failed, so the locked replacement stress cohort is not a fresh independent sky sample.
- **Ellis recovery:** P13b 54/360 (15.00%) → P15R **50/360 (13.89%)**; 4 lost. Retrospective old Phase 14 recovery: 36/96 vs 37/96.
- **Synthetic non-Ellis flags:** P13b 3/2760 → P15R **2/2760 (0.07%)**. Event-level one-sided 95% upper limit 0.23% (descriptive IID). Source-cluster upper limit 5.15%; not survey-wide specificity. 0 errors/unevaluable. 3,120 injection arrays reconstructed and checked.
- **NO-GO**: original A multivisit failure is not independently verified; replacement B has unresolved conventional ambiguity and sensitivity loss; the 10,000-source hunt is not authorized by the locked scientific gate.
- [Technical report (PDF)](03_validation/phase15/Phase15R_Validation_Report.pdf) · [Report and gate](03_validation/phase15/REPORT.md) · [Locked protocol](03_validation/phase15/PROTOCOL.md) · [Results JSON](03_validation/phase15/RESULTS.json) · [Control family results](03_validation/phase15/summary.csv) · [Phase 16 development proposal](03_validation/phase15/NEXT_FIX.md) · [Exact raw cadences, individual scores, injection arrays, prediction evidence and archive manifests](archives/v0.15.0-r/)

## Phase 14 — Complete prospective transfer (`F33–F36`) & source-disjoint nuisance / compound stress calibration (`F25–F32`) (28 December 2026)

**Status: Complete; `NO-GO for scale-up` per locked [`PROTOCOL.md`](03_validation/phase14/PROTOCOL.md) §C.** Unreviewed exploratory research — **no confirmed astrophysical wormhole or survey-wide exclusion is claimed.**

- **Independent verification of Phase 13b leakage fix:** Witness test (`5330615371426028416/scan_correlated_0`) confirmed old Phase 13 leaked held-out AL (`2.954 mas` point / `4.261 mas` Ellis max shift), while training-only `P13b` shifted by **`0.0 mas`** across all three models (`phase10/12/13/13b` tests all passed).
- **Part A — Prospective `F33–F36` complete (`32/32` sky-disjoint cadences, `448/448` events, `0` errors):** `P13b` Ellis **`37/96` (`38.54%`, `strict = 37/96`)** vs. `P12b` **`24/96` (`25.00%`)** (**`+13.54 pp`**, `10,000`-draw paired cluster-bootstrap 95% CI **`[+8.33, +19.79] pp`**, `P(Δ>0) = 1.0000`), **`0/352` non-Ellis** (`95%` UB: `0.85%`/event, `8.94%`/cluster), **`0/32` real unlabeled flags**.
- **Part B — Source-disjoint `F25–F32` calibration (`68` cadences, `884/884` events, `884/884` `.npz` reconstructed `max_abs_err = 0.0`):** Canonical **`0/528` stable** (`95%` UB: `0.57%`/event, `6.05%`/cluster) and **`0/220` variable stress** (`1.35%`/event); compound stress **`0/40` variable stress** and **`1/96` stable flag** (`6870374826518906240`, `F28`, `point_plus_scan`, where Ellis inflated `tE` `178.9 → 417.4 d` and `θE` `16.0 → 68.6 mas` to soak up a `0.904 mas` 3rd-AL-harmonic systematic).
- **Gate (`4/6` passed):** `NO-GO for scale-up` due to `1/96` stable compound `point_plus_scan` false flag and `< 0.1%` iid FP bound requiring `≥ 2,995` independent zero-flag units.
- [Phase 14 report](04_results/Phase14_Prospective_And_Nuisance_Report.md) · [Verification JSON](03_validation/phase14/verification.json) · [Locked protocol](03_validation/phase14/PROTOCOL.md) · [Phase 14 archives & SHA-256 sums](archives/v0.14.0/)

## Phase 13b — corrective cross-validation (28 December 2026)

**Retrospective correction complete; independent prospective pilot partially completed (10/32 complete epoch pairs).** The full-data AGIS warm start used by Phase 13 leaked excluded AL values into its conditional predictive fits. P13b uses only training AL and all allowed quality G photometry for fold fitting and sign selection. The published v0.13.0 release and original frozen modules remain unchanged.

- Corrected replay: **88/363 Ellis recoveries (24.24%), 0/1,331 non-Ellis flags**; previous P13 also 88/363 and P12b 56/363. Paired cluster-bootstrap improvement vs P12b +8.82 pp (95% CI +5.79 to +12.12 pp). One recovery lost, one gained; all 88 pass strict complete-ablation coverage.
- All 189 CV-eligible records refitted; 2,559 unchanged upstream failures carried from immutable scores. 0 errors/unevaluable; 0/1,054 real-source flags. All 1,694 injections independently regenerated and all 9,205 archived file checksums matched.
- [Corrective report (PDF)](04_results/Phase13b_Corrective_Audit.pdf) · [Detailed methods and findings](04_results/Phase13b_Corrective_Audit.md) · [Phase 13b evidence archive](archives/v0.13.1/Phase13b_Retrospective_Evidence.zip) · [Locked protocol](03_validation/phase13b/PROTOCOL.md)
- Genuinely new F33–F36: 32/32 catalogue targets and photometry, 10/32 complete astrometry/photometry pairs, 140/140 simulations on completed cadences, **13/30 Ellis vs 9/30 P12b, 0/110 non-Ellis**, 0/10 real flags. Paired cluster bootstrap +13.33 pp (95% CI +3.33 to +23.33 pp). 22 missing astrometry products are untested. A separate transfer on 16 earlier real-hunt cadences with new injections completed 224/224, 5/48 Ellis vs 4/48 P12b, 0/176 non-Ellis. All 364 new injection arrays independently reconstructed.
- [Prospective and archived transfer report (PDF)](04_results/Phase13b_Independent_Transfer_Report.pdf) · [Transfer findings (Markdown)](04_results/Phase13b_Independent_Transfer_Report.md) · [Complete Phase 13b archives and SHA-256 manifests](archives/v0.13.1/).
- **NO-GO for survey scale-up:** complete the 22 missing epoch astrometry products under the frozen design. Retrospective replay is not blind validation; transfer is a partial prospective pilot, not astrophysical discovery or survey-wide exclusion.


**Research status (27 December 2026):** Unreviewed exploratory research. **No confirmed astrophysical wormhole or survey-level exclusion is claimed.**

- **Phase 13 (COMPLETE — sensitivity upgrade, blind `F13–F24` validation, and `F25–F32` Gaia DR4 hunt):** Locked `P13` (27 frozen modules, `PROTOCOL.md` SHA-256 `923a7ccadfecb9594e3bffbb3c604f532e4a367afd0703d41374d96dec29ec9e`) adds the `UltraWide` fitter (`tE ≤ 3000 d`, `θE ≤ 100 mas`), AGIS-only `quality_absolute_pass`, `g_imp ≥ 9`, warm-started 5-fold visit CV, and scaled `scan_harmonic` / vectorized `smooth` competitors — hashed strictly before `F19–F24` holdout and `F25–F32` hunt scoring:
  - **Untouched Blind Holdouts (`1,694` events, `121` fresh cadences: `F13–F18` + `F19–F24`):** Ellis recall `P12b 56/363 (15.43%)` → **`P13 88/363 (24.24%)`** (**`+57.1%` relative / `+8.82 pp`**, paired cluster-bootstrap 95% CI `[+5.79, +12.12] pp`, `P(Δ>0)=1.0000`), passing the pre-registered `F19–F24` `Go` check (`29/144` vs `20/144`, `+6.25 pp`, CI `[+1.39, +11.81] pp`, `0/528` FP). Non-Ellis FP: **`0 / 1,331` (0.00%)** (descriptive 95% UB: `0.225%`/event, `2.45%`/cluster).
  - **Galactic Selection Efficiency (`n = 121` cadences / decade):** `10⁴–10⁵ km`: `3.3%` (`6.6%|vis`), `10⁵–10⁶ km`: **`42.1%` (`48.0%|vis`)**, `10⁶–10⁷ km`: **`27.3%` (`28.9%|vis`)**.
  - **Real Gaia DR4 (`1,054` unique scored across `F25–F32` hunt [`268`], `F20–F24` holdout [`133`], and re-scored `pilot`–`phase12` [`653`]):** `18` `P13_UW+Orbit` triggers cleanly rejected, **`P13: 0 / 1,054`** (`0` errors, `0` unevaluable).
- **Phase 12 & Phase 12b (COMPLETE — blind disjoint `F13–F18` holdout + Galactic selection function):** Locked `P12` (22 modules) and scaled-smooth addendum `P12b` (24 modules) were hashed prior to querying `F13–F18` (`170` scored real Gaia DR4 sources; `1,022/1,022` Galactic-prior holdout events across `73` new stable cadences with `100%` `gaiadr4.ap_xp` `distance_gspphot` and `radius_gspphot` posteriors):
  - **Holdout Ellis:** P10 `39` → P12 `36` → **P12b `36 / 219` (16.44%)** (`−1.37 pp` vs P10; `0.00 pp` extra loss vs P12; `10⁴–10⁵`: 0.0%, `10⁵–10⁶`: **30.1%**, `10⁶–10⁷`: 19.2% / **54.5% in-bounds**).
  - **Holdout Non-Ellis:** P8 `5` → P9 `2` → P10 `1` → P12 `1` → **P12b `0 / 803` (0.00%)**, including **`0/73`** on out-of-distribution DPAC-like 3rd-AL-harmonic `scan_correlated_h3` (descriptive 95% upper bound `0.37%`/event, `4.02%`/cluster).
  - **Real Gaia DR4 (`F13–F18`, `170` scored of `188` selected):** Orig `4`, Expanded+orbit `1`, P8/P9/P10/**P12**/**P12b**: **`0 / 170`**.
- **Phase 11 (COMPLETE — `2,048/2,048` calibration + `448/448` transfer + `165` scored Gaia DR4 sources):** Locked Phase 10 detector evaluated unchanged across 8 nuisance families and 4 new sky cones (F9–F12).
- **Phase 15R:** see current results above. Phase 16 development and genuinely independent stable/variable validation must precede scaling.

## Key Documents
- [Phase 14 prospective completion & nuisance calibration report](04_results/Phase14_Prospective_And_Nuisance_Report.md) | [Phase 14 verification](03_validation/phase14/verification.json) | [Phase 14 protocol](03_validation/phase14/PROTOCOL.md) | [Phase 14 archives](archives/v0.14.0/)
- [Phase 13 sensitivity upgrade & Gaia hunt report](04_results/Week13_Sensitivity_And_Gaia_Hunt_Report.md) | [Phase 13 audit](03_validation/phase13/verification.json) | [Phase 13 protocol](03_validation/phase13/PROTOCOL.md) | [Frozen hashes](03_validation/phase13/frozen_code.json) | [Summary CSVs](03_validation/phase13/)
- [Phase 12 holdout & Galactic selection function report](04_results/Week12_Holdout_And_Selection_Function_Report.md) | [Holdout audit](03_validation/phase12/verification.json) | [Holdout CSVs](03_validation/phase12/holdout/)
- [Phase 12 locked protocol](03_validation/phase12/PROTOCOL.md) | [Phase 12b addendum](03_validation/phase12/ADDENDUM_P12B.md) | [Dev eval report](03_validation/phase12/DEV_EVAL_REPORT.md) | [Frozen hashes](03_validation/phase12/p12b_frozen_code.json)
- [Phase 11 scientific supplement (PDF)](04_results/Ellis_Wormhole_Phase11_Scientific_Supplement.pdf) | [Markdown report](04_results/Week11_Large_Scale_Calibration_Report.md) | [Verification audit](03_validation/phase11/verification.json) | [Completion note](03_validation/phase11/RESOURCE_CHECKPOINT.md)
- [Phase 10 scientific supplement (PDF)](04_results/Ellis_Wormhole_Phase10_Scientific_Supplement.pdf) | [Report](04_results/Week10_Predictive_Influence_Validation_Report.md) | [Archive manifest (`v0.10.0`)](PHASE10_ARCHIVE_MANIFEST.json)
- [Scientific working manuscript (Phases 1–9 PDF)](05_manuscript/Ellis_Wormhole_Gaia_DR4_Scientific_Manuscript.pdf) | [Editable source](05_manuscript/manuscript.md)
- [Historical Phases 1–10 checkpoint & reproduction guide](docs/CHECKPOINT_HISTORY.md)
- [All phase reports & figures](04_results/) | [Analysis code](02_code/) | [Releases & full raw archives](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/releases)

## Phase 11 Completed Results Summary
All Phase 10 detector modules (20 frozen files) and locked thresholds remained unchanged.

| Cohort | Planned / Scored | Source clusters | Ellis (P8 → P9 → P10) | Non-Ellis (P8 → P9 → P10) |
| --- | --- | --- | --- | --- |
| Calibration (reused cadences) | 2,048 / 2,048 (complete) | 64 | 27 → 43 → **40** / 256 (15.6%) | 15 → 26 → **17** / 1,792 (0.95%) |
| Transfer (new stable cadences) | 448 / 448 (complete) | 56 | 13 → 17 → **16** / 112 (14.3%) | 2 → 2 → **1** / 336 (0.30%) |
| Prospective Gaia DR4 (F9–F12) | 196 req → 187 sel → 165 scored | 165 | — | Orig: 2, Wide+Orbit: 0, P9: 0, P10: **0** |

### Surviving Phase 10 False-Flag Modes (18 total: 17 calibration + 1 transfer)
Completing the final 855 calibration events revealed 7 additional P10 false flags, including 1 `double_visit_artifact` survivor:
- **`multivisit_confound`:** 8 / 192 calibration (P9: 9 → P10: 8); 0 / 56 transfer.
- **`visit_artifact`:** 4 / 192 calibration (P9: 10 → P10: 4); post-hoc oracle confirms P10 missed the true corrupted visit in all 4 survivors (`oracle_wide_delta = 0.21–7.96`).
- **`scan_correlated`:** 4 / 192 calibration (P9: 5 → P10: 4) + 1 / 56 transfer (P9: 2 → P10: 1); 2nd-harmonic scan competitor beats Ellis on all 5 survivors (`Δχ² = −16.2` to `−277.2`).
- **`double_visit_artifact`:** 1 / 192 calibration (P9: 2 → P10: 1); oracle removal of both corrupted visits drops `wide_delta` to `0.35`.
- **Zero survivors** for `point` (0/368), `aperiodic_blend` (0/192), `eclipse_blend` (0/192), `eccentric_binary` (0/248), and `variable_blend_point` (0/248).

### Prospective Gaia DR4 Search (F9–F12)
187/196 targets selected (`F10 classified`: 0/9); 165 paired and scored (22 missing one epoch product: 10 photometry, 12 astrometry). The two original-only flags (`5332132220734555136`, `5003416142817303040`) have poor absolute fits, near-bound `thetaE`, and fail wide deletion-refit. Missing sources are not counted as negatives.

## Release Archives & Full Reproducibility (`v0.9.0` → `v0.13.0`)
The repository stores code, protocols, reports, figures, PDFs, and summary tables; full raw Gaia DR4 epoch pairs, DataLink batches, derived tables, individual simulation score tables, `.npz` injection/evidence arrays, and per-source shards are preserved with SHA-256 checksums across [GitHub Releases](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/releases) and [`archives/v0.13.0/`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/tree/v0.13.0/archives/v0.13.0).

- **Baseline through Phase 11 checkpoint (`1,193/2,048`):** [`v0.11.0`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/releases/tag/v0.11.0) (`11,823` files; split into `.part01` and `.part02`, see [`PHASE11_ARCHIVE_MANIFEST.json`](PHASE11_ARCHIVE_MANIFEST.json); parent [`v0.10.0`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/releases/tag/v0.10.0)).
- **Complete post-`v0.11.0` archive (`9,205` entries, `436.99 MB` uncompressed / `166.38 MB` compressed, `2,548` `.npz` files):** [`v0.13.0`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/releases/tag/v0.13.0) ([`PHASE13_ARCHIVE_MANIFEST.json`](PHASE13_ARCHIVE_MANIFEST.json), [`SHA256SUMS_v0.13.0.txt`](SHA256SUMS_v0.13.0.txt), [`Phase13_Archive_Reconstruction.txt`](Phase13_Archive_Reconstruction.txt)). Because `uploads.github.com` returned `HTTP 401` on the remote publishing proxy while `github.com` and `api.github.com` worked, all 5 ZIPs (max `59.66 MB`) and `v0.13.0_file_manifest.csv.gz` are committed verbatim under `archives/v0.13.0/` at tag `v0.13.0` (and automatically included in the `v0.13.0` release source archive).

| `v0.13.0` Archive File (`archives/v0.13.0/`) | Files (`.npz`) | Size | SHA-256 (first 16) | Contents (extracted under `Ellis_Wormhole/` or `workspace_extras/`) |
| --- | ---: | ---: | --- | --- |
| [`Phase11_Completion_Delta_v0.13.0.zip`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/raw/v0.13.0/archives/v0.13.0/Phase11_Completion_Delta_v0.13.0.zip) | 1,311 (854) | 13.49 MB | `d868353966666d49` | `51` updated + `1,260` new Phase 11 completion files (`03_validation/phase11/calibration/injection_scores.csv` [`2,048` rows], `injections/*.npz`, `evidence/`, updated Phase 11 diagnostics/figures/PDF). |
| [`Phase12_12b_Raw_And_Holdout_v0.13.0.zip`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/raw/v0.13.0/archives/v0.13.0/Phase12_12b_Raw_And_Holdout_v0.13.0.zip) | 2,690 (1,022) | 56.91 MB | `bef0c0750dd0a776` | `F13–F18` raw Gaia DR4 (`01_data/phase12/{raw,derived,batches,catalogue,sample.csv}`), `03_validation/phase12_holdout/sim/{injection_scores.csv [1,022 rows],injections/*.npz,evidence/,shards/}`, `real/scores.csv` (`170` rows), protocols, dev CSVs, figures. |
| [`Phase13_Blind_Holdout_F19_F24_v0.13.0.zip`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/raw/v0.13.0/archives/v0.13.0/Phase13_Blind_Holdout_F19_F24_v0.13.0.zip) | 2,282 (672) | 35.36 MB | `b77257728a56e9db` | `F19–F24` raw Gaia DR4 (`01_data/phase13_holdout/{raw,derived,batches,catalogue,sample.csv}`), `03_validation/phase13_holdout/sim/{injection_scores.csv [672 rows],injections/*.npz,evidence/,shards/}`, `real/scores.csv` (`133` rows), and `03_validation/phase13_on_p12/{scores.csv [1,022 rows],sim_shards/,evidence/}`. |
| [`Phase13_Real_Gaia_Hunt_F25_F32_v0.13.0.zip`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/raw/v0.13.0/archives/v0.13.0/Phase13_Real_Gaia_Hunt_F25_F32_v0.13.0.zip) | 2,452 (0) | 59.66 MB | `aaddfe07cd4c91e8` | `F25–F32` raw Gaia DR4 (`01_data/phase13_hunt/{raw,derived,batches,catalogue,sample.csv}`), `03_validation/phase13_hunt/real/{scores.csv [268 rows],shards/,evidence/}`, and `03_validation/phase13_on_existing_real/shards/*.json` (`654` JSONs = `653` valid + excluded `3095656369325529600`). |
| [`Phase12_13_Dev_Prototypes_And_Scripts_v0.13.0.zip`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/raw/v0.13.0/archives/v0.13.0/Phase12_13_Dev_Prototypes_And_Scripts_v0.13.0.zip) | 470 (0) | 0.98 MB | `8b0d25095da1eb4e` | `workspace_extras/{p13_dev,phase12_dev,phase12_l2vo,*.py,phase12b_dev_check.csv,verify_cache.json}` plus current `02_code/`, `03_validation/phase13/`, Phase 13 reports & figures. |
| [`v0.13.0_file_manifest.csv.gz`](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/raw/v0.13.0/archives/v0.13.0/v0.13.0_file_manifest.csv.gz) | 9,205 rows | 0.46 MB | `dd44a96a0f4fd3d6` | Per-file SHA-256 and byte-size manifest of every archived entry across all 5 `v0.13.0` ZIPs. |

**Reconstruction:** Reconstruct `v0.11.0` first, verify `sha256sum -c SHA256SUMS_v0.13.0.txt` from the repo root, then extract the 5 `v0.13.0` ZIPs with `unzip -o` in the order listed in [`Phase13_Archive_Reconstruction.txt`](Phase13_Archive_Reconstruction.txt) so the `51` updated Phase 11 completion files cleanly overwrite their `v0.11.0` checkpoint versions.
- **Known archive caveats:** (1) `03_validation/phase13_on_existing_real/scores.csv` (`318` rows) only contains the second batch invocation; `shards/*.json` (`654` files, `653` valid excluding `too_few_transits` source `3095656369325529600`) is the authoritative record used by `02_code/phase13_verify_and_report.py`. (2) `01_data/phase13_hunt/sample.csv` omits `ap_xp` columns (not needed for real scoring). (3) `6` Phase 11 calibration `.npz` arrays differ from `v0.11.0` because those clusters were completed when finishing calibration to `2,048/2,048`; `Phase11_Completion_Delta_v0.13.0.zip` holds the final versions matching `injection_scores.csv`.

## Verification & Smoke Tests
Run local smoke tests without the full raw archive:
```bash
python -m pip install -r 02_code/requirements.txt pytest
python -m compileall -q 02_code 05_manuscript
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase10_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase12_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase13_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase15_tests.py
```
These checks also run via [`.github/workflows/smoke-tests.yml`](.github/workflows/smoke-tests.yml).

## Repository Layout
- `01_data/` — Sample selection tables (full raw/derived epochs, batches, and catalogues live in release archives).
- `02_code/` — Analysis pipeline, frozen Phase 1–13 detectors, blind validation, Gaia hunt scripts, and `repro_helpers/` auxiliary runners.
- `03_validation/` — Locked protocols, SHA-256 manifests, verification JSONs, and summary CSVs (individual simulation scores, shards, and `.npz` arrays live in release archives).
- `04_results/` — Phase reports, figures, and Phase 10/11 scientific supplement PDFs.
- `05_manuscript/` — Working manuscript (Phases 1–9), synthesis figures, and PDF builder.
- `docs/` — Archived historical checkpoint & reproduction notes (`CHECKPOINT_HISTORY.md`).
- `PHASE10_ARCHIVE_MANIFEST.json`, `PHASE11_ARCHIVE_MANIFEST.json`, `PHASE13_ARCHIVE_MANIFEST.json`, `SHA256SUMS_v0.13.0.txt`, `Phase13_Archive_Reconstruction.txt` — Release asset manifests, checksums, and reconstruction steps.

## Caveats, Credits & Licensing
- **Statistical scope:** Repeated draws on the same 64 cadences are correlated; Clopper–Pearson bounds are descriptive, not survey-wide false-positive estimates. Bounding an independent false-alarm rate below `0.1%` at 95% confidence with zero flags requires `N ≥ 2,995` independent trials (`29,956` for `0.01%`).
- **Data credit:** ESA/Gaia/DPAC — [Gaia DR4 credit and citation instructions](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/).
- **Pending before external submission:** Authorship, affiliations, contributor statements, and source-code `LICENSE` must be confirmed by the project owner.
