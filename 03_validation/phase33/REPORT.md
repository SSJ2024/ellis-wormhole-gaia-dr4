# Phase 33 — northern bulk scaling and one-shot real search

**Status: complete within the frozen protocol cap. Survey-ready: NO. Detection claim: FALSE. No candidate survived.**

## Scope and commissioning diagnosis

The frozen domain has 20 northern cones at Galactic b=+14°, l=41°–79°; parent rows must satisfy 40°≤l≤80°, 13.6°≤b≤14.4°, and declination >+10°. Each enrolled star has 99 fixed source-windows. Gaia DR4 DataLink AL/G epoch requests are batched. ZTF DR zg/zr/zi normal acquisition uses public indexed HATS/parquet, with bounded CGI exact-object recovery. Cohort, cadence, Detector v5, Stage C gate, and Stage D thresholds stayed frozen.

There were two commissioning failures. First, a nested workflow heredoc parsing error stopped one retry before HATS ran; it made no new measurements. Second, the original per-object ZTF CGI path was slow and unreliable: Gaia AL/G receipts were 100/100, ZTF clean receipts 48/100, 51/100 transport errors and one no-match. It yielded 305 joint-rich windows and 599 band-window rows, with 0 qualifying zi windows, so Stage C correctly stopped before scoring any trial.

The transport repair moved routine ZTF acquisition to indexed HATS/parquet with bounded exact-object recovery and kept Gaia retrieval batched. Successful commissioning run 52697801601 returned Gaia AL/G 100/100 and clean ZTF 99/100 with 0 HTTP errors. It yielded 723 joint-rich windows and 1,456 band-window rows (zg 699, zr 669, zi 88); 79/100 stars passed the unchanged cadence requirements. Access recovered; real cadence and no-match cases still limit qualification. No thresholds were relaxed.

## Blind validation before real scoring

Run 52697801601 used 12 distinct locked timing witnesses; arrays and draws were hash-locked before scoring. The 260 preregistered trials yielded:

| Synthetic subset | Found / total | Missed / clean | Errors |
| --- | ---: | ---: | ---: |
| Non-ideal Ellis-like injections | 117 / 144 | 27 | 0 |
| Bright theta 4 and 10 | 44 / 48 | 4 | 0 |
| Bright theta 4 | 20 / 24 | 4 | 0 |
| Bright theta 10 | 24 / 24 | 0 | 0 |
| Bright theta 1 | 10 / 24 | 14 | 0 |
| Bright theta 2 | 19 / 24 | 5 | 0 |
| Isolated blend injections | 22 / 24 | 2 | 0 |
| Physical dim wing (reported, not a gate) | 22 / 24 | 2 | 0 |
| Negative controls | 0 / 112 false alarms | 112 / 112 clean | 0 |
| Ideal Ellis sanity controls | 4 / 4 | 0 | 0 |

The frozen gate passed with 0/260 errors. Negative controls include null, point, smooth bump, compound, and non-AGIS glitch cases. Synthetic arrays and scores are retained in the commissioning archive.

## Acquisition and exact denominators

All commissioning and eleven expansion batches cover the fixed domain. Gaia AL/G acquisition succeeded for **1,160/1,160** enrolled sources. ZTF clean exact-object data returned for **1,153/1,160**; **7/1,160** had no clean object match and there were **0 HTTP/transport errors** in successful bulk runs.

| Measure | Exact count |
| --- | ---: |
| Enrolled Phase 33 stars | 1,160 |
| Fixed source-windows (99 per star) | 114,840 |
| Unique joint-rich windows | 9,480 |
| Qualifying window-band jobs | 18,942 (zg 9,131; zr 8,686; zi 1,125) |
| Frozen cadence-qualified stars | 1,023 |
| Fully searched stars | 1,023 / 1,023 qualified |
| Sealed, not scored | 137 / 1,160 enrolled |
| Full-curve jobs evaluated | 2,235 / 2,235 |
| Window jobs evaluated | 18,942 / 18,942 |
| Fit errors / flags | 0 / 0 |

A star counted as searched only after all its locked full-curve and window jobs completed. The 137 cadence-sealed stars were not scored. Job ledgers retain raw receipts, source-specific views, locks, scores, logs, and SHA-256 manifests.

Separate, non-gating diagnostics across completed stars: RUWE >1.4, 20; RUWE unavailable, 56; NSS multiplicity, 59; classify_astrometric_excess binary flags, 42. These overlap and none gated selection. Gaia all_source_flags and nss_multiplicity were queried separately to avoid ESA TAP join timeouts. P32 sealed 63/160 and P30/31 sealed 5/120 remained sealed.

## Real result and scope ceiling

Frozen Detector v5 returned **0/1,023 Phase 33 candidate stars**. The disjoint Phase 31/32 baseline remains **0/212**, so combined: **0/1,235 fully searched stars**. The one-sided 95% IID upper bound is about 0.2423% for this selected combined sample; it is not a physical wormhole abundance bound.

The frozen Phase 33 cap is 2,900 enrollments, with no outcome-based replacement. Since 137 are sealed, at most 2,763 Phase 33 stars can complete under this protocol. With the 212 prior stars the hard combined maximum is **2,975**, 20 below 2,995. Phase 33 closes here rather than extending enrollment after observing outcomes. Reaching 2,995 requires a new prospective protocol and locked sample.

**Plain result:** simulated non-ideal Ellis found 117/144, missed 27; false alarms 0/112; errors 0/260. Real: 0/1,023 Phase 33 and 0/1,235 combined. No candidate, survey-ready NO, no wormhole claim.

The repository contains all batch locks, manifests, raw receipt inventories, scores, diagnostics, logs, and progress. GitHub’s artifact API showed non-empty result and sealed artifacts for each of the 12 successful runs. The v0.33.0 release workflow packages those pairs, tracked Phase 33 data/provenance, source/workflows, report, ledger, figure, and a checksum manifest.

- [Protocol](PROTOCOL.md)
- [Closure handover](NEXT_STEPS.md)
- [Cumulative progress ledger](expansion/PROGRESS_SUMMARY.json)
- [Summary figure](results/phase33_summary.svg)
