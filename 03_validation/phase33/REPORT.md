# Phase 33 — northern bulk scaling and one-shot real search

**Status: closed at the frozen 2,900-enrolment cap. Survey-ready: NO. No surviving candidate. No discovery claim.**

## Scope and commissioning diagnosis

The preregistered domain is 20 northern cones at Galactic b=+14°, l=41°–79°; parent rows satisfy 40°≤l≤80°, 13.6°≤b≤14.4°, and declination >+10°. Each enrolled source has 99 fixed windows. Thresholds, cadence rules, Detector v5, and the Stage C validation gate remained unchanged.

The low initial yield came from the acquisition route. Direct per-object ZTF CGI calls were slow and unreliable: the first commissioning attempt got Gaia AL/G 100/100, but only 48/100 clean ZTF receipts, with 51 transport errors and one no-match. It produced 305 joint-rich windows and 599 window-band rows, including no qualifying zi windows. Separately, one nested workflow heredoc parse error stopped a retry before HATS acquisition ran.

The repair moved routine ZTF acquisition to indexed IRSA HATS/parquet with bounded exact-object recovery and kept Gaia DR4 AL/G epoch acquisition batched through DataLink. The successful commissioning run 52697801601 returned Gaia AL/G 100/100, clean ZTF 99/100, and zero HTTP errors. It yielded 723 joint-rich windows and 1,456 window-band jobs (zg 699, zr 669, zi 88); 79/100 stars qualified. The acquisition change recovered access; it did not relax the scientific gates.

## Blind validation before real scoring

The hash-locked Stage C gate ran before real-star scoring and was reused unchanged. It had 260 trials and zero errors.

| Synthetic subset | Found / total | Missed or clean | Errors |
| --- | ---: | ---: | ---: |
| Non-ideal Ellis-like injections | 117 / 144 found | 27 missed | 0 |
| Bright theta 4 and 10 | 44 / 48 found | 4 missed | 0 |
| Bright theta 4 | 20 / 24 found | 4 missed | 0 |
| Bright theta 10 | 24 / 24 found | 0 missed | 0 |
| Bright theta 1 | 10 / 24 found | 14 missed | 0 |
| Bright theta 2 | 19 / 24 found | 5 missed | 0 |
| Isolated blend injections | 22 / 24 found | 2 missed | 0 |
| Physical dim wing, reported and not a gate | 22 / 24 found | 2 missed | 0 |
| Negative controls | 0 / 112 false alarms | 112 / 112 clean | 0 |
| Ideal Ellis controls | 4 / 4 found | 0 missed | 0 |

The validation gate passed. No thresholds were changed in response to real-sky results.

## Acquisition and exact denominators

The commissioning cohort and 29 expansion batches enrolled **2,900** stars, exhausting the frozen cap. The final transport ledger shows Gaia AL receipts for **2,899/2,900**, G receipts for **2,895/2,900**, both for **2,894/2,900**. Indexed ZTF DR zg/zr/zi returned clean exact-object data for **2,860/2,900**; **40/2,900** were no-match and successful bulk acquisition had **0 transport errors**.

| Measure | Final count |
| --- | ---: |
| Enrolled Phase 33 stars | 2,900 |
| Fixed source-windows, 99 per star | 287,100 |
| Unique joint-rich windows | 23,295 |
| Qualifying window-band jobs | 47,466: zg 22,540; zr 21,718; zi 3,208 |
| Cadence-qualified stars | 2,552 |
| Fully scored stars | 2,548 / 2,552 qualified |
| Cadence-sealed, not scored | 348 / 2,900 enrolled |
| Qualified but incomplete after window-fit errors | 4 |
| Full-curve jobs | 5,701 / 5,701 evaluated, 0 errors |
| Window jobs | 47,466 total; 47,462 evaluated, 4 fit errors |
| Detector flags on completed jobs | 0 |

The wave accounting is:

| Cohort | Enrolled | Qualified | Fully scored | Cadence-sealed | Incomplete |
| --- | ---: | ---: | ---: | ---: | ---: |
| Commissioning | 100 | 79 | 79 | 21 | 0 |
| Wave 0 | 480 | 415 | 415 | 65 | 0 |
| Wave 1 | 580 | 529 | 529 | 51 | 0 |
| Wave 2 | 580 | 516 | 515 | 64 | 1 |
| Wave 3 | 580 | 464 | 464 | 116 | 0 |
| Wave 4 | 580 | 549 | 546 | 31 | 3 |
| **Total** | **2,900** | **2,552** | **2,548** | **348** | **4** |

A star counts as fully scored only after every locked job completes. The four incomplete qualified stars are not described as cadence-sealed. No score was opened for the 348 cadence-sealed stars.

The non-gating diagnostics remain available per batch: RUWE, NSS multiplicity, and astrometric-excess classification were retained as separate measures. Gaia all_source_flags and nss_multiplicity were queried separately to avoid ESA TAP join timeouts. The 63/160 Phase 32 sealed stars and 5/120 Phase 30/31 sealed stars stayed sealed.

## Real result and target

The frozen search produced **0/2,548 fully scored Phase 33 candidate stars**. The Phase 30/31/32 baseline remains **0/212**, so the completed combined sample is **0/2,760**. The progress ledger’s one-sided 95% IID upper bound is 0.1085% for this selected combined sample; it is not a physical wormhole abundance bound.

The 2,900 enrollment cap is exhausted. The actual completed combined sample is **235 below the 2,995 target**. Extending or replacing this cohort after observing outcomes would change the protocol; reaching the target requires a new prospective cohort with its own scope and thresholds frozen before acquisition.

**Plain result:** simulated non-ideal Ellis-like injections found 117/144 and missed 27; false alarms 0/112; errors 0/260. Real search: 0/2,548 Phase 33 and 0/2,760 combined. No surviving candidate. Survey-ready NO. No wormhole claim.

## Provenance and release

The Phase 33 tree retains the protocol, locks, raw receipt inventories, scores, arrays, diagnostics, logs, and SHA-256 manifests. The v0.34.0 release workflow packages the tracked Phase 33 evidence and source/workflows plus non-empty result and sealed artifacts from all 30 successful runs, inventories artifact names and byte sizes, and verifies uploaded release assets through the GitHub API.

- [Frozen protocol](PROTOCOL.md)
- [Closure handover](NEXT_STEPS.md)
- [Cumulative progress ledger](expansion/PROGRESS_SUMMARY.json)
- [Summary figure](results/phase33_summary.svg)
