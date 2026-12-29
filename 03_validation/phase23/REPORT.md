# Phase 23 — Discovery-first information map and real-sky follow-up queue

**Status:** complete first-pass retrospective analysis, no discovery claim; independent vetting not yet done. Protocol committed before opening individual archived real scores in this continuation (GitHub 673a090f5fa2a5930ccb3520a6865397760a9abb). Phase 22 scientific results were known; this is not independent blind validation. Detector v4 remains frozen; survey-ready NO; v4 never applied to the real BWSB sample.

**Hosted reproduction update:** the previously pending Phase 22 CI completed. It has 24/96 fresh recoveries rather than the 26/96 in the canonical local arrays analyzed below. Both runs give survey-ready NO and zero flags in 891 nulls; see [two LOVO discordances](PHASE22_REPRODUCTION_STATUS.md). A hosted-flag overlay on the canonical map gives 35/100 vs 7/284 outside the rich subset. This does not change the interpretation.

## Track A — simulated Ellis observations

384 new Phase 22 simulations on 48 reused observing cadences; 44/384 detector v4 recoveries (11.46%). The 64 original replays and all non-Ellis controls are excluded from this information map. Known injected trajectory is used only for this retrospective calculation. Squared signal distances are from noiseless truth to nuisance-profiled null in the actual archived diagonal measurement weights, not realized chi-square improvements or p-values.

| Diagnostic | Count of 384 | Interpretation |
|---|---:|---|
| Ground S² ≥16 | 378 (98.44%) | Strong ground signal by this diagnostic |
| Joint S² ≥59 | 369 (96.09%) | Pooled signal, mostly ground in many events |
| Gaia AL S² ≥9 | 119 (30.99%) | Astrometric information often weak |
| AL after largest visit deletion S² ≥6.25 | 104 (27.08%) | Multi-visit information more limited |
| All four scales | 100 (26.04%) | Optimistic information-rich subgroup, not a detector gate |
| Recovered in all-four subgroup | 36/100 (36%) | Significant residual model/validation challenges |
| Recovered outside all-four subgroup | 8/284 (2.82%) | These descriptive cutoffs are not necessary conditions for recovery |

| SIMULATED subset | v4 recovered | AL S² ≥9 | All four |
|---|---:|---:|---:|
| Fresh benchmark | 26/96 | 59/96 | 50/96 |
| Sensitivity grid | 13/192 | 32/192 | 24/192 |
| Signal in overlap | 5/96 | 28/96 | 26/96 |
| thetaE <2.5 mas (across all suites) | 2/115 | 0/115 | 0/115 |
| thetaE ≥10 mas (across all suites) | 33/122 | 83/122 | 74/122 |
| tE 120–<240 days (across all suites) | 33/143 | 74/143 | 63/143 |

This is a **data acquisition/identifiability bottleneck**, not proof of a universal upper sensitivity limit. Observations of short/faint/small-angle signals often have too little multi-visit Gaia AL information under the adopted errors. Brighter sources (G 15–<16) recovered 13/48 vs 15/224 at G 17–<18, confounded with other draw properties and only 6 vs 28 cadences. Do not turn these retrospective bins into survey cuts without independent prospective validation. The feasible archived point competitor (positive flux scale, reprofiled AL baseline) or constant null has an upper-bound squared separation <25 for 24/384; the other 360 are NOT shown distinguishable from best conventional fits. Full multi-start point+trend/binary/variable/scan alternatives on noiseless means are deferred to Phase 24. No repeated real observations were used to choose the detector.

![Simulated information map](results/simulated_information.png)

Full numeric rows, subgroup counts and missingness: [oracle_per_injection.csv](results/oracle_per_injection.csv), [oracle_subsets.csv](results/oracle_subsets.csv). No missing AL-after-deletion values.

## Track B — REAL sky, exploratory only

Read exactly 884 unique archived Phase 21 rows (613 primary subset); 620 met ranking eligibility. Phase 21 had **0/613 primary and 0/884 extended** survivors; these numbers do not change. Two fixed disjoint ranking lanes returned 10+10 historical rejects; 15 from primary and three previously in Phase 19 top ten. These 20 are not new candidates.

- Joint lane: 9/10 have archived fitted AL-null improvement <9; seven lack a Gaia AL visit within one fitted tE. The largest joint score is OGLE-2019-BLG-0459 (joint improvement 59,362.60), whose AL-null improvement is only 0.409 and no Gaia G/AL epoch is within one fitted tE. Ground-only model preference cannot establish an Ellis lens.
- AL lane: 9/10 actually prefer the point fit in total joint chi-square; 7/10 have thetaE exactly at 100 mas (8/10 carry the general artificial-cap flag). A large AL preference alone is not a coherent lens solution.
- All 20 were previously rejected: Gaia G excursion 8, AL wobble 6, joint point comparison 5, calibrated absolute chi-square 1. Zero reached the later trend/competitor or CV tests. Missing later scores are NOT_EVALUATED, not passed.
- Reconstructed 20/20 archival multi-survey epoch packets; AL null chi-square agrees with Phase 21 for all 20 (relative tolerance 1e-6). Eight of 20 have neither Gaia G nor AL epochs within one fitted event timescale. These intervals are indexed by the rejected fit (not known truth).
- No independent follow-up has yet been performed. Earlier Phase 20 follow-up summary recorded 0 survivors and no follow-up targets; MOA bulk access was unavailable and Rubin was rights/temporal-overlap limited. Phase 24 must verify actual historical data access and event timing, not assume those channels can confirm an event.

[Real queue with all Phase 21 scores](results/real_followup_queue_full_scores.csv) · [all 884 source eligibility/rank ledger](results/real_rank_ledger.csv) · [coverage and original veto review](results/real_epoch_review.csv) · [20 epoch packets](results/real_queued_epoch_arrays.zip) · [20-source photometry and AL null residual panels](results/real_queued_epoch_panels.png). These are the same archived measurements, not independent corroboration. No new lens fitting; no threshold change. No false-alarm rate is assigned to an exploratory ranking: it always seeks top scores, even under a null. Phase 22's simulated/observed-control result of 0/891 remains the detector validation result, not a queue false-alarm estimate.

## Reproduce

From repo root, install `02_code/requirements.txt` in a Python environment. Obtain canonical Phase 22 archive as a directory (verified complete local archive; hosted retry completed with two flag discrepancies). Canonical manifest SHA256: `22a34d4664737921099f0b5c8d5bdb9f906c32403046bc64bdcc9ac9ca1fc0cf`; scores.csv SHA256 `25888d529e777bbe603699b6742842d2561b73dcef1edd6fbbf2a108df08c3de`. The GitHub hosted archive may have different byte-level runner metadata; check scientific agreement before comparing arrays, and never silently replace canonical results. Phase 21 real input file SHA locked in protocol.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python 02_code/phase23_tests.py
python 02_code/phase23_discovery.py --phase22 "$CANONICAL_PHASE22" --out "$OUT"
python 02_code/phase23_epoch_packets.py --work "$WORK" --out "$OUT"
(cd 03_validation/phase23/results && sha256sum -c SHA256SUMS.txt)
```

Locally, both scripts ran twice and all nine generated outputs, including the deterministic ZIP and PNGs, were byte-identical. Unit tests and compileall passed. Archived Phase 18/19 acquisition is checksum-verified by the reconstruction helper, and Phase 22 archive manifest verified by the information script. Full clean remote reproduction after Phase 22 archive publication remains pending; no new release or survey-ready declaration is made. See NEXT_STEPS.
