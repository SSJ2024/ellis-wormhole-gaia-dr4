# Phase 26 — Archive-first simultaneous-coverage experiment

**Complete, unreleased, survey-ready NO. No new detector run and no detection.** Real-sky observation metadata/quality/timestamps only. Do not interpret these results as a wormhole exclusion or a null detection test.

Protocol committed before new archive rows at b70ab44f1e4f6774e5901a946d759ba1ee29bcef. Parent was final Phase 25 commit 684d2e4f47d104060c594fa18f3ec9f03991f422. No scientific cut changed. An initial count parse rejected ESO's exact decimal representation (12022.0); the code was fixed to accept finite nonnegative integral Decimal values and the same archived HTTP bytes were replayed before target selection (see results/COUNT_PARSE_NOTE.md).

## Results — all denominators

| Stage | Result |
|---|---:|
| ESO accepted VIRAC2 catalogue parent in fixed B cone passing metadata filters | 12,022 |
| Ordered top ranked catalogue sources | 50/50 |
| Provisional matches to Phase 25 Gaia parent, disjoint from 3,587 excluded Gaia IDs | 27/50 |
| No G-range counterpart | 14/50 |
| Local ambiguity/motion | 9/50 |
| First fixed cadence witnesses | 20/27 |
| Other provisional matches, untouched metadata reserve | 7/27 |
| Successful public Ks light curve retrieval | 20/20 |
| Sources meeting frozen independent coverage | 0/20 |
| Evaluable fixed independent windows | 480/480 |
| Windows meeting frozen independent coverage | 0/480 |
| Full positional identity verification | NOT RUN (no qualified IR window) |
| Gaia epoch retrieval/assessment | NOT RUN (empty pre-Gaia lock) |

The 20 provisional witnesses yielded 9,570 usable Ks measurements, 466–484 per source (mean 478.5), but just 77–78 distinct usable nights per source (mean 77.75). Entire series time range MJD 55439.1355–57841.3804 (2010–2017). Distinct nights per source by calendar year: 2010: 2; 2011: 10; 2012: 24; 2013: 17; 2014: 16–17; 2015: 6; 2016: 1; 2017: 1; 2018–2019: 0. Thus a high total exposure count mostly reflected repeated visits and observations before the frozen Gaia-overlap event windows, not useful overlapping independent time coverage.

| tE (days) | Windows tested | Maximum clean in-window distinct nights | Meet >=12 inside | Meet >=3 on both sides | Meet >=10 outside | Meet all |
|---:|---:|---:|---:|---:|---:|---:|
|30|160|1|0|0|160|0|
|60|160|2|0|0|160|0|
|120|160|6|0|0|160|0|

At the best observed window, six inside nights were distributed 1 before and 5 after (72 outside). Even the most favorable window misses the independent threshold. No light-curve flux/magnitude values, Gaia residuals, or model scores were inspected. The archive requests returned full raw light-curve rows; the analysis used only IDs, time, passband, positive uncertainties and flags. Counts are not independent binomial replicates: stars share the observing footprint; this bounded witness is not representative of the complete VIRAC2 archive or all possible event timings.

## What we learned

A large number of catalogue epochs is not a proxy for distinct nights in the relevant interval. The next search must use metadata of *actual observing fields and time windows* before selecting further stars. This result does not show that the Ellis model is wrong, that all 12,022 objects are unusable, or that no wormhole exists. It says neither the 20 tested witnesses nor their predefined windows are suitable for the proposed independent-confirmation search.

The Phase 25 real-sky cadence-only pilot had seven Gaia-rich sources and 13 Gaia-rich windows but zero verified joint-rich windows; this independent archive-first pilot yielded zero independently rich windows. Both were observation feasibility studies, not blind sensitivity or new real-sky detection tests. No detector thresholds changed. Canonical Phase 22 simulated sensitivity remains 26/96 (27.08%) vs hosted 24/96 (25.00%), with 0/891 explicit null flags in both. Real Phase 21 remains 0/613 primary and 0/884 extended; v4 never applied to these.

## Archive and reproducibility

- results/virac_parent_selection.csv: all 50 rows and dispositions including reserves.
- results/ir_sources.csv, ir_windows.csv, ir_times.csv: all metadata/cadence, all 480 windows, and 9,570 times, not a signal fit. results/gaia_proposed_lock.csv is intentionally empty.
- results/raw_part01.zip through raw_part05.zip: all 22 raw public HTTP responses and paired SHA256 receipts (2 catalogue and 20 light-curve requests; all HTTP 200). No Gaia epoch requests.
- results/acquire.log, initial_count_parse_status.json, COUNT_PARSE_NOTE.md, offline_verification.log, cadence_bottleneck.png, pre_summary.json, SHA256SUMS.txt.
- No simulated injections, per-injection scores, real-source scores or fitted arrays were created because no scientific search was run. The byte-for-byte light-curve response arrays are archived, not discarded.

From repository root:
```sh
python tests/test_phase26.py
(cd 03_validation/phase26/results && sha256sum -c SHA256SUMS.txt)
python 02_code/phase26_verify.py
```
Offline verifier checks all 22 HTTP response receipts, reconstructs six tables/summary byte-identically, and confirms the empty Stage B lock. The unit tests cover exact count parsing, motion, ambiguous/historical crossmatches, and collapsing repeated exposures to nights. See NEXT_STEPS.md.
