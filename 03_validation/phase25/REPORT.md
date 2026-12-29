# Phase 25 — prospective Gaia DR4 cadence-only pilot (completed, unreleased)

**Scientific result: zero verified joint-rich windows; no real detector fit, no new blind sensitivity or false-alarm estimate, no detection. Survey-ready NO.** This completed the access and information-quality feasibility stage rather than repeating detector optimization.

## New source enrollment

The exact two Phase 24 fields were retained: B=(270,-29), O=(270,-15), radius 0.05 degrees, G 12–18. ESA sync initially failed; public UWS jobs and exact counts/ID joins recovered the parent sets. The 11 missing flag rows were independently confirmed absent via exact flag query and left join; they are unknown availability, not false flags. AIP partner access timed out, not used. [Metadata details](METADATA_CHECKPOINT.md).

| Field | Complete parent count | Both flags true | Verified absent records | First 50 | Historical exclusions | Enrolled |
|---|---:|---:|---:|---:|---:|---:|
| Bulge | 3709 | 3699 | 10 | 50 | 0 | 50 |
| Off-bulge | 300 | 299 | 1 | 50 | 0 | 50 |
| Total | 4009 | 3998 | 11 | 100 | 0 | 100 |

3,487 distinct known historical source IDs reconstructed from 80 tracked source-list/filename inputs, including all 30 mandatory Phase 19–24 inputs, with Phase 22 hosted/local identifier witnesses checked. Earlier available lists are also included but this is not a claim about untracked historical data. No historical metric selected. All 100 exact IDs and reserve roles were hash-locked before epoch access at commit `5813dc0eb095797280c76df8c957605277ea1b33`. The first 10 per field were witnesses; remaining 80 epoch outcomes remain untouched. This source-ID-ordered witness is not representative of all Gaia DR4.

## Real-sky information quality (not sensitivity, no light curve or residual used)

Only observing time, uncertainties, scan geometry, quality flags and positions were used; formal CCD errors combined and Gaia excess noise added conservatively. Matched AL and G transits use distinct day visits, six inside with >=2 before/after, >=10 outside, scan separation >=30 degrees, median AL error <=1 mas. Eight predeclared t0 positions and three tE values give 24 windows/source. Independent source eligibility uses the Phase 24 frozen 12/3/3/10 night requirement in the same band and contemporaneous window; no relaxed threshold.

| Field | Planned witnesses | Both Gaia downloads succeeded | At least one Gaia-rich window | Gaia-rich windows | Verified joint-rich windows |
|---|---:|---:|---:|---:|---:|
| Bulge | 10 | 10 | 7 | 13 | 0 |
| Off-bulge | 10 | 9 | 0 | 0 | 0 |
| Total | 20 | 19 | 7 | 13 | 0 |

| tE (days) | Evaluable Gaia windows | Gaia-rich | Verified joint-rich |
|---|---:|---:|---:|
| 30 | 152 | 0 | 0 |
| 60 | 152 | 0 | 0 |
| 120 | 152 | 13 | 0 |
| Total | 456 of 480 | 13 | 0 |

One off-bulge G epoch request returned HTTP 503 (24 windows unknown, not failures or verified zero). Among all 20 witnesses: 12 known Gaia coverage failures, 1 Gaia access incomplete, 4 VIRAC2 ambiguous counterparts, 2 positionally unique VIRAC2 matches with insufficient contemporaneous nights, 1 no independent counterpart reported. ZTF queries for all seven Gaia-rich witnesses returned no object rows in any band. The best two positionally matched VIRAC2 Ks series had only **one** distinct clean in-window night at their Gaia-rich windows, even with many epochs elsewhere. Four ambiguous matches could not establish independent source identity. All are reported, not quietly excluded.

![Observation-quality counts](results/cadence_coverage.png)

These results do not mean no wormholes; they show that Gaia-first positive availability is insufficient to guarantee contemporaneous independently usable observations. No signal outcome has been inspected or scored. Historical real Phase 21 remains 0/613 primary, 0/884 extended; Phase 22 v4 was not applied to real BWSB. Phase 22 canonical/hosted simulated discrepancy remains separate and unresolved; don't rerun all trials.

## Reproduction and safety

90 raw metadata receipts and 70 cadence-related response receipts, including failed requests, have exact response SHA256s. Raw epoch data contain sealed values; the Phase 25 computation reads only approved information-only columns. Preserve the archives, do not open values for signal analysis before a new independent validation protocol passes. The full parent and historical membership tables live in metadata_tables.zip. Raw cadence parts retain original byte responses. No separate fit arrays were generated because fits were prohibited. All new results have SHA256 hashes; four unit tests, enrollment lock, byte-identical metadata and six cadence tables reproduce offline. See the CI workflow. No release or merge until stacked review and Phase 22 focused discrepancy handling.

## What changed scientifically

The next route is **independent-archive-first**: select source/time windows with enough clean independent ground nights *before* downloading Gaia signal outcomes; crossmatch to the frozen full Gaia parent catalogue and a new, source-disjoint group; then test Gaia cadence only. Do not expand the 80 reserved cohort blindly or tune the detector. See [Phase 26 handover](NEXT_STEPS.md).
