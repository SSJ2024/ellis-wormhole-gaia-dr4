# Phase 25 metadata checkpoint

The original two fixed Gaia DR4 fields are now enrolled, before epoch access, with positive DataLink availability and complete parent count/ID validation. This is an access success, not a detection or sensitivity result.

| Fixed field | Geometry/G parent count | Both flags known true | Explicitly absent flag rows | First 50 | Historical overlap | Enrolled | Cadence witness | Untouched reserve |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| B (270,-29) | 3709 | 3699 | 10 | 50 | 0 | 50 | 10 | 40 |
| O (270,-15) | 300 | 299 | 1 | 50 | 0 | 50 | 10 | 40 |
| Total | 4009 | 3998 | 11 | 100 | 0 | 100 | 20 | 80 |

ESA sync initially 503; parent asynchronous queries recovered all rows and independent counts, full-parent UWS joins recovered 3699/299. The 11 missing flags were confirmed by a successful zero-row exact ID flag query and a complete parent LEFT JOIN with explicit null flag IDs; **absent flag record, not false availability**, exact positive-flag original selection. AIP sync 503 and async result timeouts; no AIP enrollment used. All queries, including failed/partial/aborted transport attempts, are preserved. The initial UWS logs are superseded only by the later same-job resume receipts and final verified enrollment. A partially failed batch flag lookup was stopped once equivalent full UWS recovery was available, not interpreted as false flags.

Exclusion union: 3,487 unique exact decimal Gaia IDs, 80 tracked input ledgers/paths, all 30 mandatory Phase 19–24 inputs complete and nonexact-free, optional Phase 22 hosted/local score identifier checks each 299 IDs and no added IDs. Earlier available ledgers also included, not an exhaustive claim for every historical data file outside the tracked archive. No historical metric/outcome selected. Metadata table ZIP holds full per-parent source ledger and ID-membership provenance. HTTP archive includes 90 exact response receipts. Four tests passed, offline recreation of enrollment and full parent CSV byte-identical. See protocol and all transport-only addenda before any new epoch use.

The 100-source list and exclusion-union hash were committed before cadence download in commit 5813dc0eb095797280c76df8c957605277ea1b33. Twenty scheduled witnesses, 80 untouched reserve; all source IDs and roles frozen. DO NOT inspect raw epoch flux/centroid or perform a real detector fit under this phase. This is not a scientifically representative enrolment; no population-wide sensitivity estimate.
