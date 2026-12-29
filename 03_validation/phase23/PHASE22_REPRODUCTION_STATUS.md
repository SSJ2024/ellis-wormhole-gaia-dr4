# Phase 22 hosted reproduction — material status update (29 December 2026)

The full clean hosted workflow [52470273553](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/52470273553) completed SUCCESS, all package checksum checks passed, and the full hosted archive was committed to PR #15 branch at `f0560cd98aba5367e915825069a5e80b39020248` (32 archive entries). This is not exact numerical reproduction of the canonical local run. Compare the two locked runs rather than silently selecting the better result.

| Simulated / control subset | Canonical local | Hosted clean run |
|---|---:|---:|
| Original 64 replay (simulated) | 25/64 | 25/64 |
| Fresh benchmark (simulated) | 26/96 (27.08%) | 24/96 (25.00%) |
| Fresh theta4 (simulated) | 6/48 | 5/48 |
| Fresh theta10 (simulated) | 20/48 | 19/48 |
| Overlap (simulated) | 5/96 | 5/96 |
| Grid (simulated) | 13/192 | 13/192 |
| Explicit null controls (672 simulated + 219 reused real variable controls) | 0/891 | 0/891 |
| Complete / errors | 1339/1339, 0 | 1339/1339, 0 |
| Survey-ready | NO | NO |
| V4 real primary/extended sample | NOT RUN | NOT RUN |

All 1339 rows joined one-to-one by source_id and trial. Candidate flag agreement 1337/1339; first rejection stage differs on 16/1339. Both flag disagreements are fresh simulated benchmark rows flipping local PASS to hosted failed_lovo (no hosted-only flags):
- `4064927026560815872/p22_bench_th10`: LOVO AL improvement 6.295444 local, 6.123093 hosted, threshold 6.25; same deleted visit 14.
- `4066757511557068928/p22_bench_th4`: LOVO AL improvement 9.397814 local, 5.048693 hosted, threshold 6.25; deleted visit changed from 0 to 3. This is not just roundoff at a threshold. Joint point advantage remains large in both runs.

The original frozen draw SHA matches exactly. Derived-input semantic equivalence passed. Exact cause of fit/deletion differences is NOT yet established; possible optimizer/environment/input numerical variation must be investigated with the two specific witness trials, not asserted. See [all 16 discordant rows](phase22_discordant_rows.csv). Hosted scores SHA256 `8114ea4e6211a0ab459e4971f563b04f84712679636c5696afd2b6b526f24e17` matches its committed manifest. Canonical local scores SHA256 `25888d529e777bbe603699b6742842d2561b73dcef1edd6fbbf2a108df08c3de` (full checkpoint in Library). Official gate verdict JSON byte-identical. No thresholds were changed or real candidates used.

## Required action before Phase 22 merge/release
1. Keep PR #15 draft. Do not relaunch all 1339 blind trials. Extract the two witness arrays, input sigmas, fit/visit evidence from both archives; compare versions, optimizer starts, per-visit loss and tie/order handling. Run only those two frozen trials as needed; if exact cross-platform replication cannot be attained, document deterministic environment and both frozen outcomes, preserve both raw archives, report conservative hosted 24/96; do not tune algorithm or choose outcome by sensitivity. Resolve the publication discrepancy explicitly with review and CI before merging and tagging. The scientific NO verdict is already robust across runs.
2. Phase 23 uses the original canonical local arrays, labelled as such. No need to redo the rank or rerun v4. Cross-joining hosted flags to the canonical information map gives 42/384 fresh simulated recovered, 35/100 in the all-four information subgroup and 7/284 outside (vs local 44/384, 36/100, 8/284); interpretation unchanged. This is a flag overlay, NOT an independently recomputed hosted oracle map.
3. Keep independent-data follow-up and prospective cohort work moving. This reproducibility detail must not turn into another detector optimization campaign.
