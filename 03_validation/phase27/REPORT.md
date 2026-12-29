# Phase 27 — observation-footprint/time-window screen

**Complete, observation-schedule metadata only; no signal fitting or new blind sensitivity. Survey-ready NO; no detection.** Scientific opportunity: 8 distinct VIRAC2 tiles have schedule-level windows that potentially meet the frozen 12/3/3/10 independent-night rule during the Gaia era. These are not stellar candidates, actual per-source eligibility, or proof of simultaneous Gaia coverage.

Protocol locked at 5e7a5288573ae767af666ac2f6ebbd71f144b5de before observation metadata rows/counts (schema-only receipt had been retrieved). First route failed with an ESO ADQL parser HTTP 400 (FLOOR keyword in aggregate). Exact repeats and one group received same error. Before any observation timestamps or nightly results, transport-only addendum committed f8fdd814c327ab9de9f11276c28136f414631350: exact tile/catid/MJD rows in disjoint groups; mathematically equivalent local floor-based aggregates. No scientific change or backfill.

## Complete population and all subsets

| Result | Count |
|---|---:|
| All Ks observation catalogue records | 174,340 |
| Missing tile or time | 0 |
| Unique observation catalogue IDs checked | 174,340 |
| Complete tiles | 348/348 |
| Tile/night aggregates | 25,160 |
| Predefined window checks (81 centers × 3 scales × 348 tiles) | 84,564 |
| Tile/window combinations meeting all criteria (upper bound) | 108/84,564 |
| Tiles with ≥1 eligible schedule window | 8/348 |
| Prospectively nominated tiles / eligible windows | 3 / 42 |

| Event timescale | Windows tested | Eligible | Tiles with ≥1 | Maximum inside distinct nights over all tiles/windows |
|---:|---:|---:|---:|---:|
|30 d|28,188|24|8|33|
|60 d|28,188|36|8|44|
|120 d|28,188|48|8|47|

| Rank | Tile | All Ks catalogue records | All distinct nights | Eligible windows | Max inside nights among eligible windows | Role |
|---:|---|---:|---:|---:|---:|---|
|1|b310|2037|212|14|45|nominated|
|2|b295|1930|196|14|44|nominated|
|3|b296|1967|196|14|41|nominated|
|4|b309|2032|204|14|41|not nominated|
|5|b308|2102|212|13|47|not nominated|
|6|b293|1988|199|13|45|not nominated|
|7|b294|1985|198|13|45|not nominated|
|8|b307|2079|210|13|45|not nominated|

The three nominated tiles each have exactly 14 eligible schedule windows: 30-day centers 2020,2040,2060; 60-day centers 1980,2000,2020,2040,2060; 120-day centers 1860,1980,2000,2020,2040,2060 (TCB days; approximate MJD=55197+t0). Approximate calendar range for nominated centers is February 2015 through August 2015; the main group is June–August 2015. A 30-day scale window around mid-July through August can therefore have qualitatively better infrared coverage than Phase 26's poorly overlapping witness cone.

### Interpret the improvement correctly

Phase 26 selected objects by total catalogue visits, and its best window had only 6 usable nights. Phase 27 selects survey areas and windows based on actual observing timestamps. The tile-level maximum is an **upper-bound opportunity**, not directly comparable to measured clean per-source nights: tile observations can span different pawprints, and a star could be uncovered, saturated, blended, flagged, or have sparse Gaia AL/G. Overlapping windows and neighboring tiles are highly correlated, so these are not independent events or a measured sensitivity. No source identities or Gaia epoch observations were downloaded in Phase 27. No photometric values, residuals, or candidates inspected. Next verify geometry and per-source joint coverage BEFORE any signal search. No new detection claim. Phase 21 real-sky result 0/613 primary, 0/884 extended; v4 NOT RUN; Phase 22 simulated canonical 26/96 vs hosted 24/96, 0/891 null flags in both.

## Archive

All 26 HTTP responses and receipts (22 HTTP 200, 4 HTTP 400 parser responses) in ten raw ZIP parts, including schema, all three parent count requests, failed initial route and 18 disjoint timestamp partitions. The 174,340 raw observation IDs/timestamps are retained, no stellar flux arrays were fetched. `tiles.csv` = complete 348-tile rank/rejection ledger; `nominated_windows.csv` = all 42 locked nomination opportunities; `windows.zip` = all 84,564 windows with all four night counts; `tile_nights_part01.zip` and `tile_nights_part02.zip` together reconstruct the 25,160-row exact tile_nights.csv by concatenating member bytes in order; `summary.json`, figure, access and verification logs, SHA256 manifest. No scored real sources or simulated trials were generated. Unit tests compare grouped scheduling against the earlier exact epoch-night criteria including edge boundaries; offline rebuild from raw receipts is byte-identical for five output tables/summary.

```sh
python tests/test_phase27.py
(cd 03_validation/phase27/results && sha256sum -c SHA256SUMS.txt)
python 02_code/phase27_verify.py
```

See NEXT_STEPS.md. No merge/release until the Phase 22 focused reproducibility discrepancy is resolved/documented.
