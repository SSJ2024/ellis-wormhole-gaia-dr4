# Phase 40 Handover & Recommended Next Steps

## Status (2 January 2027)

- **Branch / PR:** `phase40-bulge-pilot` stacked on `phase39-bulge-feasibility` (PR #37). **Do NOT merge PR stack or prepare final manuscript without explicit review.**
- **Primary verdict:** **`NO_GO_BULGE_UNDERPERFORMS_NORTHERN`** for unfiltered bright (`12.0 <= G <= 16.5`) inner/mid Galactic bulge enrollment under frozen Detector v5 (`166,057` enrolled / `61,441` usable, `95%` hierarchical CI `[60,833 .. 1,193,782]`, `P(beats Northern 46,632) = 0.003`).
- **Detection claim:** `FALSE`. **Survey-ready:** `FALSE`. Zero real-sky wormhole search executed; zero historical seals opened.

## Two Concrete Strategic Options for Peer Review

### Option A — Targeted Outer-Bulge + Red-Noise Pilot (Phase 41, Recommended if pursuing a bulge discovery search)
Phase 40 uncovered **why** unfiltered bulge failed (`74.5%` of all `345` missed Ellis trials came from just two causes) and pointed to an inexpensive, falsifiable test before abandoning bulge searches entirely:
1. **Test Gaia DR4 `phot_variable_flag == 'NON_VARIABLE'` + outer low-extinction bulge (`|b| ≈ 4°–6°`, e.g., `BLG33, BLG21, BLG34, BLG32, BLG20`)** on a fresh, pre-registered `100`-star pilot (disjoint from Phase 40) to test whether the post-hoc `BLG33` (`37.5%` recovery) and `NON_VARIABLE` (`50.0%`, `n = 5` stars) contrasts hold out-of-sample. Remember to account for the `~10%` KMTNet mosaic cross-gap unless matching to active CCD footprints.
2. **Pre-register a separate photometric red-noise / `abs_chi2_cal` detector revision (`v6` candidate)** — strictly calibrated on non-lensing controls (preserving `0` point-lens FP!) — because `40.6%` (`140/345`) of all real-world misses failed `abs_chi2_cal` on bright bulge giants whose KMTNet errors are `0.22–0.38%` while intrinsic RGB/DIAPL scatter is `0.41–0.48%` (`20/106` `halo_a1M` trials died despite both `Δχ²_AL >= 25` AND `Δχ²_pt >= 25`). Keep frozen Detector v5 untouched as the comparison baseline!

### Option B — Consolidate a Rigorous Null-Result & Feasibility Paper Now (PR #31–#38)
Phase 40 gives the cleanest, most complete scientific story possible:
- `3,234` real stars searched across northern `|b| = 14°` fields with zero detections (`n_{0,95} = 5.48 pc^-3` at halo `a = 10^6 km`, `P(0 | n_0 = 0.1) = 94.68%`).
- End-to-end physical feasibility model validated across both uncrowded northern ZTF (Phase 39) and unbiased alert-free KMTNet Galactic bulge giants (Phase 40), rigorously proving why naive bulge projections (`3,318` idealized, `13,506` alert-selected) break down (`166,057` empirical unfiltered).
- *Publication note:* If including Phase 40's KMTNet findings in a manuscript, comply with KMTNet's policy (`https://kmtnet.kasi.re.kr/kmtnet-eng/02/`): cite Kim et al. (2016) & Lee et al. (2014), include the KASI acknowledgment, do not redistribute raw CSVs, and coordinate KASI co-authorship. (Alternatively, prepare a **Gaia DR4 + ZTF + OGLE-IV** paper citing Phase 40 only as independent archival planning context after checking policy with KASI.)

## Longer-Term Outlook
KMTNet `/search/` DIAPL already spans **`2016–2025` (`9.67 yr`, `234–261` observed days/season)**. When **Gaia DR5** (~10-year astrometric baseline) is released, `e_agis` and transit counts will improve substantially while overlapping **all ~10 years** of existing KMTNet photometry.
