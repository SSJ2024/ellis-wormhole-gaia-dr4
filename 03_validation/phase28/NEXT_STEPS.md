# Phase 28 Handover — Next Steps (29 December 2026)

- **Phase 22 discrepancy:** **RESOLVED** ([DISCREPANCY_RESOLUTION.md](../phase22/DISCREPANCY_RESOLUTION.md)). Both witness flips reproduced to 15+ digits; all 124 lock hash diffs were the 124 re-ingested v0.18.0 `derived_ogle/*.csv` files. Conservative hosted CI (`24/96` fresh benchmark, `0/891` explicit nulls, `Survey-ready: NO`, `V4 real-sky: NOT_RUN`) retained alongside canonical local exact reproduction (`26/96`, `0/891`).
- **Phase 28 complete:** Tiles `b310`, `b295`, `b296`, 42 locked windows, 75 unexamined 1-to-1 sources (`25` each), `3,614` Gaia + `61` VIRAC2 historical exclusions applied.
  - Stage A (`obs` reconciled to P27 with `max_mjd_diff=0.0`; `2,682` Gaia parent; `33,223` VIRAC2 filtered parent; `75` enrolled, `737` reserve): committed `967478f`.
  - Stage B (`mag` excluded from SQL): `75/75` OK, `1,022/1,050` IR-rich (`b310=337/350` max `45n`, `b295=345/350` max `44n`, `b296=340/350` max `41n`): committed `450666a`.
  - Stage C (timing/errors/scan/flags only): `75/75` Gaia DR4 OK (`0` unknown), **`0/1,050` Gaia-rich (`max 5/6 days`) → `0/1,050` joint-rich**. All-DR4 diagnostic across 75 stars × 282 windows = `21,150`: `877` Gaia-rich (2017 peak) vs `1,022` IR-rich (2015 peak) → **`0/21,150` joint-rich**. Committed `c4387df`.
  - Info-limit simulation (`90` hash-locked synthetic trials, `0` errors, zero real fluxes/centroids read): `locked_2000_120` recovered `14/24` `sim_ellis_bright` (`θ4`: `6/6`, `θ10`: `5/6`), `0/24` `sim_ellis_dim` (inverted `1 - (m - 1)` dip), `0/24` false positives across nulls/point/smooth/compound. Combined gate `sim_benchmark_gate_would_pass = False`.
  - **Real-data search:** `NOT RUN`. **Survivors:** `N/A`. **Detection claim:** `FALSE`.

## Concrete Phase 29 direction
Do not repeat VVV 2015 bulge tiles expecting dense simultaneous Gaia DR4 coverage. Either:
1. Acquire **non-event-selected 2017–2018 ground photometry** (`t0 ≈ 2680–2900`, matching Gaia DR4's `6–10`-day peak in `b310/b295/b296`!) from OGLE-IV / KMTNet / MOA bulk / ZTF / Rubin-LSST, OR
2. If investigating a **5-Gaia-day** channel or **brightening-only** channel on VVV 2015, preregister a completely separate Phase 29 protocol (and fix the simulation-generator vs repulsive-wormhole dimming convention explicitly) with zero retroactive alteration of Phase 28's frozen gate.
