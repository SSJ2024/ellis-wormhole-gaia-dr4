# Ellis wormhole research — start here

**Current status (29 December 2026): Phase 28 COMPLETE (`v0.28.0`); Phase 22 discrepancies RESOLVED. Real-data search: `NOT RUN` (blocked by Stage C coverage gate: `0/1,050` joint-rich windows across `b310`/`b295`/`b296`, `0/21,150` across all of Gaia DR4 `t0=1700..3560`). Survey-ready: `NO`. Detection claim: `FALSE`.**

Authoritative docs:
- Phase 28: [REPORT.md](03_validation/phase28/REPORT.md), [PROTOCOL.md](03_validation/phase28/PROTOCOL.md), [NEXT_STEPS.md](03_validation/phase28/NEXT_STEPS.md), [results](03_validation/phase28/results/).
- Phase 22 discrepancy resolution: [DISCREPANCY_RESOLUTION.md](03_validation/phase22/DISCREPANCY_RESOLUTION.md), [witness_reconciliation.json](03_validation/phase22/witness_reconciliation.json). Conservative hosted CI result (`24/96` fresh benchmark, `0/891` explicit nulls, `Survey-ready: NO`, `V4 real-sky: NOT_RUN`) retained alongside exact local witness reproduction (`26/96`, `0/891`).
- Historical real-sky Phase 21: `0/613` primary, `0/884` extended. No detection.

## Key scientific findings carried forward
1. **Why VVV 2015 bulge tiles failed joint coverage:** Stage B proved `75/75` unexamined stars (`1,022/1,050` windows, `97.3%`) meet the `12/3/3/10` IR rule (max `45`/`44`/`41` nights in `b310`/`b295`/`b296`), and Stage C downloaded `75/75` Gaia DR4 epoch records (`0` unknown) — yet `0/1,050` meet Gaia `6/2/2/10` (peaking at `5/6` days in `t0=2000, tE=120`). Across all 75 stars × 282 DR4 windows (`21,150`), Gaia peaks in **2017 (`t0≈2680–2900`, `877` Gaia-rich windows)** while VVV peaks in **2015 (`1,022` IR-rich windows)** — a ~2-year anti-phase (`0/21,150` joint-rich).
2. **Info-limit simulation (zero real fluxes/centroids read):** `90` hash-locked synthetic trials on `b310`/`b295`/`b296` witnesses (`0` errors) yielded `14/24` `sim_ellis_bright` (`θ4=6/6`, `θ10=5/6`), `0/24` `sim_ellis_dim` (inverted `1-(m-1)` dip; frozen v4 enforces `f_s ≥ 0`), and `0/24` FP across nulls/point/smooth/compound. Real-data search remains `NOT RUN`; never relax `12/3/3/10` or `6/2/2/10` post hoc.
3. **Phase 29 pivot:** Do not repeat VVV 2015 bulge tiles. Target **non-event-selected 2017–2018 ground photometry** matching Gaia DR4's peak in `b310`/`b295`/`b296`, or legitimate MOA bulk / Rubin-LSST / prospective observations.
4. **Preventive engineering rule:** Always hash-lock synthesized injection `.npz` arrays directly before scoring (never re-synthesize through a nonlinear background optimizer on re-ingested CSVs), and record Python/NumPy/SciPy/Pandas/BLAS thread settings in every manifest.
