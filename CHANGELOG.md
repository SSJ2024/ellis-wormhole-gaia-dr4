# Changelog

## v0.17.0 — 2026-12-28 (Phase 17: Detector Technical Gate `PASS`, Survey Gate `NO-GO`)

- **Added `02_code/phase17_identifiability.py`:** leakage-free, training-AL-only `point_trend` (`point_lens + quadratic G baseline`) visit-balanced 5-fold CV veto strictly cascading from Phase 16, with AL-only rectilinear multi-start and multi-`piE` seeding and semantic boundary classification (`pie_zero_limit` vs `artificial_cap` vs `t0_edge`).
- **Added `02_code/phase17_tests.py`:** 6 deterministic unit and held-out AL non-leakage regression tests; wired into `.github/workflows/smoke-tests.yml`.
- **Added `02_code/phase17_acquire.py` & `02_code/phase17_blind.py`:** pre-registered, hash-locked sky-disjoint validation across 6 new cones (`Q01–Q06`, `>= 20.6 deg` from all prior cones; 88/96 selected, 88/88 paired, 87/88 ingested, 1,653/1,653 locked trials scored, 0 errors/unevaluable).
  - Blind Ellis: P13b `49` → P15R `47` → P16 `40` → **P17 `32/261` (`80.0%` retained; stable `23`, variable `9`)**.
  - Blind synthetic non-Ellis (incl. 4 new adversarial drift/spot/parallax families): **P17 `0/1,305`** (vs P13b `4`, P15R `1`, P16 `0`).
  - Blind real uninjected Gaia DR4 (`Q01–Q06`): **P17 `0/87`**.
- **Completed `R03/R04` addendum retrieval:** retrieved all `10/10` previously timed-out `epoch_astrometry` files from Phase 16's fresh pilot (`90/90` complete) and ran uninjected real scoring (`0/90` flags, `0` errors).
- **Retrospective Phase 17 replay (not blind):**
  - `archive`: Ellis `63 -> 54/360` (vs old boundary prototype `41/360`), non-Ellis `1 -> 0/3,240` (`3096079956177547008/r4_point` rejected: `visit_gap = -8.045`, `delete_best_gap = -8.349`).
  - `R06`: Ellis `7 -> 6/45`, non-Ellis `0/165`.
  - `R01–R05`: Ellis `38 -> 29/195` (vs old boundary prototype `24/195`), non-Ellis `0/715`.
- **Added `02_code/phase17_verify_and_report.py`, `02_code/phase17_pack.py`, `docs/REPRODUCTION.md`, and `03_validation/phase17/`** (protocol, summary, report, PDF, figures, lock, artefact manifest, SHA-256 sums).
- **Preserved negative/null and statistical honesty:** 10,000-source Survey Scale-Up Gate remains `NO-GO` (`1/4`; `1,231` disjoint uninjected real zero-flag sources yield exact 95% upper bound `0.243%` vs `< 0.1%` requiring `N >= 2,995`; original Antigravity Phase 15 A/B `4700349128558770560` remains externally unavailable).
- **Frozen Phase 1–16 modules, protocols, archives, and historical NO-GO verdicts left untouched.**

## v0.16.0 — 2026-12-28 (Phase 16 NO-GO & Phase 17 boundary-development checkpoint)
- See `03_validation/phase16/REPORT.md` and `archives/v0.16.0/`.

## v0.15.0-r — 2026-12-28 (Phase 15R NO-GO)
- See `03_validation/phase15/REPORT.md` and `archives/v0.15.0-r/`.
