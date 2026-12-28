# Changelog

## v0.18.0 — 2026-12-28 (Phase 18: Joint OGLE-IV + Gaia DR4 Search — Explicit Null, Blind Technical Gate `FAIL` 6/8)

- **Added Phase 18 joint OGLE-IV `I` + Gaia DR4 `G` + Gaia DR4 `AL` pipeline:** `phase18_ephem.py`, `phase18_acquire.py`, `phase18_fetch_fast.py`, `phase18_models.py`, `phase18_detector.py`, `phase18_blind.py`, `phase18_verify_and_report.py`, `phase18_pack.py`, and `phase18_tests.py` (9/9 deterministic tests incl. real Gaia DR4 parallax sign check and zero-leakage CV; wired into `.github/workflows/smoke-tests.yml`).
- **Pre-registered & hash-locked (`03_validation/phase18/PROTOCOL.md`, `LOCK.sha256`):** crossmatched `3,357` OGLE-IV targets (`2,607` EWS 2014–2019 `I_bl <= 18.0, tau >= 5 d`, `460` GD B1, `170` GD B2, `60` OCVS ECL, `60` OCVS LPV) directly against `gaiadr4.gaia_source` + `all_source_flags` (`84/84` chunks ok, `2,200` unambiguous unique matches; `434/2,200` in `vari_microlensing`). Fetched `4,400/4,400` Gaia DR4 epoch CSVs + `2,199/2,200` OGLE-IV light curves (`1,866` eligible post-ingest; `N_micro = 1,758`, `Δχ²_joint >= 25.0` at `α_FWER = 0.01`).
- **Blind sky-disjoint `VAL_SKY` (`3,340/3,340` trials; `3,340/3,340` `.npz` reconstructed `max_abs_err = 0.0`):** `0/2,424` synthetic non-Ellis flags, `0/108` real OCVS variable flags, `0/202` real `VAL_SKY_GD` flags, `0/606` locked synthetic Ellis recoveries (`1` error: `5882451358234169984/r5_ellis` `ValueError('missing AGIS CCDs for transit projection')`). Technical Gate honestly evaluated `FAIL` (`6/8`).
- **Real `DISCOVERY` (`1,556/1,556`, `0` errors): EXPLICIT NULL (`0` candidates).** Combined real microlensing: `0/1,758` (exact 95% UB `0.170%` on detected candidates; not a wormhole population exclusion due to `0/606` locked sensitivity). Sole Stage-1 survivor `OGLE-2016-BLG-0059` (`4064049685012894080`, `Δχ²_joint_point = +26.65`) was decisively rejected by `point_trend` (`Δχ² = -54.84`, negative across `I`, `G`, and `AL`).
- **Post-lock read-only diagnostic (does NOT alter locked verdict):** `5882451358234169984/r5_ellis` passes all 8 gates (`PASS_ALL_GATES`, `Δχ²_pt_trend = +26.22`, `lovo_joint_delta_point = +181.33`) under transit-level fallback projection (`ccd_df=None`).
- **Frozen Phases 1–17 modules, protocols, archives, and NO-GO verdicts left untouched.**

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
