# Ellis Wormhole — Gaia DR4 Lensing Research

**Research status (27 December 2026):** Unreviewed exploratory research. **No confirmed astrophysical wormhole or survey-level exclusion is claimed.**

- **Phase 13 (COMPLETE — sensitivity upgrade, blind `F13–F24` validation, and `F25–F32` Gaia DR4 hunt):** Locked `P13` (27 frozen modules, `PROTOCOL.md` SHA-256 `923a7ccadfecb9594e3bffbb3c604f532e4a367afd0703d41374d96dec29ec9e`) adds the `UltraWide` fitter (`tE ≤ 3000 d`, `θE ≤ 100 mas`), AGIS-only `quality_absolute_pass`, `g_imp ≥ 9`, warm-started 5-fold visit CV, and scaled `scan_harmonic` / vectorized `smooth` competitors — hashed strictly before `F19–F24` holdout and `F25–F32` hunt scoring:
  - **Untouched Blind Holdouts (`1,694` events, `121` fresh cadences: `F13–F18` + `F19–F24`):** Ellis recall `P12b 56/363 (15.43%)` → **`P13 88/363 (24.24%)`** (**`+57.1%` relative / `+8.82 pp`**, paired cluster-bootstrap 95% CI `[+5.79, +12.12] pp`, `P(Δ>0)=1.0000`), passing the pre-registered `F19–F24` `Go` check (`29/144` vs `20/144`, `+6.25 pp`, CI `[+1.39, +11.81] pp`, `0/528` FP). Non-Ellis FP: **`0 / 1,331` (0.00%)** (descriptive 95% UB: `0.225%`/event, `2.45%`/cluster).
  - **Galactic Selection Efficiency (`n = 121` cadences / decade):** `10⁴–10⁵ km`: `3.3%` (`6.6%|vis`), `10⁵–10⁶ km`: **`42.1%` (`48.0%|vis`)**, `10⁶–10⁷ km`: **`27.3%` (`28.9%|vis`)**.
  - **Real Gaia DR4 (`1,054` unique scored across `F25–F32` hunt [`268`], `F20–F24` holdout [`133`], and re-scored `pilot`–`phase12` [`653`]):** `18` `P13_UW+Orbit` triggers cleanly rejected, **`P13: 0 / 1,054`** (`0` errors, `0` unevaluable).
- **Phase 12 & Phase 12b (COMPLETE — blind disjoint `F13–F18` holdout + Galactic selection function):** Locked `P12` (22 modules) and scaled-smooth addendum `P12b` (24 modules) were hashed prior to querying `F13–F18` (`170` scored real Gaia DR4 sources; `1,022/1,022` Galactic-prior holdout events across `73` new stable cadences with `100%` `gaiadr4.ap_xp` `distance_gspphot` and `radius_gspphot` posteriors):
  - **Holdout Ellis:** P10 `39` → P12 `36` → **P12b `36 / 219` (16.44%)** (`−1.37 pp` vs P10; `0.00 pp` extra loss vs P12; `10⁴–10⁵`: 0.0%, `10⁵–10⁶`: **30.1%**, `10⁶–10⁷`: 19.2% / **54.5% in-bounds**).
  - **Holdout Non-Ellis:** P8 `5` → P9 `2` → P10 `1` → P12 `1` → **P12b `0 / 803` (0.00%)**, including **`0/73`** on out-of-distribution DPAC-like 3rd-AL-harmonic `scan_correlated_h3` (descriptive 95% upper bound `0.37%`/event, `4.02%`/cluster).
  - **Real Gaia DR4 (`F13–F18`, `170` scored of `188` selected):** Orig `4`, Expanded+orbit `1`, P8/P9/P10/**P12**/**P12b**: **`0 / 170`**.
- **Phase 11 (COMPLETE — `2,048/2,048` calibration + `448/448` transfer + `165` scored Gaia DR4 sources):** Locked Phase 10 detector evaluated unchanged across 8 nuisance families and 4 new sky cones (F9–F12).
- **Phase 14 (Future Work):** Authenticated ESA Gaia archive access for dense Galactic bulge/plane (`|b| < 5°`, `10⁴+` sources), `≥2,995` independent zero-flag simulation trials (`<0.1%` at 95%), external candidate adjudication, and abundance inference.

## Key Documents
- [Phase 13 sensitivity upgrade & Gaia hunt report](04_results/Week13_Sensitivity_And_Gaia_Hunt_Report.md) | [Phase 13 audit](03_validation/phase13/verification.json) | [Phase 13 protocol](03_validation/phase13/PROTOCOL.md) | [Frozen hashes](03_validation/phase13/frozen_code.json) | [Summary CSVs](03_validation/phase13/)
- [Phase 12 holdout & Galactic selection function report](04_results/Week12_Holdout_And_Selection_Function_Report.md) | [Holdout audit](03_validation/phase12/verification.json) | [Holdout CSVs](03_validation/phase12/holdout/)
- [Phase 12 locked protocol](03_validation/phase12/PROTOCOL.md) | [Phase 12b addendum](03_validation/phase12/ADDENDUM_P12B.md) | [Dev eval report](03_validation/phase12/DEV_EVAL_REPORT.md) | [Frozen hashes](03_validation/phase12/p12b_frozen_code.json)
- [Phase 11 scientific supplement (PDF)](04_results/Ellis_Wormhole_Phase11_Scientific_Supplement.pdf) | [Markdown report](04_results/Week11_Large_Scale_Calibration_Report.md) | [Verification audit](03_validation/phase11/verification.json) | [Completion note](03_validation/phase11/RESOURCE_CHECKPOINT.md)
- [Phase 10 scientific supplement (PDF)](04_results/Ellis_Wormhole_Phase10_Scientific_Supplement.pdf) | [Report](04_results/Week10_Predictive_Influence_Validation_Report.md) | [Archive manifest (`v0.10.0`)](PHASE10_ARCHIVE_MANIFEST.json)
- [Scientific working manuscript (Phases 1–9 PDF)](05_manuscript/Ellis_Wormhole_Gaia_DR4_Scientific_Manuscript.pdf) | [Editable source](05_manuscript/manuscript.md)
- [Historical Phases 1–10 checkpoint & reproduction guide](docs/CHECKPOINT_HISTORY.md)
- [All phase reports & figures](04_results/) | [Analysis code](02_code/) | [Releases & full raw archives](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/releases)

## Phase 11 Completed Results Summary
All Phase 10 detector modules (20 frozen files) and locked thresholds remained unchanged.

| Cohort | Planned / Scored | Source clusters | Ellis (P8 → P9 → P10) | Non-Ellis (P8 → P9 → P10) |
| --- | --- | --- | --- | --- |
| Calibration (reused cadences) | 2,048 / 2,048 (complete) | 64 | 27 → 43 → **40** / 256 (15.6%) | 15 → 26 → **17** / 1,792 (0.95%) |
| Transfer (new stable cadences) | 448 / 448 (complete) | 56 | 13 → 17 → **16** / 112 (14.3%) | 2 → 2 → **1** / 336 (0.30%) |
| Prospective Gaia DR4 (F9–F12) | 196 req → 187 sel → 165 scored | 165 | — | Orig: 2, Wide+Orbit: 0, P9: 0, P10: **0** |

### Surviving Phase 10 False-Flag Modes (18 total: 17 calibration + 1 transfer)
Completing the final 855 calibration events revealed 7 additional P10 false flags, including 1 `double_visit_artifact` survivor:
- **`multivisit_confound`:** 8 / 192 calibration (P9: 9 → P10: 8); 0 / 56 transfer.
- **`visit_artifact`:** 4 / 192 calibration (P9: 10 → P10: 4); post-hoc oracle confirms P10 missed the true corrupted visit in all 4 survivors (`oracle_wide_delta = 0.21–7.96`).
- **`scan_correlated`:** 4 / 192 calibration (P9: 5 → P10: 4) + 1 / 56 transfer (P9: 2 → P10: 1); 2nd-harmonic scan competitor beats Ellis on all 5 survivors (`Δχ² = −16.2` to `−277.2`).
- **`double_visit_artifact`:** 1 / 192 calibration (P9: 2 → P10: 1); oracle removal of both corrupted visits drops `wide_delta` to `0.35`.
- **Zero survivors** for `point` (0/368), `aperiodic_blend` (0/192), `eclipse_blend` (0/192), `eccentric_binary` (0/248), and `variable_blend_point` (0/248).

### Prospective Gaia DR4 Search (F9–F12)
187/196 targets selected (`F10 classified`: 0/9); 165 paired and scored (22 missing one epoch product: 10 photometry, 12 astrometry). The two original-only flags (`5332132220734555136`, `5003416142817303040`) have poor absolute fits, near-bound `thetaE`, and fail wide deletion-refit. Missing sources are not counted as negatives.

## Verification & Smoke Tests
The repository tree stores code, protocols, reports, figures, PDFs, and summary tables; full raw Gaia DR4 epochs, compressed injection arrays, and per-source shards are preserved in the [versioned release archives](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/releases) (the `v0.11.0` cumulative ZIP is split into `.part01` and `.part02`; keep the `v0.10.0` ZIP in its parent directory to verify inherited baselines).

Run local smoke tests without the full raw archive:
```bash
python -m pip install -r 02_code/requirements.txt pytest
python -m compileall -q 02_code 05_manuscript
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase10_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase12_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase13_tests.py
```
These checks also run via [`.github/workflows/smoke-tests.yml`](.github/workflows/smoke-tests.yml).

## Repository Layout
- `01_data/` — Sample selection tables (full raw/derived epochs live in release archives).
- `02_code/` — Analysis pipeline, frozen Phase 1–13 detectors, blind validation, and Gaia hunt scripts.
- `03_validation/` — Locked protocols, SHA-256 manifests, verification JSONs, and summary CSVs.
- `04_results/` — Phase reports, figures, and Phase 10/11 scientific supplement PDFs.
- `05_manuscript/` — Working manuscript (Phases 1–9), synthesis figures, and PDF builder.
- `docs/` — Archived historical checkpoint & reproduction notes (`CHECKPOINT_HISTORY.md`).

## Caveats, Credits & Licensing
- **Statistical scope:** Repeated draws on the same 64 cadences are correlated; Clopper–Pearson bounds are descriptive, not survey-wide false-positive estimates. Bounding an independent false-alarm rate below `0.1%` at 95% confidence with zero flags requires `N ≥ 2,995` independent trials (`29,956` for `0.01%`).
- **Data credit:** ESA/Gaia/DPAC — [Gaia DR4 credit and citation instructions](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/).
- **Pending before external submission:** Authorship, affiliations, contributor statements, and source-code `LICENSE` must be confirmed by the project owner.
