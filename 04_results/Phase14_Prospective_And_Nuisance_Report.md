# Phase 14 Report | Complete Prospective Transfer (`F33–F36`) & Source-Disjoint Nuisance / Compound Stress Calibration (`F25–F32`)

> **Status:** Complete on branch `phase14-complete` (unreviewed exploratory research). **No confirmed astrophysical wormhole or survey-wide exclusion is claimed.**
> **Locks verified:** All `33` modules in [`03_validation/phase13b/frozen_code.json`](../03_validation/phase13b/frozen_code.json), `17` files in [`03_validation/phase13b/FINAL_CODE_HASHES.json`](../03_validation/phase13b/FINAL_CODE_HASHES.json), [`03_validation/phase14/PROTOCOL.md`](../03_validation/phase14/PROTOCOL.md), and [`02_code/phase14_calibrate.py`](../02_code/phase14_calibrate.py) remained byte-identical throughout. No detector parameters were tuned.

## Executive Summary

1. **Independent verification of ChatGPT's Phase 13b leakage fix passed:** Re-running [`02_code/phase13b_tests.py`](../02_code/phase13b_tests.py) on real witness `5330615371426028416/scan_correlated_0` (`n_train = 62, n_test = 18`) confirmed the old full-data warm-start changed held-out predictions by up to `2.954 mas` (point) and `4.261 mas` (Ellis), while training-only `phase13b_detector.py` changed by **`0.0 mas`** across all three models (and training-AL perturbation changed predictions by `0.459–6.809 mas`).
2. **Part A — Prospective `F33–F36` completed (`32/32` sky-disjoint cadences, `448/448` events, `32/32` real unlabeled sources):** Locked `P13b` recovered **`37/96` (`38.54%`)** Ellis (`strict = 37/96`) vs. `P12b`'s **`24/96` (`25.00%`)** — **`+13.54 pp`**, paired cluster-bootstrap (`10,000` draws) 95% CI **`[+8.33, +19.79] pp`**, `P(Δ>0) = 1.0000` — with **`0/352`** non-Ellis flags, **`0/32`** real unlabeled flags, and **`0` errors / `0` unevaluable**.
3. **Part B — Source-disjoint `F25–F32` nuisance & compound stress calibration completed (`68` cadences, `884/884` events, `0` errors):** Canonical (`11` scenarios) produced **`0/528`** stable flags and **`0/220`** variable-stress flags. Compound stress (`2` scenarios) produced **`0/40`** variable-stress flags and **`1/96` stable flag** (`6870374826518906240`, `F28`, `point_plus_scan`).
4. **Protocol §C scaling-gate decision: `NO-GO for scale-up`.** Four of six criteria passed; two did not (`1/96` stable compound `point_plus_scan` false flag, and `<0.1%` iid upper bound requires `≥ 2,995` independent trials vs. `48` stable cadences / `528` canonical events).

---

## 1. Independent Verification of Phase 13b & Earlier Locks

- **Unit & regression tests:** `phase10_tests.py` (`5/5`), `phase12_tests.py` (`11/11`), `phase13_tests.py` (`4/4`), and `phase13b_tests.py` (`3/3`) all passed.
- **Checksums:** All archives in `archives/v0.13.1/SHA256SUMS.txt` and `archives/v0.14.0/SHA256SUMS.txt` matched byte-for-byte.
- **Provenance correction confirmed:** On disk in `03_validation/phase13_on_existing_real/shards/`, the excluded 9-transit `phase12` shard is **`3089372935251242752`** (not `3095656369325529600`, as mistakenly written in earlier `v0.13.0` prose). Historical `v0.13.0` manifest hashes remain untouched.
- **Cross-platform float check on `F33–F36` extension:** Extending the locked `10`-cadence `v0.13.1` `draws.csv` (`140` rows, SHA-256 `09908611…`) to `32` cadences (`448` rows) showed `87` float fields with `max_abs = 7.105e-15` / `max_rel = 1.924e-16` (`~1` IEEE-754 ULP; `0` non-float diffs). The original `140` rows were preserved **byte-identically**, and only the `22` newly acquired cadences (`308` rows) were appended.
- **`phase14_calibrate.py --draw-only`** reproduced `03_validation/phase14/draws_manifest.json` (`884` events, `68` cadences, exact SHA-256 `0797043f…` and `cadences_sha256 = fadbff64…`).
- **Independent `.npz` & CV arithmetic audits:**
  - `phase13b_verify_new.py`: `fresh` `32` clusters / `448/448` `.npz` / `69` CV evidence files (`source_id_disjoint_from_all_previous_samples = true`); `transfer` `16` clusters / `224/224` `.npz` / `25` CV evidence files (`sample_disjoint_from_earlier_injections = true`).
  - `phase14_verify_and_report.py`: `884/884` `.npz` injections matched with **`max_abs_err = 0.0`** across all five arrays (`ratio`, `ccd_shift`, `G_flux`, `AL`, `al_shift`); `42` CV evidence files passed arithmetic checks.

---

## 2. Part A — Complete Prospective Transfer (`F33–F36`, `32/32` Cadences)

| Metric | Value |
| --- | --- |
| Planned / Selected / Paired / Ingested `ok` | `32 / 32 / 32 / 32` (`0` missing) |
| Real unlabeled sources scored (`P13b`) | `32 / 32` (`0` flags, `0` errors) |
| Simulated events / errors / unevaluable | `448 / 448` (`0` errors, `0` unevaluable) |
| `P12b` Ellis / `P13b` Ellis / `P13b_strict` Ellis | `24/96` (`25.00%`) / **`37/96` (`38.54%`)** / **`37/96`** |
| `P12b` Non-Ellis / `P13b` Non-Ellis | `0/352` / **`0/352`** (`95%` UB: `0.85%`/event, `8.94%`/cluster) |

### Paired Source-Cluster Bootstrap (`P13b − P12b`, `10,000` Resamples)

| Subset | Clusters | Ellis Events | `P12b` | `P13b` | Δ (pp) | 95% CI (pp) | `P(Δ > 0)` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **All `F33–F36` Ellis** | 32 | 96 | `24/96` (`25.00%`) | **`37/96` (`38.54%`)** | **`+13.54`** | **`[+8.33, +19.79]`** | **`1.0000`** |
| `v0.13.1` first `10` cadences | 10 | 30 | `9/30` (`30.00%`) | `13/30` (`43.33%`) | `+13.33` | `[+3.33, +23.33]` | `0.9932` |
| `v0.14.0` new `22` cadences | 22 | 66 | `15/66` (`22.73%`) | `24/66` (`36.36%`) | `+13.64` | `[+7.58, +21.21]` | `1.0000` |
| Radius `10⁴–10⁵ km` | 32 | 32 | `2/32` (`6.25%`) | `3/32` (`9.38%`) | `+3.12` | `[0.00, +9.38]` | `0.6439` |
| Radius `10⁵–10⁶ km` | 32 | 32 | `13/32` (`40.62%`) | `18/32` (`56.25%`) | `+15.62` | `[+3.12, +28.12]` | `0.9957` |
| Radius `10⁶–10⁷ km` | 32 | 32 | `9/32` (`28.12%`) | `16/32` (`50.00%`) | `+21.88` | `[+9.38, +37.50]` | `0.9993` |

![Phase 14 Prospective Completion](phase14/Phase14_Prospective_Completion.png)

*Acquisition-wave note:* Recovery gains were nearly identical across the initial `10` (`+13.33 pp`) and recovered `22` (`+13.64 pp`) cadences, showing no severe acquisition-dependent distortion of the paired contrast. Non-Ellis flags were `0` across every single family (`double_visit_artifact`, `eccentric_binary`, `eclipse_blend`, `multivisit_confound`, `point`, `scan_correlated`, `scan_correlated_h3`, `variable_blend_point`, `visit_artifact`).

---

## 3. Part B — Source-Disjoint Nuisance & Compound Stress Calibration (`F25–F32`, `884` Events)

Per `PROTOCOL.md` §B–C, `stable` (`48` sources) and `variable_stress` (`10` `classified` + `10` `unclassified`) are reported separately and never pooled for nominal false-positive estimates; `canonical` (`11` scenarios) and `compound` (`2` engineering stress scenarios) are likewise separated.

| Cohort | Suite | Sources | Events | `P13b` Flagged (`strict`) | Sources Flagged | 95% UB (Event, iid) | 95% UB (Cluster) | Errors / Uneval |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `stable` | `canonical` | 48 | 528 | **`0` (`0`)** | `0` | `0.57%` | `6.05%` | `0 / 0` |
| `stable` | `compound` | 48 | 96 | **`1` (`1`)** | `1` | `4.85%` | `9.51%` | `0 / 0` |
| `variable_stress` | `canonical` | 20 | 220 | **`0` (`0`)** | `0` | `1.35%` | `13.91%` | `0 / 0` |
| `variable_stress` | `compound` | 20 | 40 | **`0` (`0`)** | `0` | `7.22%` | `13.91%` | `0 / 0` |

- `multivisit_confound` survivors after `CV` and `Scan` (`5` stable, `2` variable stress) were all eliminated by `Smooth` (`5 → 0`, `2 → 0`).
- The single `visit_artifact` survivor after `CV` (`1` variable stress) was eliminated by `Scan` (`1 → 0`).
- All canonical nuisance families + `point` lenses yielded **`0 / 748`** flags on `F25–F32` (and `0 / 352` on `F33–F36`).

### Diagnostic Disposition of the Single Compound Stress Flag (`6870374826518906240`)
- **Record:** `F28`, `stable`, `compound`, `point_plus_scan` (injected point lens `t0 = 3468.02 d, tE = 178.87 d, θE = 16.03 mas, u0 = 0.356, πE = 0.085` + additive 3rd-AL-harmonic scan systematic `t0 = 2796.60 d, width = 163.00 d, flux_amp = 0.0942, offset_amp = 0.904 mas`).
- **Why `P13b` fired (`uw_delta = 69.70`, `cv_null_gap = 6,420.13`, `cv_point_gap = +107.57`, `lovo = 32.81`, `l2vo = 30.86`, `strict = True`):**
  - The pure `point` fit recovered the true lens (`t0 = 3467.82 d, tE = 164.99 d, θE = 14.46 mas`, `g_imp = 280,125`), while pure `scan2`/`scan3` (`BIC = +31,162 / +31,117`) and pure `smooth` (`BIC = +1,391`) failed completely because they lack microlensing amplification.
  - Because `P13b` has no **joint `point + scan_harmonic`** competitor, the Ellis model inflated `tE` (`178.9 → 417.4 d`) and `θE` (`16.0 → 68.6 mas`) to absorb the `0.904 mas` harmonic systematic superimposed on the real point-lens centroid curve.

![Phase 14 Nuisance Gate Funnel](phase14/Phase14_Nuisance_Gate_Funnel.png)

---

## 4. Scaling Gate Evaluation (`PROTOCOL.md` §C)

| Criterion | Status | Evidence |
| --- | --- | --- |
| All `32` prospective `F33–F36` sources acquired, ingested, scored | **PASS** | `32/32` paired, `32/32` `ok`, `32/32` real, `448/448` sim |
| Full locked simulation coverage, `0` errors / `0` unevaluable | **PASS** | `448/448` (`F33–F36`) + `884/884` (`F25–F32`), `0 / 0` |
| Positive paired recovery improvement with cluster 95% lower CI `> 0` | **PASS** | `+13.54 pp`, CI `[+8.33, +19.79] pp` |
| Zero non-Ellis flags on prospective `F33–F36` | **PASS** | `0 / 352` |
| Zero flags on new stable canonical **and** compound trials | **FAIL** | `0 / 528` canonical, **`1 / 96` compound (`point_plus_scan`)** |
| Representative `< 0.1%` FP upper bound justified (`≥ 2,995` iid units) | **FAIL** | `48` stable cadences / `528` canonical events (`< 2,995`) |

**Decision: `NO-GO for scale-up`.** Per protocol, no thresholds were retuned on these controls.

---

## 5. Archives & Next Step (Phase 15)

- **New verified Phase 14 delta archives (`archives/v0.14.0/`, `SHA256SUMS.txt`):** `Phase14_Prospective_Validation_{01,02,03}.zip` (`1,044` files) and `Phase14_Nuisance_Calibration_{01,02,03}.zip` (`1,050` files), retaining all `448` + `884` `.npz` arrays, scores, shards, CV evidence, and manifests alongside immutable `Phase14_Gaia_Acquisition_{01,02,03}.zip`.
- **Recommended Phase 15:** Add a locked **joint `point + scan_harmonic` (`k=2,3`)** competitor specifically targeting real-microlensing-plus-systematic superpositions like `6870374826518906240`, validate it blind on fresh sky-disjoint cadences (`≥ 3,000` independent trials needed for `< 0.1%` at 95%), and scale with authenticated ESA Gaia archive access for dense Galactic bulge/plane fields (`|b| < 5°`).

*Data credit: ESA/Gaia/DPAC.*
