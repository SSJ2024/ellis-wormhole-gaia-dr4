# Phase 40 Report — Independent Galactic Bulge Survey Pilot (Gaia DR4 + KMTNet)

**Executive verdict — `NO_GO_BULGE_UNDERPERFORMS_NORTHERN` (unfiltered `12.0 <= G <= 16.5` bulge enrollment under frozen Detector v5; `0/371` matched ordinary point-lens false alarms across `742` blinded trials; `0` errors; detection claim `FALSE`; survey-ready `FALSE`):**

Phase 40 executed all eight objectives proposed in Astra's Phase 39 peer review (PR #37) on an independent, alert-free stratified sample of **`100` bright Gaia DR4 stars** (`20` per field across `BLG02`, `BLG03`, `BLG14`, `BLG04`, and `BLG33` on active KMTNet Chip `K` silicon) matched to public **KMTNet I-band DIAPL photometry** (`100/100` matched, `2016–2025`, `0` transport errors) and **Gaia DR4 epoch astrometry & photometry** (`100/100` `EPOCH_ASTROMETRY` + `100/100` `EPOCH_PHOTOMETRY`, `0` failures). No real-sky wormhole search was performed, frozen Detector v5 (`phase30_detector.py`, `delta_chi2_min = 25.0`) was untouched, and no historical seals were opened.

1. **Unbiased usable-star yield (Objectives 1–4):** Of `100` enrolled bright stars (`f_epoch = 150/150 = 100.0%`), **`60/100` (`60%`)** are confirmed distant bulge giants (`54/100` strict; `log g` median `1.54`, `d_L250` median `8.12 kpc`, `27%` foreground stars, `13%` ambiguous), **`96/100`** match KMTNet within `1.0"` (`94/100` within `0.5"`, `73/100` unambiguous single distinct source within `1.0"`), **`93/100`** pass Gaia DR4 v5 cuts, and **`37/100` (`37.0%`)** pass the primary distant-giant usability criteria (`34%` strict; `53%` without `RUWE <= 1.4` and `1"` uniqueness cuts). All usable stars have **`3.56–3.64 yr`** actual Gaia DR4 + KMTNet overlap (`0/100` have 2015 data).
2. **Real-world bulge recovery is ~5× below Phase 39's 6-star OGLE-EWS estimate (Objective 5):** Across `742` frozen Detector v5 jobs (`371` paired Ellis + matched point-lens controls, real star `D_{S,i}` posteriors, `0` errors, **`0/371` false alarms**, `26/26` recovered `t0` within `0.5 tE`), halo `a = 10^6 km` (`u0 ∈ [0.10, 1.85]`, realistic `f_proxy`) recovered **`9/106` (`8.5%`, 95% CP `4.0–15.5%`)** across all `53` usable giants and **`8/74` (`10.8%`)** on the `37` primary giants — vs `50.0%` (`6/12`) in Phase 39's 6 alert-selected OGLE stars. Halo `a = 10^5 km` (`0/53`) and disk `a = 10^6 km` (`0/53`) yielded zero recoveries (`95%` UB `6.7%`).
3. **Astra's Phase 39 overlap hypothesis did NOT replicate causally (Objective 6):** In the predefined paired within-star truncation test across all `53` usable giants (`>= 3.0 yr` natural overlap), scoring the **exact same events** on `full` (`3.64 yr`) vs `trunc_2p11yr` (`2.11 yr`) baselines gave **`6/53` (`11.3%`)** vs **`8/53` (`15.1%`)** (`both = 6`, `full_only = 0`, `trunc_only = 2`, McNemar exact `p = 0.50`). Longer baselines slightly *increased* false rejections from correlated RGB/DIAPL scatter (`failed_cv_point`, `failed_cv_null`). The apparent between-star natural overlap split (`low_ov: 7/44` vs `high_ov: 2/62`, `p = 0.032`) was completely confounded by field-level `e_agis` (`24` of `24` `BLG33` trials landed in `low_ov`).
4. **Why unfiltered bulge fails — and the concrete exploratory clue (Objectives 7–8):** Hierarchical field+star bootstrap (`B = 2,000`, zero manual Phase 22 weighting) requires **`166,057` enrolled (`61,441` usable)** bright stars (`95%` CI `[60,833 .. 1,193,782]`) for `95%` halo `a = 10^6 km` detection at `n_0 = 0.1 pc^-3`, giving **`P(bulge beats Northern 46,632 enrolled) = 0.003`**. Two concrete failure modes explain **`74.5%` (`257/345`)** of all misses: **`failed_abs_chi2_cal` (`140/345 = 40.6%`)** on bright variable RGB giants with `0.22–0.38%` KMTNet errors, and **`failed_joint_epoch_evidence` (`117/345 = 33.9%`)** from inner-bulge `e_agis = 0.15–0.17 mas`. Post-hoc (hypothesis-generating only!), outer `BLG33` (`b = -5.16°`, `e_agis = 0.059 mas`) achieved `37.5%` recovery (`49,404` enrolled), and `NON_VARIABLE` distant giants (`n = 5` primary stars!) achieved `50.0%` (`15,703` usable / `31,406` Gaia-preselected).

---

## 1. Objectives 1 & 2 — Alert-Independent Selection, Active-Silicon Geometry, and Giant Classification

Full catalog: [`results/cohort_100_catalog.csv`](results/cohort_100_catalog.csv); summary: [`results/stage_a_summary.json`](results/stage_a_summary.json).

- **Pre-acquisition v1.0 → v1.1 geometry catch:** A 4-star/field check on v1.0 exact field centers returned `0/4` KMTNet matches in `BLG04`, `BLG14`, and `BLG33` (and `1/4` miss in `BLG02`) because exact `2° × 2°` field centers fall inside KMTNet's central 4-chip (`K/M/T/N`) mosaic cross-gap (and `BLG04`'s center lies `3.4'` from globular cluster `NGC 6522`, pushing `n_nbr_2as` to `42`). All 5 cones (`r = 0.10°`) were shifted onto active silicon (**Chip `K`, patch `04/04`**) *before* downloading any KMTNet light curves. For unpaired fields, blind enrollment without CCD footprint matching incurs roughly `~10%` fill-factor loss.
- **Alert independence:** Excluded the union of `6,928` local historical IDs (`OGLE_EWS`, `OCVS`, `VVV`, Phase 18–39 cohorts) plus live `gaiadr4.vari_microlensing` (`0` hits in the checked batches). No distance, color, `log g`, `RUWE`, or crowding pre-filtering was applied at enrollment.
- **Epoch availability:** `150/150` (`100.0%`) checked bright stars (`12.0 <= G <= 16.5`) have both `has_epoch_astrometry` and `has_epoch_photometry` in Gaia DR4.
- **Astrophysical & quality metadata:** `97/100` have Gaia DR4 GSP-Phot `distance_gspphot`, `teff`, `logg`, and `ebpminrp`; `89/100` have finite `RUWE` (`79 <= 1.4`, `10 > 1.4`, `11 NaN`); `49/100` have `gaiadr4.nss_multiplicity` rows; `57/100` are flagged `VARIABLE` (`13 POSSIBLE`, `30 NON_VARIABLE`).
- **Confirmed distant bulge giants (`60/100`; `54/100` strict):** Median `log g = 1.54` (`p10–p90 = 0.23–2.39`), `E(BP-RP)` median `1.34` (`0.54–2.53`), and EDSD distance median **`8.12 kpc`** at `L = 2.50 kpc` (`6.80 kpc` at `L = 1.35`, `9.38 kpc` at `L = 4.00`, `p10–p90 = 4.76–13.76 kpc`). **`27/100` (`27%`)** are foreground stars (`8/20 = 40%` in `BLG02` and `BLG03`!) and `13/100` are ambiguous.

---

## 2. Objectives 3 & 4 — Data Retrieval, DIAPL Calibration, Crossmatch, Overlap & Funnel

Acquisition summaries: [`results/gaia_acquisition_summary.json`](results/gaia_acquisition_summary.json), [`results/kmtnet_acquisition_summary.json`](results/kmtnet_acquisition_summary.json); audit table: [`results/objective4_audit_100stars.csv`](results/objective4_audit_100stars.csv) & [`results/objective4_audit_summary.json`](results/objective4_audit_summary.json).

- **Transport & policy compliance:** Official KMTNet `POST` batch search returned Apache HTTP `403`; the public read-only `GET` endpoints (`?search_type=radec&...` and `?action=download_lc&lcid=...`) returned HTTP `200` for **`100/100`** stars (`138` CSVs including `38` twin overlapping `BLG02/42` & `BLG03/43` streams, `395.0 MB`, `0` errors, `0` no-match). Per KASI policy (no third-party redistribution), raw KMTNet CSVs remain solely in `.gitignore`d `03_validation/phase40/raw_private/`. Gaia DR4 DataLink bulk ZIPs returned **`100/100`** `EPOCH_ASTROMETRY` and **`100/100`** `EPOCH_PHOTOMETRY` (`0` failures).
- **Verified KMTNet `/search/` DIAPL calibration** (against archived `OGLE-2016-BLG-0133` & unsaturated `OGLE-2016-BLG-0442` OGLE-IV + `pySIS` curves):
  - Timestamp zero-point: **`HJD = date + 2400000.0`** (NOT MJD; confirmed from diurnal longitudes across Chile `.84` = `05:14 CLST`, SSO `.28` = `05:43 AEDT`, SAO `.59` = `04:14 SAST`).
  - Flux sign: **positive brightening** `F(t) = F_ref + flux` (`r = +0.97245` on bright `OGLE-2016-BLG-0133`, `r = +0.99321` on unsaturated `OGLE-2016-BLG-0442`).
  - Zero-point: **`I_ZP = 27.90`** (`27.892` measured on `OGLE-2016-BLG-0442`).
- **Seasonal coverage (`2016–2025`):** `100/100` stars span **every year 2016–2025** (`9.67 yr`, **`0/100` in 2015** — confirming Astra's commissioning caveat). Typical bulge seasons provide `234–261` unique observed days per `240–263 d` window (`~110–125 d` annual solar conjunction gap). In `2020`, raw epochs fell `~62–72%` while unique days stayed at `195–211`. Median raw epochs: `BLG02 = 66,694`, `BLG03 = 65,564`, `BLG04 = 24,754`, `BLG14 = 24,707`, `BLG33 = 11,509`.
- **Crossmatch reliability & ambiguity:** `94/100` within `0.5"`, `96/100` within `1.0"` (`p50 = 0.061"`, `p84 = 0.118"`, `p95 = 0.948"`, `max = 2.36"`). Within `1.0"`, `73/96` (`76%`) are uniquely single distinct objects (`23` have `>= 2` distinct entries within `1.0"`, and `97/99` within `2.0"`).

### Per-field unbiased summary (`20` enrolled bright Gaia stars per field)

| Field (cadence, `b`) | Giants (`strict`) | `Gaia v5` OK | KMT `<=1"` (`unambig`) | Usable prim. (`no RUWE`) | Overlap med (`yr`) | Gaia `n_al` / AL err (`mas`) | KMT `err_scale` / binned rel. err | `f_frac_4as` med |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`BLG02`** (`0.5h`, `-1.04°`) | `6` (`5`) | `20` | `19` (`15`) | `4` (`6`) | `3.64` | `63` / `0.191` | `1.29×` / `0.25%` | `0.854` |
| **`BLG03`** (`0.5h`, `-1.96°`) | `10` (`8`) | `19` | `19` (`15`) | `8` (`10`) | `3.56` | `71` / `0.187` | `1.27×` / `0.25%` | `0.781` |
| **`BLG14`** (`1.0h`, `+2.41°`) | `16` (`16`) | `18` | `19` (`15`) | `12` (`14`) | `3.64` | `45` / `0.202` | `1.00×` / `0.22%` | `0.862` |
| **`BLG04`** (`1.0h`, `-3.33°`) | `14` (`12`) | `17` | `19` (`10`) | `5` (`11`) | `3.64` | `54` / `0.183` | `2.14×` / `0.53%` | `0.559` |
| **`BLG33`** (`2.5h`, `-5.16°`) | `14` (`13`) | `19` | `20` (`18`) | `8` (`12`) | `3.64` | `63` / `0.191` | `1.68×` / `0.69%` | `0.771` |
| **Total (`100` stars)** | **`60` (`54`)** | **`93`** | **`96` (`73`)** | **`37` (`53`)** | **`3.64`** | **`61` / `0.188`** | **`1.44×` / `0.35%`** | **`0.836`** |

**Sequential mutually exclusive funnel (`100` enrolled):** `100 → 60` (`-40` not distant giant) `→ 55` (`-5` Gaia v5 `<25` transits) `→ 55` (`-0` KMT `>1.0"`) `→ 44` (`-11` ambiguous `>=2` in `1.0"`) `→ 43` (`-1` KMT parse fail) `→ 43` (`-0` overlap `<1.5 yr`) **`→ 37`** (`-6` `RUWE > 1.4` or `NaN`).

![Phase 40 unbiased survival funnel, giant classification CMD, and Gaia DR4 + KMTNet overlap](results/bulge_pilot_quality_funnel.svg)

---

## 3. Objectives 5 & 6 — Blinded Physical Injections, Blending & Paired Duration Tests

Locked injection table: [`results/objective5_injection_lock.csv`](results/objective5_injection_lock.csv) (SHA-256 `c639b2938c475236...`, locked *before* scoring); full results: [`results/objective5_trials.csv`](results/objective5_trials.csv) & [`results/objective5_summary.json`](results/objective5_summary.json).

All `742` frozen Detector v5 jobs (`371` Ellis + `371` matched point-lens controls) across `53` usable distant bulge giants (`37` primary) completed with **`0` errors**, **`0/371` (`0.0%`) point-lens false alarms**, and **`26/26` (`100%`)** detected Ellis events recovering `t0` within `0.5 tE` (median `|t0_err|/tE = 0.0056`, max `0.1762`). Source distances `D_{S,i}` were drawn from each star's Gaia DR4 EDSD (`L = 2.5 kpc`) posterior.

| Arm | Throat / model / blending | All 53 usable giants (`95%` CP CI) | Primary 37 giants | Point-lens FP |
|---|---|---:|---:|---:|
| **`halo_a1M_full_fproxy`** | `10^6 km`, halo, `u0 ∈ [0.10, 1.85]`, `f_proxy` | **`9/106` (`8.5%`, `4.0–15.5%`)** | **`8/74` (`10.8%`)** | `0/106` |
| **`halo_a1M_full_unblended`** | `10^6 km`, halo, `u0 ∈ [0.10, 1.85]`, `f = 1.0` | `3/53` (`5.7%`, `1.2–15.7%`) | `3/37` (`8.1%`) | `0/53` |
| **`dur_pair_full`** | `10^6 km`, halo, `u0 ∈ [0.10, 1.15]`, full `3.64 yr` | **`6/53` (`11.3%`, `4.3–23.0%`)** | `6/37` (`16.2%`) | `0/53` |
| **`dur_pair_trunc_2p11yr`** | `10^6 km`, halo, `u0 ∈ [0.10, 1.15]`, trunc `2.11 yr` | **`8/53` (`15.1%`, `6.8–27.6%`)** | `8/37` (`21.6%`) | `0/53` |
| **`halo_a100k_full_fproxy`** | `10^5 km`, halo, `u0 ∈ [0.10, 1.85]`, `f_proxy` | **`0/53` (`0.0%`, `0.0–6.7%`)** | `0/37` (`0.0%`) | `0/53` |
| **`disk_a1M_full_fproxy`** | `10^6 km`, disk, `u0 ∈ [0.10, 1.85]`, `f_proxy` | **`0/53` (`0.0%`, `0.0–6.7%`)** | `0/37` (`0.0%`) | `0/53` |

### Objective 6 — Predefined Duration & Blending Comparisons

- **Controlled paired truncation (causal test):** `both_det = 6`, `full_only = 0`, **`trunc_only = 2`**, `neither = 45` (McNemar exact **`p = 0.50`**; median `1328.6 d` vs `769.9 d`). Both `trunc_only` cases occurred in `BLG14` (`4060390652140379776`: `failed_cv_point` on full even at `Δχ²_pt = 330,769, Δχ²_AL = 509.7`; `4060400479027008896`: `failed_cv_null` on full), showing longer baselines add correlated KMTNet/RGB scatter that trips frozen v5 gates rather than boosting recovery.
- **Paired blending check:** `unblended = 3/53` vs paired `f_proxy = 2/53` (`unblended_only = 1`, `fproxy_only = 0`, McNemar `p = 1.0`, median `f_proxy = 0.793`). Blending alone is NOT the primary bottleneck.
- **Between-star natural overlap split (confounded):** `low_ov (<1328.6 d): 7/44` vs `high_ov (>=1328.6 d): 2/62` (`Fisher p = 0.032`) — completely confounded by field (`BLG33` contributed `24` of `44` `low_ov` trials and `0` of `62` `high_ov` trials, `e_agis = 0.078` vs `0.170 mas`).

### Why `345` Ellis injections were missed (and by-field breakdown)

- **Miss breakdown across all `345` missed Ellis trials:** **`failed_abs_chi2_cal`: `140` (`40.6%`)**; **`failed_joint_epoch_evidence`: `117` (`33.9%`)**; `failed_point_trend_bic`: `19`; `failed_point_trend_equal`: `16`; `failed_competitor_spline_null`: `15`; `failed_joint_point`: `9`; `failed_cv_null`: `7`; others: `22`. Spot-checking bright `VARIABLE` giants (`BLG04 4050274973300499584`, `BLG33 4050452097723433984`) showed only `0.41–0.48%` KMTNet `flux_mad`, yet because `binned_rel_err` is `0.22–0.38%`, `red_chi2_flat` reaches **`2.04–5.77`**, tripping `failed_abs_chi2_cal` even at `Δχ²_joint_point = 20,966–44,038` and `Δχ²_AL_null = 157`. In `halo_a1M_full_fproxy`, `20/106` (`17/74` primary) failed `abs_chi2_cal` despite both `Δχ²_AL >= 25` AND `Δχ²_pt >= 25`.
- **By field (`e_agis` drives astrometric survival):** `BLG02` (`e_agis = 0.155 mas`): `0/42` (`0.0%`); `BLG03` (`0.146 mas`): `0/70` (`0.0%`); `BLG04` (`0.162 mas`): `1/77` (`1.3%`); `BLG14` (`0.171 mas`, `44` transits): `7/98` (`7.1%`); **`BLG33` (`b = -5.16°`, `e_agis = 0.059 mas`, `63` transits): `18/84` (`21.4%` overall, `6/24 = 25.0%` in `halo_a1M`, `5/12` in `dur_pair`).**

![Phase 40 blinded Detector v5 recovery and paired duration test](results/bulge_pilot_injections_and_duration.svg)

---

## 4. Objectives 7 & 8 — Hierarchical Discovery Potential & Astra Break-Even Verdict

Full tables: [`results/objective7_feasibility_bootstrap.csv`](results/objective7_feasibility_bootstrap.csv), [`results/objective7_per_star_exposure.csv`](results/objective7_per_star_exposure.csv), [`results/objective7_8_summary.json`](results/objective7_8_summary.json).

Using **zero manual weighting with Phase 22** and hierarchical cluster bootstrapping (`B = 2,000`: resample fields → stars within fields → Gaia DR4 `D_{S,i}` posterior draws), targeting `95%` detection at `n_0 = 0.1 pc^-3` (vs full `5.5 yr` Northern `|b|=14°` benchmark **`46,632` enrolled / `41,036` usable**):

| Scenario | Usable yield (`95%` boot) | Mean eff. | Usable req. (`pt`) | **Enrolled req. (`pt`, `95%` field+star CI)** | `P(beats Northern 46,632)` |
|---|---:|---:|---:|---:|---:|
| **`halo_1M_primary_actual_ov_fproxy`** (DR4 `3.64 yr`, `L=2.5`) | **`37.0%` (`28–47%`)** | **`10.8%`** | **`61,441`** | **`166,057` (`60,833 .. 1,193,782`)** | **`0.003`** |
| `halo_1M_noruwe_actual_ov_fproxy` (`3.64 yr`, no `RUWE`/ambig) | `53.0%` | `8.5%` | `83,532` | `157,607` (`63,403 .. 2,129,390`) | `0.002` |
| `halo_1M_primary_actual_ov_unblended` (`f = 1.0`) | `37.0%` | `8.1%` | `48,590` | `131,325` (`38,864 .. 1,216,404`) | `0.045` |
| `halo_1M_primary_5yr_extrap_fproxy` (`5.0 yr` linear extrap.\*) | `37.0%` | `10.8%` | `44,678` | `120,751` (`46,470 .. 868,357`) | `0.024` |
| `halo_1M_primary_fixed75_actual_ov` (fixed `D_S = 7.5 kpc`) | `37.0%` | `10.8%` | `52,274` | `141,281` (`50,922 .. 1,215,504`) | `0.011` |
| `halo_1M_primary_L135_actual_ov` (`L = 1.35 kpc`) | `37.0%` | `10.8%` | `80,174` | `216,686` (`80,329 .. 1,505,935`) | `0.000` |
| `halo_1M_primary_L400_actual_ov` (`L = 4.00 kpc`) | `37.0%` | `10.8%` | `53,022` | `143,302` (`54,422 .. 843,514`) | `0.007` |
| `halo_100k_primary_actual_ov` | `37.0%` | `0.0%` | — | — | `0.000` |
| `disk_1M_primary_actual_ov` | `37.0%` | `0.0%` | — | — | `0.000` |

- **Against Astra's conditional break-even thresholds:** Measured unfiltered yield (`37.0%` primary; `~33.3%` including unpaired mosaic cross-gap) sits **below** the `2.11 yr` threshold (`61.2%`) and above the `5.0 yr` threshold (`24.7%`), yet because actual unbiased efficiency (`10.8%`) is nearly **`5×` below Phase 39's `50.0%` alert-star estimate**, the *actual* Phase 40 empirical break-even yield (`61,441 / 46,632 = 131.8%`) is **mathematically impossible (`>100%`)** under unfiltered enrollment and frozen Detector v5.
- **Post-hoc exploratory clues (strictly hypothesis-generating — NOT primary claims):**
  - **Outer bulge `BLG33` (`b = -5.16°`, `8` primary stars):** `40%` yield, `37.5%` recovery → `19,761` usable / `49,404` enrolled (nearly tying Northern `46,632`).
  - **Gaia DR4 `phot_variable_flag == 'NON_VARIABLE'` distant giants (`n = 5` primary stars, `7/10` in `BLG33`!):** `6/16` (`37.5%`) in `halo_a1M` vs `1/18` (`5.6%`) `POSSIBLE` and `2/72` (`2.8%`) `VARIABLE` (**`13.4×` contrast**, median `e_agis = 0.059` vs `0.171 mas`!). On `n = 5` primary stars (`50.0%` recovery), `usable_req_95 = 15,703` (`31,406` Gaia-preselected; `314,059` unfiltered). Both require an independent prospective pilot before relying on them.

![Phase 40 usable yield vs Astra break-even thresholds and hierarchical enrolled-star requirements](results/bulge_pilot_feasibility_breakeven.svg)

---

## 5. KMTNet Citations, Acknowledgments & Reproducibility

- **Citations:** Kim, S.-L., Lee, C.-U., Park, B.-G., et al. 2016, *JKAS*, 49, 37; Lee, C.-U., Kim, S.-L., Cha, S.-M., et al. 2014, *Proc. SPIE*, 9145, 91453T.
- **Acknowledgment:** This research has made use of the KMTNet system operated by the Korea Astronomy and Space Science Institute (KASI) at three host sites of CTIO in Chile, SAAO in South Africa, and SSO in Australia. Raw KMTNet observational CSVs are not redistributed in this repository.
- **Publication note:** Per KMTNet policy (`https://kmtnet.kasi.re.kr/kmtnet-eng/02/`), any peer-reviewed paper incorporating KMTNet data must include "KMTNet" in the title/abstract and coordinate KASI co-authorship.
- **Determinism:** Python `3.12.16`, NumPy `2.3.5`, SciPy `1.17.0`, Pandas `2.2.3`; `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `NPY_DISABLE_CPU_FEATURES="AVX512F,AVX512_SKX,AVX512_CLX,AVX512_CNL,AVX512_ICL,AVX512_SPR"`. Checksums verified in [`results/RESULTS_SHA256SUMS.txt`](results/RESULTS_SHA256SUMS.txt).
