# Phase 18 — Pre-Registered Joint OGLE-IV + Gaia DR4 Ellis Wormhole Protocol

Status: **Pre-registered before inspecting any light-curve outcomes or running any Ellis/point scoring.**
Parent release: `v0.17.0` (`2b32a9a`). All frozen Phase 1–17 modules, protocols, archives, and historical NO-GO verdicts remain strictly immutable and unchanged (Gaia-only 10,000-source Survey Gate remains `NO-GO`; original Antigravity Phase 15 A/B witness `4700349128558770560` remains externally unavailable).

---

## 1. Exact Data Releases & Catalogues

1. **ESA Gaia DR4** (`https://gea.esac.esa.int/tap-server/tap/async`, DataLink `RELEASE='Gaia DR4'`, `DATA_STRUCTURE='DATAMODEL_GAIA'`, `RETRIEVAL_TYPE=EPOCH_PHOTOMETRY | EPOCH_ASTROMETRY`; tables `gaiadr4.gaia_source` + `gaiadr4.all_source_flags`; epoch span ~JD `2456898.5–2458868.5`, i.e., `1701–3671` in `TCB JD - 2455197.5`). Credit: ESA/Gaia/DPAC.
2. **OGLE-IV Galactic Disk Microlensing Survey** (Mróz et al. 2020, ApJS 249, 16; `https://ftp.astrouw.edu.pl/ogle/ogle4/galactic_disk_microlensing/`):
   - `table_B1.txt` (all `460` analyzed Galactic plane events, `data.tar.gz`).
   - `table_B2.txt` (all `170` possible/candidate Galactic plane events, `data_c.tar.gz`).
3. **OGLE-IV Early Warning System (EWS) 2014–2019** (Udalski et al. 2015, Acta Astron. 65, 1; `https://www.astrouw.edu.pl/ogle/ogle4/ews/{2014..2019}/`):
   - `lenses.par` (`11,283` raw Bulge alerts across 2014–2019) and individual `phot.dat` (`HJD, I_mag, I_err, seeing, sky`).
   - Official BLG I-band error-bar rescaling: Skowron et al. (2016) `errcorr-OIV-BLG-I.dat` (`https://ftp.astrouw.edu.pl/ogle/ogle4/errorbars/errcorr-OIV-BLG-I.dat`, 100.0% subfield coverage).
4. **OGLE-IV Collection of Variable Stars (`OCVS`) — Non-Lensing Real Variable Controls**:
   - `OCVS/gd/ecl` (`60` Galactic Disk eclipsing binaries, `ident.dat` + `phot_ogle4/I/`).
   - `OCVS/gd/lpv` (`60` Galactic Disk Miras/LPVs, `ident.dat` + `phot_ogle4/I/`, note `HJD - 2450000` prefix restored).
   - Both deterministically sampled via SHA-256 hash ordering in namespace `phase18-ocvs-controls-20261228-v1` restricted to `18° <= l <= 342°`.

**No Paczyński-classifier bias:** Crossmatching queries `gaiadr4.gaia_source` + `gaiadr4.all_source_flags` directly rather than restricting to `gaiadr4.vari_microlensing`, so any Ellis wormhole missed by Gaia's point-lens classifier remains searchable. Membership in `gaiadr4.vari_microlensing` is recorded strictly as diagnostic metadata.

---

## 2. Target Inclusion, Exclusion, Crossmatch & Ambiguity Rules

- **Pre-crossmatch OGLE selection (`N = 3,357` targets):**
  - `OGLE_GD_B1`: all `460` events (no magnitude cut).
  - `OGLE_GD_B2`: all `170` events (no magnitude cut).
  - `OGLE_EWS` (2014–2019): `Tmax(HJD) in [2456898.5, 2458868.5]`, `tau >= 5.0 d`, and `I_bl <= 18.0` (`2,607` events — matching the Gaia DR4 `G - I ≈ +1.29` astrometric precision window).
  - `OCVS_GD_ECL`: `60` SHA-256-selected controls (`18° <= l <= 342°`).
  - `OCVS_GD_LPV`: `60` SHA-256-selected controls (`18° <= l <= 342°`).
- **Gaia DR4 crossmatch:**
  - Indexed cone query radius `2.0 arcsec` around OGLE `(RA_J2000, Dec_J2000)`.
  - Linear proper-motion propagation of Gaia positions from `J2017.5` to `J2000.0` (`dt = -17.5 yr`, zero pm if missing).
  - Primary match radius: **`sep <= 1.0 arcsec`** (`sep_j2000` when PM finite, else `min(sep_j2000, sep_j2017)`).
  - **Ambiguity exclusion:** exclude (`ambiguous_blend_1arcsec`) if any second Gaia DR4 source within `1.0 arcsec` has `G_2 <= G_1 + 2.0 mag`. Resolved neighbors at `1.0–2.0 arcsec` are logged as blending diagnostics.
  - **Deduplication:** if two OGLE alerts map to the same Gaia `source_id`, retain one entry with deterministic priority (`GD_B1 > EWS > GD_B2 > OCVS_ECL > OCVS_LPV`, then smallest separation) and log duplicates.
  - **Epoch availability:** require `has_epoch_photometry = true`, `has_epoch_astrometry = true`, and `astrometric_matched_transits >= 25`. **`ruwe` is NOT cut** during discovery so genuine large-`thetaE` astrometric microlensing events are never discarded; `ruwe`, `non_single_star`, `blended`, `ipd_gof_harmonic_amplitude`, `ipd_frac_multi_peak`, `unreliable_astrometry`, and `unreliable_g_photometry` are logged as systematics checks.
- **Derived epoch quality cuts (applied prior to lock & scoring):**
  - Gaia DR4: exact Phase 8–17 clean AGIS-matched transit selection (`|t_G - t_AL| < 90 s`, `N_matched >= 25`, `>= 4` distinct visits with `gap > 1 d`, rank-5 astrometric design matrix, `FLOOR_F = 0.005`, `FLOOR_A = 0.15 mas`).
  - OGLE-IV `I`-band: `10.0 <= I <= 23.5`, `0 < I_err <= 0.5 mag`, exact Skowron et al. (2016) `errcorr` for `OGLE_EWS`, converted to linear relative flux around median baseline `I_ref` with `FLOOR_F_OGLE = 0.003` and empirical baseline inflation `max(1.0, MAD_norm_baseline)` applied identically to Ellis and all competitors. Require `>= 50` clean OGLE epochs (`>= 20` baseline epochs) and `>= 1` Gaia transit inside `|t - t0_OGLE| < 2 * max(tau_OGLE, 30 d)`.

---

## 3. Time Alignment & Parallax Ephemeris

- OGLE `HJD (UTC)` → Gaia-frame barycentric TCB days since `JD 2455197.5` using exact IERS leap seconds (`TAI - UTC = 34, 35, 36, 37 s`) and TT→TCB drift (`1.550505e-8 * (JD - 2443144.5) * 86400 s`).
- Earth parallax factors `(p_e, p_n)` for OGLE epochs computed via Meeus solar ephemeris (`observer_au_scale=1.0`, verified empirically against real Gaia DR4 transits at `observer_au_scale=1.010` within `< 0.015 AU` in `phase18_tests.py`). Gaia epochs retain archived `(p_e, p_n)`.

---

## 4. Sky-Disjoint Cohort Split (`VAL_SKY` vs `DISCOVERY`)

- **`VAL_SKY` (blind validation cohort, strictly disjoint from Bulge EWS):**
  - `VAL_SKY_GD`: crossmatched `OGLE_GD_B1` / `OGLE_GD_B2` events with **`18° <= l <= 342°`** (`>= 8.5°` from all EWS Bulge events).
  - `VAL_SKY_OCVS_ECL` & `VAL_SKY_OCVS_LPV`: real non-lensing variable controls with **`18° <= l <= 342°`**.
- **`DISCOVERY` (primary real OGLE+Gaia search cohort):**
  - Crossmatched `OGLE_EWS` (2014–2019 Bulge) + `OGLE_GD` events with `l < 18°` or `l > 342°` (deduplicated against EWS).
- Angular separation from all 50 prior Phase 1–17 Gaia cones (`F1–F36`, `R01–R06`, `Q01–Q06`) is computed and logged per source.
- Thresholds are never tuned on `VAL_SKY` or `DISCOVERY`.

---

## 5. Joint Physical Models & Competitors

All models share the same data arrays, weights, and `N_obs = N_I + N_G + N_AL` (`BIC = chi2 + k * ln(N_obs)`).

- **Physical bounds (identical for Ellis & Point-lens):** `tE in [5, 3000] d`, `|u0| in [0.02, 3.0]`, `piE in [0, 3.0]`, `thetaE in [0, 100] mas`, independent chromatic source fractions `f_s,I, f_s,G in [0.05, 1.0]` (Gaia `AL` centroid weighting uses `f_s,G`).
- `null` (`k = 7`): constant `F_base,I`, constant `F_base,G`, 5-parameter astrometry.
- `ellis` (`k = 15`): weak-field Abe (2010) / Toki et al. (2011) Ellis wormhole (`lens.ellis`) jointly driving `I`, `G`, and `AL`.
- `point` (`k = 15`, `Δk = 0`): Paczyński point-lens (`lens.point`) + annual parallax jointly driving `I`, `G`, and `AL`.
- `point_trend` (`k = 19`, `Δk = +4`): `point` + quadratic stellar baseline drifts in both `I` and `G` with deterministic AL-only rectilinear multi-start seeding (addresses Phase 16 `SOLARLIKE` dimming-drift mode).
- `point_free_al` (`k = 16`, `Δk = +1`): `point` with free astrometric blend fraction `f_s,AL in [0.05, 1.0]`.
- `point_scan_k2`, `point_scan_k3` (`k = 17`, `Δk = +2`): `point` + 2nd or 3rd Gaia `AL` scan-angle harmonic.
- `smooth_bump_dip_tied` (`k = 16`, `Δk = +1`): empirical nonnegative Gaussian bump + flanking Gaussian dips at `t0 ± 2w` in both `I` and `G` (shared `t0, w`) + bounded 2D Gaussian centroid displacement projected onto Gaia AGIS CCDs at `t0 + lag*w`.
- `spline_IG_null` (`k = rank_I + rank_G + 5`): best-BIC cubic B-spline baseline (`spacing = 100, 200, 400 d`) independently in `I` and `G` + 5-parameter astrometry.
- `double_point_proxy` (`k = 21`, `Δk = +6`): superposition of two rectilinear Paczyński components in `I` and `G` + two 2D centroid vectors in `AL` (binary-lens/double-flare competitor).
- `point_plus_orbit` (`k = 20`, `Δk = +5`): `point` + elliptical sinusoidal astrometric orbital motion in Gaia `AL` (`P in [30, 4000] d`).

---

## 6. Multiple-Testing Accounting & Candidate Criteria (ALL 8 Required)

Let `N_micro` = total eligible real microlensing events (`DISCOVERY` + `VAL_SKY_GD`), locked strictly before scoring.
Family-wise false-alarm chi² threshold at `alpha_FWER = 0.01`:

`DELTA_CHI2_MIN = max(25.0, 2.0 * ln(N_micro / 0.01))`

A source is classified as a **Joint OGLE+Gaia Ellis Wormhole Candidate** iff `status == 'evaluated'` AND **all 8 criteria pass**:

1. **OGLE `I` brightening:** `Δχ²_I(null -> ellis) >= 50.0` AND sampled `peak_ratio_I >= 1.02`.
2. **Gaia `G` brightening confirmation:** `Δχ²_G(null -> ellis) >= 9.0` AND sampled `peak_ratio_G >= 1.01`.
3. **Gaia `AL` astrometric wobble:** `Δχ²_AL(null -> ellis) >= 16.0` AND `ellis_thetaE >= 0.3 mas`.
4. **Joint Ellis vs all competitors:** `Δχ²_joint(point -> ellis) >= DELTA_CHI2_MIN`, `Δχ²_joint(point_trend -> ellis) >= DELTA_CHI2_MIN`, and `BIC(comp) - BIC(ellis) >= 10.0` for all 8 parameterized/empirical competitors (`point_trend`, `point_free_al`, `point_scan_k2`, `point_scan_k3`, `smooth_bump_dip_tied`, `spline_IG_null`, `double_point_proxy`, `point_plus_orbit`).
5. **Per-channel non-contradiction & joint preference:** `Δχ²_I(point_trend -> ellis) >= 5.0`, `Δχ²_G(point_trend -> ellis) >= -4.0`, and `Δχ²_AL(point_trend -> ellis) >= 3.0`.
6. **Absolute goodness of fit:** `chi2_I / N_I <= 2.5`, `chi2_G / N_G <= 2.5`, and `chi2_AL / N_AL <= 2.5`.
7. **Wing coverage & OGLE single-night deletion:** `>= 1` OGLE epoch with `u < 1.2`, `>= 1` OGLE epoch on each side (`t < t0`, `t > t0`) with `1.2 <= u <= 3.5`, and removing the single most supportive OGLE night leaves `Δχ²_I(point_trend -> ellis) > 0.0`.
8. **Zero-leakage 5-fold visit-balanced conditional Gaia `AL` CV + LOVO:** conditioning on all OGLE `I` + Gaia `G` + training-fold Gaia `AL` only, equal-visit mean squared-pull gap AND delete-best-visit gap both exceed `1e-9` against `null`, `point`, `point_trend`, and `smooth_bump_dip_tied`; refitting after dropping the top-supporting Gaia visit yields `Δχ²_AL(null -> ellis) >= 9.0` and `Δχ²_joint(point -> ellis) >= 15.0`.

Sub-threshold events passing Gates 1–3 with `Δχ²_joint(point_trend/point -> ellis) > 0` are logged separately as `near_miss` diagnostics (never called candidates).

---

## 7. Blind `VAL_SKY` Controls & Synthetic Injections

SHA-256 RNG namespace: `phase18-ogle-gaia-draws-20261228-v1`.
Each eligible `VAL_SKY_GD` cadence receives **16 frozen trials** (1 untouched `observed` + 15 synthetic joint OGLE+Gaia injections on point-lens-subtracted residual backgrounds so real cadence/heteroscedastic noise/outliers/residual systematics are preserved without artificial double-bump collisions):
- `observed` (100% untouched real OGLE `I` + Gaia `G` + Gaia `AL`).
- `r4_ellis`, `r5_ellis`, `r6_ellis` (Galactic-prior throat decades `10^4–10^5`, `10^5–10^6`, `10^6–10^7 km`, chromatic `f_s,I, f_s,G ~ U[0.3, 1.0]`).
- `r4_point`, `r5_point`, `r6_point` (exact matched canonical point-lens twins).
- `point_r4_quad_drift`, `point_r4_cubic_drift`, `point_r4_sin_spot` (chromatic stellar drift/spot modulation + point lens).
- `point_r5_high_piE` (short-`tE` high-parallax point lens).
- `point_chromatic_blend` (extreme `f_s,I` vs `f_s,G` mismatch).
- `point_r5_scan3` (point lens + 3rd Gaia AL scan harmonic, `0.3–1.5 mas`).
- `binary_lens_proxy` (two-component Paczyński double-peak + 2-component centroid wobble).
- `eclipse_dip_flare` (symmetric Gaussian flare + 2–8% flanking dips mimicking Ellis wings + lagged 2D smooth AL shift).
- `multivisit_confound` (flare + Gaia multivisit AL confound).

Each eligible `VAL_SKY_OCVS_ECL` and `VAL_SKY_OCVS_LPV` source receives its untouched `observed` trial.

---

## 8. Pre-Registered Gates

### Technical & Blind Validation Gate (`PASS` requires ALL 8)
1. `unit_tests_pass`: Phase 10, 12, 13, 15, 16, 17-boundary, 17, and 18 tests pass.
2. `blind_complete`: 100% of locked `VAL_SKY` and `DISCOVERY` eligible targets scored (`0` missing).
3. `zero_errors_unevaluable`: `0` errors/unevaluable on `VAL_SKY`.
4. `zero_synthetic_non_ellis_flags`: `0` flags across all synthetic non-Ellis trials in `VAL_SKY`.
5. `zero_ocvs_variable_flags`: `0` flags across all real `OCVS` variable-star controls.
6. `nonzero_ellis_two_decades`: `> 0` Ellis recoveries in at least 2 throat-radius decades in `VAL_SKY`.
7. `zero_unexplained_gd_flags`: `0` unexplained flags on real `VAL_SKY_GD` microlensing events (or full candidate audit).
8. `integrity_audit_pass`: `LOCK.sha256` verified, 100% of `VAL_SKY` `.npz` arrays independently reconstructed (`rtol=1e-8, atol=1e-8`), and 100% of saved CV tables verified.

### Astrophysical Discovery Gate
No astrophysical discovery claim is authorized unless the Technical Gate is `PASS`, a real event passes ALL 8 candidate criteria, and independent follow-up/systematics checks (Gaia `BP/RP` chromaticity, `ruwe`/`nss`/`ipd_gof_harmonic_amplitude`/`ipd_frac_multi_peak`/`blended`, neighbor inspection, OGLE seeing/sky correlation, independent MOA/KMTNet/spectroscopic follow-up) corroborate it. If `0` real events survive, publish an **explicit null** with searched `N`, sensitivity, and Clopper–Pearson upper rate bound.

---

## 9. Lock Manifest (populated immediately after crossmatch & raw fetch, before ANY scoring)

- **Crossmatch metadata (zero light curves inspected):** `3,357` pre-registered OGLE-IV targets queried across `84/84` indexed Gaia DR4 async TAP chunks (`0` failed chunks).
  - `matched_both_mt25` (unambiguous `<= 1.0"`, unique `source_id`, both epoch products, `astrometric_matched_transits >= 25`): **`2,200`** (`1,679` `DISCOVERY_EWS`, `177` `DISCOVERY_GD_BLG`, `232` `VAL_SKY_GD`, `57` `VAL_SKY_OCVS_LPV`, `55` `VAL_SKY_OCVS_ECL`).
  - Excluded: `610` `ambiguous_blend_1arcsec`, `415` `matched_lt25_transits`, `57` `no_gaia_within_2arcsec`, `40` `outside_1arcsec`, `35` `duplicate_gaia_source_id`.
  - Metadata overlap with `gaiadr4.vari_microlensing`: `434 / 2,200` (not used for selection).
  - `crossmatch_all.csv` SHA-256: `e3caeeb3f996039a7134286a0d3600a504c0bca613be1074ec94aa3b913d1081`.
  - `cohort_selected.csv` SHA-256: `dbe1fda599af31d5ec193d1b134f40fc68f74c79190ac2dee23a900e2d710c8c`.
  - Pre-registered FWER threshold (`alpha = 0.01`, `N_micro <= 2,088`): `DELTA_CHI2_MIN = 25.0` (final post-ingest `N_micro` locked inside `lock_meta.json`).

Exact SHA-256 hashes of this protocol, all locked modules, crossmatch tables, cadences, coverage, and synthetic draws are frozen in `03_validation/phase18/blind/LOCK.sha256` (`archives/v0.18.0/Phase18_LOCK.sha256`) strictly before ANY real or synthetic scoring begins.
