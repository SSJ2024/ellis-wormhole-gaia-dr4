# Phase 40 Protocol — Independent Galactic Bulge Survey Pilot (Gaia DR4 + KMTNet)

## Scope, Authorization, and Data Policy

This protocol pre-specifies **Phase 40** in response to Astra's Phase 39 peer review (PR #37, Option 2: hold off on merging the PR stack and preparing a final manuscript until an independent, alert-free Galactic bulge pilot tests real-world usable-star yield, baseline overlap, distance/giant purity, and duration dependence).

- **User authorization:** Explicit instruction (*"Follow Astras steps."*, 2027-01-02) adopting Astra's 8-objective Phase 40 pilot, including public anonymous retrieval of `100` bright Gaia DR4 stars and their KMTNet Photometry Database I-band light curves (`https://kmtnet.kasi.re.kr/search/`).
- **KMTNet data policy compliance (`https://kmtnet.kasi.re.kr/kmtnet-eng/02/`):** Public KMTNet data are open for access and use, and **third-party redistribution of raw observational data is prohibited**. Raw KMTNet light curves and raw Gaia epoch downloads are stored solely in `.gitignore`d local directories (`03_validation/phase40/raw_private/`). Only acquisition hashes, non-observational status/summary metadata, derived statistics, scripts, SVG figures, and validation reports are committed to GitHub. Required citations: Kim et al. (2016, JKAS, 49, 37) and Lee et al. (2014, Proc. SPIE, 9145, 91453T), plus the standard KASI/KMTNet (CTIO, SAAO, SSO) acknowledgment. Any future peer-reviewed manuscript using KMTNet data must also follow KMTNet's title/abstract and KASI co-authorship policy.
- **No real-sky wormhole search:** Phase 40 is strictly a feasibility, data-quality, and blinded-injection pilot. **Frozen Detector v5** (`02_code/phase30_detector.py`, `archives/v0.22.0/phase22_config.json`, `delta_chi2_min = 25.0`) and `02_code/lens.py` remain untouched. No real-sky candidate search is executed, no historical seals are opened, and **detection claim remains `FALSE`**.
- **Branching:** Stacked on `phase39-bulge-feasibility` (PR #37) as `phase40-bulge-pilot` (PR #38).
- **Determinism:** Every Phase 40 Python run and CI job pins:
  - `OPENBLAS_NUM_THREADS=1`
  - `OMP_NUM_THREADS=1`
  - `MKL_NUM_THREADS=1`
  - `NPY_DISABLE_CPU_FEATURES="AVX512F,AVX512_SKX,AVX512_CLX,AVX512_CNL,AVX512_ICL,AVX512_SPR"`

---

## Objective 1 — Alert-Independent Stratified Selection (`N = 100` Stars Across `5` Fields)

Five diverse KMTNet Galactic bulge fields from the official field map (`https://kmtnet.kasi.re.kr/search/`) spanning cadence tiers (`0.5 hr`, `1.0 hr`, `2.5 hr`), both Galactic hemispheres (`b < 0` and `b > 0`), and crowding/extinction regimes (`|b| = 1.65°–5.77°`), `20` stars per field (`100` enrolled total):

| Field | Cadence Tier | Chip `K` Patch `04/04` Cone Center (RA, Dec deg) | Approx `(l, b)` deg | KMTNet Star Count | Regime |
|---|---|---|---:|---:|---|
| `BLG02` | `0.5 hr A` | `(268.0475, -28.5677)` | `(+1.06, -1.04)` | `20.7M` | Core prime, extreme crowding/extinction (overlaps `BLG42`) |
| `BLG03` | `0.5 hr A` | `(269.9567, -27.4893)` | `(+2.83, -1.96)` | `21.8M` | Prime southern bulge (overlaps `BLG43`) |
| `BLG14` | `1.0 hr` | `(263.6080, -28.3375)` | `(-0.80, +2.41)` | `23.0M` | Dense northern bulge (`b > 0`) |
| `BLG04` | `1.0 hr` | `(270.4590, -29.5182)` | `(+1.29, -3.33)` | `19.6M` | Intermediate `|b|`, clean of NGC 6522 |
| `BLG33` | `2.5 hr` | `(272.8333, -29.5469)` | `(+2.26, -5.16)` | `14.2M` | Outer low-extinction, low-crowding test field |

- **v1.1 active-silicon cone placement (pre-acquisition geometry fix):** A 4-star/field pre-flight probe on v1.0 exact field centers found `0/4` KMTNet matches in `BLG04`, `BLG14`, and `BLG33` (and `1/4` miss in `BLG02`) because the exact `2° × 2°` field center falls inside the central cross-shaped mosaic gap between chips `K, M, T, N` (single-pointing fields lack an offset `BLG4x` pair; moreover `BLG04`'s center lies `3.4'` from globular cluster `NGC 6522`, causing `n_nbr_2as` up to `42`). All 5 cones were re-centered squarely onto active silicon (`chip K, patch 04/04`, `r = 0.10°`) **before** downloading any KMTNet light curves or scoring any stars. The v1.0 cross-gap diagnostic is preserved as a real survey fill-factor note (`~10%` loss in unpaired fields unless Gaia targets are matched directly to active CCD footprints).
- **Brightness cut (unbiased pre-enrollment):** `12.0 <= phot_g_mean_mag <= 16.5` in `gaiadr4.gaia_source`. No pre-filtering on distance, color, `logg`, `RUWE`, `astrometric_excess_noise`, or neighbor crowding is applied at enrollment, so the downstream survival funnel measures **true unbiased yield**.
- **Alert-independence exclusions:** Exclude any `source_id` present in:
  1. `03_validation/phase32/results/historical_exclusions_gaia.csv` (all historical Phase 18–31 cohorts including `OGLE_EWS`, `OCVS`, `VVV`),
  2. `03_validation/phase38/data/searched_stars_3234.csv` (all Phase 31/32/33/35B real-sky searched stars),
  3. `archives/v0.19.0/phase19_completeness_ledger.csv` (all 2,385 Phase 18/19 low-latitude stars),
  4. `gaiadr4.vari_microlensing` (queried live via async UWS TAP per cone/ID batch).
- **Deterministic ranking:** Rank all alert-independent bright stars in each cone by `SHA256("phase40-kmtnet-bulge-pilot-20270102:" + field + ":" + source_id)`. Walk down the ranked list checking `gaiadr4.all_source_flags` (`has_epoch_astrometry = true AND has_epoch_photometry = true`) until `20` stars are enrolled per field (`100` total), recording the exact checked count and `has_epoch` survival fraction (`f_epoch`) for unbiased funnel accounting.

---

## Objective 2 — Distant Bulge Giant Classification & Astrometric Quality

For all `100` enrolled stars (before downloading any KMTNet light curve), fetch `gaiadr4.gaia_source` astrophysical and quality fields (`parallax`, `parallax_error`, `parallax_over_error`, `tentative_parallax_bias`, `distance_gspphot`, `teff`, `logg`, `ebpminrp`, `phot_g_mean_mag`, `phot_bp_mean_mag`, `phot_rp_mean_mag`, `bp_rp`, `pmra`, `pmdec`, `pmra_error`, `pmdec_error`, `ruwe`, `astrometric_excess_noise`, `astrometric_matched_transits`, `visibility_periods_used`, `ipd_frac_multi_peak`, `phot_variable_flag`, `radial_velocity`, `classprob_dsc_combmod_star`), `gaiadr4.nss_multiplicity`, and `24"` Gaia neighbor crowding (`n_nbr_2as`, `f_frac_4as`, `f_frac_16as`, `n_brighter_16as`).

Compute a bulge-adapted EDSD distance posterior (`L = 2.5 kpc` baseline, sensitivity checked at `L = 1.35 kpc` and `L = 4.0 kpc`, with `tentative_parallax_bias` subtraction), de-reddened approximate absolute magnitude `M_G ≈ G - 5 log10(d_pc / 10) - A_G` (`A_G ≈ 1.89 * ebpminrp` when `ebpminrp` is finite), and classify each star deterministically into:
- **`confirmed_distant_giant`**: `(d_med >= 4.0 kpc OR (parallax_corr < 0.30 mas AND parallax_over_error_corr < 3.0 AND (logg < 3.5 OR M_G_est < 2.5)))` AND `(logg < 3.5 OR (teff <= 5600 AND M_G_est < 2.5) OR (bp_rp >= 1.2 AND parallax_corr < 0.30 mas))` AND NOT strongly constrained foreground (`not (parallax_over_error_corr >= 5.0 and parallax_corr > 0.35)`).
- **`foreground_star`**: `parallax_corr > 0.35 mas AND parallax_over_error_corr >= 4.0` (equivalently `d ≲ 2.9 kpc` at `>= 4σ`), OR `(d_gspphot < 3.5 kpc AND logg >= 3.8)`.
- **`ambiguous_or_intermediate`**: Remaining stars (e.g., mid-disk `2.9–4.0 kpc` or missing GSP-Phot + noisy parallax).

We also report a **strict confirmed giant** sensitivity subset requiring `d_med >= 4.5 kpc AND (logg < 3.2 OR (M_G_est < 1.5 AND teff < 5500))` to bound classification uncertainty (never assuming `D_S = 7.5 kpc`!).

---

## Objective 3 — Public Gaia DR4 Epoch & KMTNet Photometry Retrieval

- **Gaia DR4 epochs:** Batched ESA Gaia DataLink (`USE_ZIP_ALWAYS=true`, `RELEASE=Gaia DR4`, `DATA_STRUCTURE=DATAMODEL_GAIA`, `FORMAT=CSV`) for `EPOCH_ASTROMETRY` and `EPOCH_PHOTOMETRY`, using `phase33_transport.split_payload` integrity verification (exact `source_id`, unique `transit_id`).
- **KMTNet I-band DIAPL photometry:** Retrieved via the official public batch interface at `https://kmtnet.kasi.re.kr/search/` (`batch_init` → `batch_process_one` → `batch_finish` → ZIP download, radius `5.0"` so we can empirically inspect crossmatch ambiguity at `0.5"`, `1.0"`, `2.0"`, and `5.0"`!), keeping `<= 1` active job well within KMTNet's 5-slot limit. Note: if a batch target returns multiple matches, we audit all match separations and record ambiguity rather than silently picking one.

---

## Objective 4 — Empirical Data Quality, Overlap, Blending, Cadence & Crossmatch Audit

On all `100` retrieved stars (broken down by field and giant class):
1. **Crossmatch reliability:** KMTNet match rate within `0.5"`, `1.0"`, `2.0"`, `5.0"`, nearest-neighbor separation distribution, multi-match ambiguity rate, and field/chip overlap.
2. **Actual temporal overlap with Gaia DR4:** Full KMTNet span (note 2015 commissioning vs 2016 full operations!), Gaia DR4 span, joint overlap in days/years, distinct seasons covered, missing-season fraction (incl. ~Nov–Feb solar conjunction and 2020 disruptions), and raw vs 0.5-day binned epoch counts per site (`KMTC`, `KMTS`, `KMTA`).
3. **Photometric noise & blending proxies:** Raw DIAPL mag/flux error distributions, `p2p_norm_MAD` error-bar rescaling factor (`phase19_ephem.p2p_norm_mad`), intra-night scatter, and Gaia-derived blending proxies (`n_nbr_2as`, `f_frac_4as`, `f_frac_16as`, `ipd_frac_multi_peak`, `phot_bp_rp_excess_factor`).
4. **Astrometric quality & Detector v5 survival:** Gaia transit count (`n_al`), `e_agis_mas`, median AL error, `RUWE`, `astrometric_excess_noise`, `nss_multiplicity`, and Detector v5 CCD/transit drop count (`D30.load_gaia_real_v5`).
5. **Usable-star funnel (unbiased):** Exact fraction of enrolled bright Gaia DR4 stars surviving:
   - `f_epoch`: Gaia DR4 has both epoch astrometry and photometry,
   - `f_giant`: classified as distant bulge giant,
   - `f_kmt_match`: unambiguous KMTNet match within `1.0"` (sensitivity checked at `2.0"`),
   - `f_quality_overlap`: Gaia v5 clean `>= 25` transits, `rank >= 5`, `RUWE <= 1.4` (also checked without `RUWE` cut), KMTNet clean binned epochs `>= 100`, joint overlap `>= 1.5 yr` (and `>= 3.0 yr` / `>= 4.0 yr` tiers!).

---

## Objective 5 — Blinded Physical Injections & Matched Ordinary-Lens Controls

On every usable distant bulge giant (with frozen Detector v5, `delta_chi2_min = 25.0`, `phase22_config.json`, SHA-256-locked injection table generated **prior** to scoring):
- **Source distances:** Draw `D_{S,i}` from **each star's actual Gaia DR4 EDSD posterior** (NOT fixed `7.5 kpc`!), clipped to `[0.5, 16.0] kpc`, alongside actual star `(l, b, ra, dec, pmra, pmdec)`.
- **Lens kinematics:** Rate-weighted `D_L` and Rice `v_perp` via `phase39_u0_kinematics.sample_rate_weighted_kinematics` for `halo_isothermal` (primary) and `galactic_disk` (secondary check).
- **Blending sensitivity:** Because non-alert DIAPL tables do not supply a microlensing model `fbl`, score each usable giant under a realistic **blending grid** (`f_s = 1.0` ideal unblended, AND `f_s = f_proxy` derived conservatively from Gaia neighbor flux fraction `f_frac_4as` clipped to `[0.35, 1.0]`, plus a stressed `f_s = 0.5` arm on a deterministic subset if needed to test blending degradation!).
- **Arms (every Ellis trial paired 1-to-1 with an identical-geometry ordinary point-lens control):**
  1. `halo_a1M_full_u010_185`: `a = 10^6 km`, `u0 ∈ [0.10, 1.85]`, **2 independent draws/star** (`f_s = 1.0` and `f_s = f_proxy` — or 2 draws per star at `f_s = f_proxy` + 1 draw at `f_s = 1.0` to measure blending directly!). Let's lock **2 fixed draws per usable star** across the main `full` baseline (`f_s = f_proxy`), plus **1 paired `f_s = 1.0` check** and **1 paired `a = 10^5 km` arm** (`halo_a100k_full`), and **1 `disk_a1M_full` arm**.
- **False-alarm gate:** Record `point_lens_fp / point_lens_total` across every arm (target `0` false alarms; any FP investigated transparently without tuning).

---

## Objective 6 — Predefined Coverage-Duration Comparisons

Two predefined tests specified **before** scoring any injections:
1. **Natural overlap comparison (between-star):** Compare Ellis recovery rate across stars in short vs long natural joint overlap (predefined split at median overlap and at `3.0 yr` / `4.0 yr` if populated), evaluated with cluster-robust Fisher/permutation test (and logistic regression controlling for `G`, `AL_err`, `n_al`, `f_proxy`, `D_S`).
2. **Controlled paired truncation test (within-star — isolates causality!):** For every usable giant with natural joint overlap `>= 3.0 yr`, take the **exact same injected Ellis + point-lens events** placed inside a common `2.11 yr` sub-window (`t_trunc_lo`, `t_trunc_hi`) and score them on:
   - **`full` baseline** (all available Gaia DR4 + KMTNet epochs), vs
   - **`trunc_2p11yr` baseline** (KMTNet restricted strictly to the `2.11 yr` sub-window, matching Phase 39's archived bright EWS overlap!).
   *(And also test `t0` drawn uniformly across the full baseline vs truncated window where appropriate, keeping paired comparisons identical via McNemar's exact test + star/field bootstrap!)*

*(Pre-specified bonus check: compare `2016–2019` 4-year KMTNet+Gaia DR4 overlap directly to `2015–2019` 5-year overlap if 2015 commissioning epochs exist!)*

---

## Objective 7 — Discovery Potential with Star- and Field-Level Uncertainty

- **Zero manual weighting:** Do NOT mix Phase 22 v4 trials with Phase 40 v5 trials using arbitrary relative weights. Report **Phase 40 standalone** efficiency fits and per-star Monte Carlo exposure integrals directly (and show Phase 39 comparison strictly side-by-side).
- **Hierarchical cluster bootstrap (`B = 2,000` replicates):** Resample fields with replacement, then stars within selected fields with replacement (plus draw `D_{S,i}` from each star's distance posterior!). Propagate simultaneously:
  1. Giant purity (`f_giant`),
  2. Epoch & crossmatch & quality/overlap usable yield (`f_usable`),
  3. Measured Detector v5 efficiency vs `(theta_E, t_E, u_0, overlap, f_s)` (with blending uncertainty),
  4. Distance posterior uncertainty (`D_{S,i}`, comparing real posteriors vs `7.5 kpc` assumption),
  5. Baseline duration (`actual measured overlap` vs `5.0 yr` full archival limit — explicitly flagging any extrapolation!).
- Output median and `[2.5%, 97.5%]` (and `p16–p84`) credible/bootstrap intervals for `exposure_per_usable_star`, `exposure_per_enrolled_star`, `usable_stars_required_95`, `enrolled_stars_required_95`, and `n0_95` at `10k` and `100k` enrolled stars.

---

## Objective 8 — Go / No-Go Verdict & Astra's Break-Even Thresholds

Directly evaluate whether the measured unbiased bright-bulge usable-star yield (and resulting `enrolled_stars_required_95` with 95% intervals!) beats the projected full-baseline northern `|b| = 14°` strategy (`46,632` enrolled / `41,036` usable stars for halo `a = 10^6 km`, `n_0 = 0.1 pc^-3`):
- **Astra's conditional `2.11 yr` break-even usable yield:** **`61.2%`**
- **Astra's conditional `5.0 yr` break-even usable yield:** **`24.7%`**
- **Full end-to-end empirical comparison:** Recompute the *actual* break-even yield using Phase 40's newly measured per-usable-star exposure (not just Phase 39's 6-star estimate!), issuing an unambiguous **GO / CONDITIONAL / NO-GO** verdict for a larger real-sky bright-bulge campaign.
