# Phase 38 — Physical Population Modelling, Effective Exposure, and Discovery Feasibility

## Scope and authorization

Phase 38 shifts focus from repeated detector validation to quantifying what our completed `3,234`-star null search implies for the physical existence and Galactic abundance of Ellis wormholes, and whether expanding to $10^4$–$10^6$ stars is scientifically justified.

- **No new astronomical search or detector change:** Frozen Detector v5 (`phase30_detector.screen_joint_v5`, `phase22_config.json`, `delta_chi2_min = 25.0`) and `02_code/lens.py` remain untouched. No new epoch light curves are acquired and no historical seal or real-sky result is altered.
- **Preserved real-sky counts:** `0/115` (Phase 31 ASAS-SN), `0/97` (Phase 32 ZTF), `0/2,548` (Phase 33 ZTF), `0/474` (Phase 35B ZTF), `0/3,022` (Primary same-20-cone ZTF), `0/3,119` (all Gaia+ZTF), and `0/3,234` (all surveys).
- **Explicitly authorized read-only Gaia DR4 metadata query (Option A1):** Separately authorized by the user for Phase 38 (`A1`), a single read-only async UWS query against `gaiadr4.gaia_source` retrieves `parallax`, `parallax_error`, `parallax_over_error`, `tentative_parallax_bias`, `distance_gspphot`, `phot_g_mean_mag`, `bp_rp`, `radial_velocity`, `radial_velocity_error`, and `astrometric_params` strictly for the exact `3,234` already-searched `source_id`s (zero epoch downloads, zero new stars). Output is checksum-locked in `03_validation/phase38/data/DATA_LOCK.sha256`.
- **Branching:** Stacked on `phase37-archived-time-coverage` (PR #35 remains unmodified).

## Objective 1 — Resolve the Phase 37 reproducibility discrepancy

Using the two preserved Phase 37 GitHub Actions artifact sets (`53262516895` original vs `53269065180` excluded duplicate), `02_code/phase38_repro_audit.py`:

1. Compares all 6 preparation-audit files, `truth_hidden.csv` (`840` trials), `injection_stats.csv` (`840` trials), and `job_outcomes.csv.gz` (`1,281` jobs) stratified by `trial_kind`.
2. Tests locally with NumPy `2.3.5` whether CPU SIMD feature dispatch (`NPY_DISABLE_CPU_FEATURES` disabling AVX-512) shifts `lens.ellis(u)` (`r**-2`, `r**-3` via `np.power`) while leaving `lens.point(u)` and algebraic `1.0 / (r * r)` bit-for-bit invariant, and directly replays the single discrepant job (`T_e1bc51b6e37af6bf2f7e_V`) under AVX-512 ON vs OFF.
3. Documents what is proven (AVX-512 `np.power` is a sufficient mechanism for Ellis-only ULP receipt divergence) vs what remains runner/libm-specific (the exact duplicate-run CV sign flip on Azure `ubuntu-26.04`), confirms zero impact on real-sky searches and ordinary-lens controls, and specifies CI hardening (`NPY_DISABLE_CPU_FEATURES` + CPU ISA manifest logging).

## Objective 2 — Physically motivated Galactic Ellis wormhole population model

Implemented in `02_code/phase38_population.py`. Following the weak-field Ellis deflection law in Abe (2010, ApJ 725, 787, Eq. 7) and matching `phase36_physics.py`:

$$R_E(a, D_L, D_S) = \left[\frac{\pi}{4}\, a^2\, D_L \left(1 - \frac{D_L}{D_S}\right)\right]^{1/3}, \qquad \theta_E = \frac{R_E}{D_L}, \qquad t_E = \frac{R_E}{v_\perp}, \qquad \pi_E = \frac{D_L^{-1} - D_S^{-1}}{\theta_E}$$

For a star at Galactic coordinates $(l, b)$, distance $D_S$, and heliocentric proper motion $\boldsymbol{\mu}_S$, a wormhole population with local Solar-neighborhood number density $n_0$ ($\mathrm{pc}^{-3}$) and normalized spatial profile $f_{\mathrm{spatial}}(R, z)$ ($f(R_\odot, z_\odot) = 1$, $R_\odot = 8.2\text{ kpc}$, $z_\odot = 0.02\text{ kpc}$) yields:

- **Lensing optical depth (within $u \le 1$):**
  $$\tau(a; l, b, D_S) = n_0 \int_0^{D_S} f_{\mathrm{spatial}}\big(R(D_L), z(D_L)\big)\,\pi R_E(a, D_L, D_S)^2\, dD_L$$
- **Differential event rate entering $|u_0| \in [u_0, u_0 + du_0]$:**
  $$\frac{d^3 \Gamma}{n_0\, dD_L\, dv_\perp\, du_0} = 2\, f_{\mathrm{spatial}}\big(R(D_L), z(D_L)\big)\, R_E(a, D_L, D_S)\, v_\perp\, p(v_\perp \mid D_L, D_S, l, b, \boldsymbol{\mu}_S)$$

Three Galactic population families are evaluated across a 25-point log-spaced throat-radius grid $a \in [10^3, 10^7]\text{ km}$ (including exact anchors $10^4, 10^5, 10^6\text{ km}$):

1. **`halo_isothermal`:** Non-rotating cored isothermal halo $f(r) = (R_\odot^2 + R_c^2)/(r^2 + R_c^2)$ ($R_c = 5.0\text{ kpc}$), isotropic 1D velocity dispersion $\sigma_{\mathrm{halo}} = v_c / \sqrt{2} = 155.56\text{ km/s}$ ($v_c = 220\text{ km/s}$), 2D Rice relative transverse speed distribution incorporating Solar motion $\mathbf{v}_\odot = (11.1, 232.24, 7.25)\text{ km/s}$ and each star's observed proper motion $\boldsymbol{\mu}_S$.
2. **`galactic_disk`:** Double-exponential thin+thick disk ($R_{d,1} = 2.6\text{ kpc}, h_{z,1} = 0.30\text{ kpc}$; $f_{\mathrm{thick}} = 0.12, R_{d,2} = 2.0\text{ kpc}, h_{z,2} = 0.90\text{ kpc}$), flat circular rotation $v_c = 220\text{ km/s}$, 1D dispersion $\sigma_{\mathrm{disk}} = 35\text{ km/s}$ (characteristic relative $v_\perp \sim 45\text{–}60\text{ km/s}$), 2D Rice speed distribution.
3. **`uniform_local` (`v50` and `v220`):** Spatially uniform $f(R, z) = 1$ with isotropic Rayleigh transverse speed distribution ($v_{\mathrm{rms}} = 50\text{ km/s}$ and $220\text{ km/s}$) to isolate lensing geometry and detector sensitivity from Galactic structure assumptions.

Note on physical units: massless Ellis wormholes have zero ADM mass in the Einstein frame, so abundance is quantified strictly in **local number density $n_0$ ($\mathrm{pc}^{-3}$)** (and ratio $n_0 / n_\star$ relative to local stellar density $n_\star \approx 0.1\text{ pc}^{-3}$) plus lensing optical depth $\tau$.

## Objective 3 — Effective observational exposure (peer-review corrected)

Implemented in `02_code/phase38_exposure.py`. For every searched star $i = 1, \dots, 3{,}234$:

1. **Per-star source distance $D_{S,i}$:** Integrated over the Bailer-Jones EDSD distance posterior $P(D_S \mid \varpi_i - \varpi_{\mathrm{bias},i}, \sigma_{\varpi,i}, L(l_i, b_i))$. Sensitivity checks compare fixed $L \in \{0.75, 2.50\}\text{ kpc}$, Gaia DR4 `distance_gspphot`, and the fixed $D_S = 2.0\text{ kpc}$ Phase 36/37 benchmark.
2. **Actual survey time coverage and band eligibility:**
   - **Gaia+ZTF (`3,119` stars):** Effective joint overlap window `TCB [3050, 3500]` ($\Delta T = 450\text{ d} = 1.2320\text{ yr}$), weighted per star by its actual fraction of qualifying `tE = 120 d` windows in `[3050, 3500]` (with sensitivity check for unweighted `450 d`). Epochs before ZTF commissioning (`TCB < 3050`) contribute zero ZTF exposure.
   - **Gaia+ASAS-SN (`115` stars):** Three disjoint epochs matching Phase 37 (`early [1900, 2500)` = 600 d, `middle [2500, 3050)` = 550 d, `late [3050, 3500)` = 450 d; total `1,600 d = 4.3806 yr`), stratified by each star's actual `g`-band vs `V`-only eligibility (`has_g_band`).
3. **Matched integration domain and tested vs untested $u_0$ decomposition (peer-review corrections):**
   - Both **`empirical_anchored`** and **`idealized_ceiling`** integrate over the **exact same impact-parameter domain** $u_0 \in [0, 2.0]$ (`INTEGRATION_U0_MAX = 2.0`), and matched $u_0 \in [0, 1.85]$ columns are also reported so empirical-to-ceiling ratios are strictly apples-to-apples.
   - Because Phase 36 tested only two disjoint impact-parameter bands (`u0 ∈ [0.10, 0.35]` and `u0 ∈ [1.15, 1.85]`), every output row explicitly separates:
     - **`tested_box_fraction`:** share of modeled exposure strictly inside the directly tested $(t_E, \theta_E)$ anchor box AND the directly tested $u_0$ union `[0.10, 0.35] ∪ [1.15, 1.85]` (for ZTF) or `[0.10, 0.35]` (for ASAS-SN).
     - **`untested_u0_gap_fraction`:** share of modeled exposure arising inside the directly tested $(t_E, \theta_E)$ box but in the **untested interior $u_0$ gap `(0.35, 1.15)`** (~45–55% of modeled ZTF exposure at $a = 10^5\text{–}10^6\text{ km}$), which is targeted directly by Phase 39 Objective 2.
   - **`conservative_tested_only` (data-driven lower sensitivity envelope):** Replaces any manual heuristic multipliers with **zero efficiency in the untested `(0.35, 1.15)` gap and outside the tested $(t_E, \theta_E)$ anchor box**, and exact log-space interpolation of the committed Phase 36/37 field-cluster lower 95% confidence bounds (`ci_lo`) strictly inside the directly tested $u_0$ union.

The total effective exposure $\mathcal{E}_{\mathrm{eff}}(a)$ has units of $\mathrm{pc}^3$ (expected detections per unit local number density $n_0 = 1\text{ pc}^{-3}$).

## Objective 4 — Expected detections, model-conditional sensitivity bounds, and discovery feasibility

1. **Expected detections and null probability:** $\langle N_{\mathrm{det}}(a, n_0) \rangle = n_0 \, \mathcal{E}_{\mathrm{eff}}(a)$ and $P(N_{\mathrm{det}} = 0) = \exp(-n_0 \mathcal{E}_{\mathrm{eff}}(a))$ across $n_0 \in [10^{-6}, 10^2]\text{ pc}^{-3}$.
2. **Model-conditional Poisson sensitivity bounds (NOT formal frequentist abundance confidence limits):** For `0` observed flags,
   $$n_{0,95}(a) = \frac{-\ln(0.05)}{\mathcal{E}_{\mathrm{eff}}(a)} = \frac{2.99573}{\mathcal{E}_{\mathrm{eff}}(a)}$$
   is reported strictly as a **model-conditional sensitivity bound** (conditional on the assumed Galactic density/velocity profile and efficiency surface) for `primary_same_20_cones` (`3,022`), `all_gaia_ztf` (`3,119`), and `all_surveys` (`3,234`), with shared-field correlation relaxation via Kish $N_{\mathrm{eff}}(\rho)$ across $\rho \in \{0, 0.01, 0.05, 0.10\}$.
3. **Survey-scaling feasibility ($N = 10^4, 10^5, 10^6$ stars):** Compares (a) continuing the current Northern $|b|=14^\circ$ Gaia DR4 + ZTF architecture (`1.23 yr` overlap), (b) full 5.5-year Gaia DR4 + ground overlap at $|b|=14^\circ$, and (c) an **idealized-transfer upper benchmark** for deep Galactic disk/bulge sightlines ($|b| \approx 3^\circ$, $D_S = 7.5\text{ kpc}$, 5.5-year overlap) that assumes isolated-star Detector v5 performance transfers unchanged — an assumption explicitly deferred for empirical testing in **Phase 39**.

## Integrity and verification

- Unit tests (`tests/test_phase38.py`) verify exact analytic Beta-function optical depth, Paczyński's $\Gamma \cdot \frac{\pi}{2}\langle t_E \rangle = \tau$ identity, Abe (2010) parity with `phase36_physics.py`, EDSD distance posterior normalization, Phase 36/37 efficiency calibration parity, matched-domain `_UEffGrid` lookup and `tested + untested_gap` decomposition, and the Objective 1 SIMD probe.
- All Phase 38 data and aggregate result files are checksum-locked (`DATA_LOCK.sha256`, `RESULTS_SHA256SUMS.txt`).
