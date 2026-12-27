# Testing Ellis wormhole lensing with Gaia DR4
## Working session 1 — Known-lens benchmark | 26 December 2026

**Status:** Preliminary benchmark passed. Real Gaia DR4 data, not simulated measurements. No sky search and no wormhole candidate claim.

### 1. Question
Can our independent software recover the measured parameters of a known positive-mass lens and favor the ordinary model over an Ellis wormhole model when fitted to identical Gaia observations? Izanamisia (GaiaDR4-ULENS-0826, source ID `4511290951726598656`) is the first positive control. Kaczmarek et al. (2026, Table 3) identify it as a black hole, with an Einstein crossing time of 107.6 (+2.4/−2.4) days and angular Einstein radius 4.68 (+0.37/−0.36) mas.

### 2. What was downloaded
Public ESA Gaia DR4 TAP and DataLink; the manifest records URLs, source ID, file sizes, checksums and retrieval-file times. Unmodified CSVs are in `01_data/raw/`.

| Product | Retrieved | Retained for primary joint analysis |
|---|---:|---:|
| G, BP and RP field-of-view epoch photometry | 99 transits | 95 G transits |
| Epoch astrometry | 101 transits | 95 transits; 839 AF CCDs |
| CCD epoch photometry | 99 transits | 95 transits; 833 AF fluxes (sensitivity check) |
| Gaia catalogue | 1 source | 1 source |

For the 95 retained matched transits, the maximum absolute difference between the flux epoch and the inverse-variance AL time after the barycentric correction is **3.71 seconds**. Identifiers were stored and matched as exact decimal strings, not floating-point numbers.

### 3. Measurement and forward-model validation

- Native astrometric time is converted from ns since J2010.0 TCB into days. The supplied barycentric light-time correction is added for lensing epochs to match G-band barycentric epochs (BJD TCB minus 2455197.5). Native astrometric time is used for the five-parameter proper-motion baseline.
- Along-scan projection is east × sin(scan angle) + north × cos(scan angle). The two parallax factors were transformed back into east/north components using the documented rotation, allowing both models to include annual *relative* lens-source parallax.
- A separate AGIS-mask five-parameter fit with 830 usable CCDs and the catalogue excess noise added in quadrature reproduced the catalogue proper motion and parallax to high accuracy. The negative catalogue parallax is a noisy fitted quantity, not a physical distance.

| AGIS baseline parameter | Refit | Gaia DR4 catalogue |
|---|---:|---:|
| Proper motion RA* (mas/year) | −2.0929 | −2.0969 |
| Proper motion Dec (mas/year) | −8.0274 | −8.0269 |
| Parallax (mas) | −0.0896 | −0.0883 |

- For lensing, the AGIS-use flag is not imposed: the catalogue's ordinary astrometric model could reject genuine lensing shifts. We applied paper-like transit/CCD quality flags, omitted Sky Mapper, clipped only extreme 5-sigma raw AL residuals from the AGIS-mask baseline, and averaged remaining CCDs within each transit with inverse-variance weights. The primary photometric input is the published FoV averaged G flux. A separate CCD-based reproduction uses the corresponding astrometric AF mask and finite photometric values. This is similar to, but not identical to, Kaczmarek et al.'s cleaning, weighting and Bayesian method.
- The Ellis solver passes a comparison against an independent bracketing root solver across 500 angular separations and reproduces a point-source minimum magnification of **0.957797** (4.2203% dimming, at u=1.67087). In the illustrative u0=0.5 trajectory, the minima occur ±171.55 days from t0 for tE=107.6 days. The computed maximum transverse centroid differences from ordinary lensing at u0=0.2, 0.5, 1.0, 1.5 are −0.0333, −0.0826, −0.1559, −0.2039 times thetaE, consistent with Toki et al. (2011), Figure 5. The 0.37 mas illustration in the plan refers to the transverse component, not the maximum full 2D separation (about 1.06 mas for the illustrative scales). Neither is an actual Gaia along-scan difference after independently refitting both models.

### 4. First joint fit
The two models have independently optimized t0, impact parameter (both signs), event duration, microlensing parallax, sky orientation, angular Einstein radius, G baseline flux and five astrometric baseline terms. The source parallax is constrained to 0.01–1 mas for lens fits, reflecting the published benchmark prior range. Baseline coefficients are profiled by weighted least squares; event parameters by multi-start nonlinear least squares. The search is anchored to the peak of this preselected known event; it is not a blind sky scan. The primary run uses a 0.5% flux-error floor and 0.15 mas AL-error floor (provisional, not calibrated on controls); 48 starts per hypothesis across both signs, with 24 and 23 converging to the best ordinary and Ellis minima respectively within 0.01 chi-square.

| Parameter | Published ordinary lens | Independent ordinary lens | Independent Ellis template |
|---|---:|---:|---:|
| tE (days) | 107.6 | 108.350 | 243.540 |
| thetaE (mas) | 4.68 | 4.627 | 9.455 |
| Microlensing parallax | 0.106 | 0.1106 | 0.1214 |
| G chi-square | — | 71.46 | 173.19 |
| AL chi-square | — | 91.69 | 115.89 |
| Joint chi-square | — | **163.15** | **289.09** |

With the same 190 data points and 12 free parameters per model (nominal 178 degrees of freedom), Δχ² = χ²(Ellis) − χ²(point lens) = **125.94**, favoring the ordinary positive-mass lens. The ordinary-lens estimates fall within the published uncertainty intervals: tE differs by +0.70%, thetaE by −1.14%. The two numbers in the Ellis column are template parameters, not evidence that an object has a wormhole radius. No p-value or calibrated detection significance is claimed for this non-nested comparison. Photometry contributes 101.74 and astrometry 24.20 to the joint-fit chi-square gap; these are not separate channel-only refits.

![Benchmark plot](Izanamisia_Benchmark.png)

Lines in the brightness panel connect model predictions at actual Gaia epochs; they do not imply continuous observations. The AL panel shows measurements and model predictions relative to the same fitted ordinary-lens source-motion baseline, not a reconstruction of unmeasured across-scan positions.

### 5. Sensitivity checks

| Fit variant | Ordinary tE (days) | Ordinary thetaE (mas) | Δχ², Ellis minus ordinary |
|---|---:|---:|---:|
| Primary (0.5%, 0.15 mas floors) | 108.35 | 4.627 | 125.94 |
| Formal errors only | 108.52 | 4.611 | 180.74 |
| Larger floors (1%, 0.30 mas) | 108.03 | 4.639 | 71.04 |
| CCD photometry rebuilt with selected CCD mask | 108.36 | 4.632 | 121.41 |
| Drop largest per-transit joint chi-square contributor to the model gap and refit (ID 76562683975344549) | 107.98 | 4.612 | 108.05 |

Every tested sensitivity variant favors the ordinary model. The published parameters are recovered to within the published intervals. The point-source theory visualization below is illustrative only (same geometry, no parallax or blending).

![Theory illustration](Ellis_Theory.png)

### 6. What we have not established

- This is **one known unblended positive-mass event**, not a control population, blind injection-recovery experiment, or detection-efficiency measurement. The benchmark is favorable, but it does not establish whether a real Ellis event is recoverable at a useful false-alarm rate.
- We selected the provisional noise floors and cleaning choices for a first-pass check; these must be calibrated from independent control stars and frozen before holdout testing. Gaia flags known issues with epoch flux uncertainties. Transit averaging reduces within-transit correlation but does not prove errors are independent across visits.
- The primary models are point-source and unblended. The paper favors the no-blend model for this object, but realistic blending, finite sources, variable stars, orbital/binary lenses and independent channel-only refits are outstanding. Our workflow uses weighted least squares rather than reproducing the paper's nested-sampling posterior. Local curvature errors in the JSON are diagnostic only; they are not calibrated credible intervals.
- Relative interpolation is not needed for the matched transits; their reconstructed parallax factors use the small scan-angle variation approximation per transit. We have not assessed a global noise model, external data, selection effects or population constraints.

### 7. Decision and next session
Proceed to the development-control stage, not candidate searching. Expand to 8–12 known ordinary lenses with varied brightness, timescale and crowding, and independently select stable stars and difficult variable/blend controls. Fit flux/astrometry separately and jointly. Build residual-based injections with real visit sampling, finite-source and blending extensions, and retain separate blind truth and field-split validation sets. Estimate a source-level false Ellis rate over the full window scan before applying any search threshold. Under the plan, zero flags in about 300 independent held-out null sources are required to bound that rate at approximately 1% at 95% confidence. The project can deliver a scientifically useful sensitivity map even if no candidates survive.

### Sources and data credit
- Kaczmarek et al. (2026), *Microlensing black holes from Gaia Data Release 4*, https://arxiv.org/abs/2612.06217 (Table 3, Methods and Izanamisia sections).
- Abe (2010), *Gravitational Microlensing by the Ellis Wormhole*, https://arxiv.org/abs/1009.6084.
- Toki et al. (2011), *Astrometric Image Centroid Displacements due to Gravitational Microlensing by the Ellis Wormhole*, https://doi.org/10.1088/0004-637X/740/2/121.
- ESA Gaia DR4 archive documentation, §25.3.1 and §25.12.1, https://gea.esac.esa.int/archive/documentation/GDR4/; local plane coordinates §4.5.1, https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html.
- Data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.
