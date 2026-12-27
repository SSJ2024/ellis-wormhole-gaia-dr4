# Ellis wormhole | Phase 4 finite-source physics, physical reach and prospective control test

26 December 2026. No all-sky candidate search or discovery claim. Phase 4 prospective control evaluation locked before new scoring; 58 IDs from the pre-existing 88-source sample. The 30 Phase 3 controls are excluded from prospective counts.

## Prospective Gaia control validation

The same point-source fitter, initial Δχ² and null-improvement thresholds, leave-one-most-influential-transit refit and previously developed non-lensing dip comparison remain unchanged. The three-stage rule is now frozen for this new cohort (see PROTOCOL.md). Catalogue labels are proxy controls and class enrichment prevents a survey-wide false-alarm interpretation. Archive attrition is explicit.

58 new catalogue targets, 58 photometry products, 58 astrometry products, 58 matched-product sources, 58 fits and 58 fully evaluated final flags. New data represent 2 fields. Earlier 30 controls are not re-counted as prospective data.

| Field | Class | Target | Both products | Scored | Initial flags | Robust flags | Final evaluated | Final flags | Final rate (95% exact CI) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| F1 | stable | 29 | 29 | 29 | 1 | 0 | 29 | 0 | 0.0% [0.0, 11.9] |
| F3 | eclipsing | 14 | 14 | 14 | 11 | 10 | 14 | 0 | 0.0% [0.0, 23.2] |
| F3 | other_variable | 15 | 15 | 15 | 2 | 1 | 15 | 0 | 0.0% [0.0, 21.8] |

Cumulative (descriptive only): 88 real controls scored, 21 robust joint flags, 88 fully triaged, 0 surviving. Earlier phase 3 informed model development and must not be counted as independent evidence for the final rule. Binomial intervals are descriptive; field clustering and non-random retrieval prevent strict independence.

## Finite angular source sizes

Uniform disk magnification and centroid computed by integrating weak-field point-image magnification and flux-weighted image position over the stellar disk. The lens-centred polar coordinates remove the central integrable singularity; the outside angular transform smooths the limb. The centroid displacement is measured from the unlensed disk centre. Source radius rho = theta_star/theta_E. No limb darkening, extended throat strong-field corrections, differing stellar colours or surface brightness profiles.

Numerical checks: analytic on-axis Schwarzschild uniform disk magnification, point-source limit, reflection symmetry/on-axis zero shift, positivity and doubled quadrature (96×40 to 192×80). Max relative magnification difference over checks 1.69e-06, max absolute centroid difference in angular lens units 2.00e-06.

| rho | Maximum continuous dimming | Separation of trough (theta_E) | Max radial difference vs ordinary centroid (theta_E; sampled grid) |
| --- | --- | --- | --- |
| 0.0 | 4.220% | 1.671 | 0.225 |
| 0.01 | 4.220% | 1.671 | 0.225 |
| 0.1 | 4.205% | 1.675 | 0.225 |
| 0.5 | 3.875% | 1.773 | 0.218 |
| 1.0 | 3.138% | 2.047 | 0.201 |
| 2.0 | 1.866% | 2.858 | 0.165 |
| 4.0 | 0.787% | 4.762 | 0.118 |

Finite-source theory is already known for Ellis light curves; this implementation connects it with the project pipeline, not a new theoretical discovery. 96 new paired development simulations use eight real Gaia stable-star cadences and residuals, same trajectory per star and same geometry as the Week 3 blending test, varying rho. Fixed errors, no extra blend in this test. Counts across sizes on same stars are correlated.

| Truth | rho | N | Initial | Robust | Final |
| --- | --- | --- | --- | --- | --- |
| ellis | 0.0 | 8 | 6 | 6 | 2 |
| ellis | 0.01 | 8 | 6 | 6 | 2 |
| ellis | 0.1 | 8 | 6 | 6 | 2 |
| ellis | 0.5 | 8 | 6 | 6 | 2 |
| ellis | 1.0 | 8 | 6 | 6 | 4 |
| ellis | 2.0 | 8 | 2 | 1 | 1 |
| point | 0.0 | 8 | 0 | 0 | 0 |
| point | 0.01 | 8 | 0 | 0 | 0 |
| point | 0.1 | 8 | 0 | 0 | 0 |
| point | 0.5 | 8 | 0 | 0 | 0 |
| point | 1.0 | 8 | 0 | 0 | 0 |
| point | 2.0 | 8 | 0 | 0 | 0 |

The point-source fitter is deliberately unchanged, so response can be nonmonotonic and parameter estimates biased for large stars. The dip veto removes true simulated events as well. No independent completeness estimate.

## Map angular lens scale to physical throat size

Abe (2010) / Toki et al. (2011) weak-field expression: theta_E^3 = pi/4 × a^2 × (D_S−D_L)/(D_L^2 D_S), with theta_E in radians and Euclidean Galactic distances. t_E=D_L theta_E/v_perp; pi_E=pi_rel/theta_E. This is illustrative and distance-dependent, not an observational upper/lower bound.

For the original 72 arbitrary-geometry Ellis placements, imposing source distance 8 kpc and using the injected pi_E and angular scale gives implied lens distances 1.15–7.45 kpc, throat radii 34,909–1,293,536 km (median 135,847 km) and transverse velocities 14.7–1587.5 km/s. These were not drawn from a physical population. A solar-radius star at 8 kpc would have rho 0.00012–0.00116 for that grid (100 solar radii gives 0.012–0.116).

Illustrative fixed distances: lens 4 kpc, source 8 kpc:

| Throat radius km | Angular scale mas | t_E days (100 km/s) | t_E days (10 km/s) | rho (1 solar radius) |
| --- | --- | --- | --- | --- |
| 1 | 0.000609 | 0.042 | 0.422 | 0.9540 |
| 10 | 0.002828 | 0.196 | 1.959 | 0.2055 |
| 100 | 0.013127 | 0.909 | 9.092 | 0.0443 |
| 1000 | 0.060931 | 4.220 | 42.200 | 0.0095 |
| 10000 | 0.282816 | 19.587 | 195.874 | 0.0021 |
| 100000 | 1.312718 | 90.917 | 909.166 | 0.0004 |
| 1000000 | 6.093097 | 421.997 | 4219.974 | 0.0001 |

The detector fit bounds t_E 10–500 d and pi_E 0–1 immediately exclude exact fits for several physically allowed scenarios. A small wormhole can also be swamped by stellar size and/or have no Gaia exposures covering a useful profile.

## Cadence-only stress test

At the same illustrative distances, for each of eight Gaia development stars, 10,000 uniform event-centre placements across its actual data span, with near-central rectilinear geometry and point-source timing windows: peak ±0.5 t_E; shoulders at ±1.67 t_E each ±0.5 t_E. These disjoint windows are a deliberately simple sampling diagnostic, not a necessary condition or measured detection efficiency. Annual parallax, actual magnification, finite source, noise and blending omitted; finite observing span affects both short and very long events.

| Radius km | Speed km/s | t_E d | Peak window sampled | All 3 windows sampled |
| --- | --- | --- | --- | --- |
| 1 | 10 | 0.422 | 0.89% | 0.01% |
| 1 | 100 | 0.042 | 0.14% | 0.00% |
| 10 | 10 | 1.959 | 3.34% | 0.00% |
| 10 | 100 | 0.196 | 0.55% | 0.03% |
| 100 | 10 | 9.092 | 14.64% | 0.00% |
| 100 | 100 | 0.909 | 1.70% | 0.01% |
| 1000 | 10 | 42.200 | 50.88% | 6.59% |
| 1000 | 100 | 4.220 | 6.90% | 0.00% |
| 10000 | 10 | 195.874 | 99.79% | 74.92% |
| 10000 | 100 | 19.587 | 29.88% | 2.49% |
| 100000 | 10 | 909.166 | 100.00% | 0.00% |
| 100000 | 100 | 90.917 | 77.09% | 42.22% |
| 1000000 | 10 | 4219.974 | 100.00% | 0.00% |
| 1000000 | 100 | 421.997 | 100.00% | 47.31% |

## Physically linked injection stress experiment

112 additional paired development simulations: eight Gaia stars × seven Ellis configurations × two truth models. Lens/source at 4/8 kpc, source radius 10 solar radii (assumed, not measured). Use physically linked theta_E,t_E,pi_E,rho, real residuals and unchanged three-stage point-source detector. Barycentric rectilinear t0 drawn across data window; annual term retained. Ordinary controls have same angular scale, duration, parallax and radius ratio as associated Ellis configuration (they do not have a wormhole throat).

| Ellis radius km | Speed km/s | True scales inside fitter bounds? | N per truth | Ellis initial | Ellis robust | Ellis final | Ordinary final false flags |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1000 | 10 | False | 8 | 6 | 5 | 3 | 0 |
| 1000 | 100 | False | 8 | 2 | 0 | 0 | 0 |
| 10000 | 10 | True | 8 | 7 | 7 | 5 | 0 |
| 10000 | 100 | True | 8 | 3 | 2 | 1 | 0 |
| 100000 | 10 | False | 8 | 0 | 0 | 0 | 0 |
| 100000 | 100 | True | 8 | 8 | 8 | 6 | 0 |
| 1000000 | 100 | True | 8 | 7 | 7 | 7 | 0 |

Outside-bound recovered flags do not indicate correct recovered physical parameters; event models can mimic each other over sparse samples. The low N, nonrandom physical scenarios and shared source cadence mean these are not calibrated population sensitivities or excluded throat sizes.

## Decision

Continue toward a stratified, independently validated control and injection study. The initial 360 catalogue target remains incomplete. New physical stress simulations motivate concentrating first on longer-duration, larger-angular-scale configurations where the existing detector is actually evaluated. Future work must model blending/finite stellar size jointly as needed, use actual stellar-radius/distance estimates or priors, assess astrophysical alternatives and calibrate across sky fields, magnitudes and cadences before any candidate search.

## References

Abe (2010), ApJ 725, 787, doi:10.1088/0004-637X/725/1/787; Toki et al. (2011), ApJ 740,121, doi:10.1088/0004-637X/740/2/121; Tsukamoto & Gong (2018), Phys. Rev. D 97,084051, doi:10.1103/PhysRevD.97.084051; Lee et al. (2010), MNRAS 407,1597, finite astrometric centroid integration; ESA Gaia DR4/DPAC.
