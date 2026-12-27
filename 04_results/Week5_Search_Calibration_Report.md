# Ellis wormhole | Phase 5 search calibration checkpoint

26 December 2026. All primary 240 paired injections and the additional 64 distance-anchored injections completed. No blind survey search; new control data were not retrievable. Frozen detector unchanged.

## 1. Expanded real controls: archive blockage

Original 360-control target; 88 preselected sources in Phase 4; 0 new catalogue selections, 0 complete new product pairs and 0 new fits. Current catalogue total 88. Five of 18 field/class catalogue cells were previously available; the 13 absent cells were attempted with both original joined and equivalent ranked-prefix requests. See raw queries and failure logs. The official Gaia@AIP alternate TAP test of F3 stable and GSP-Phot properties also failed (HTTP 503). No missing values were substituted, and the 58 prospective controls from Phase 4 remain the most recent independent evidence. A missing query is not an empty field. The 360 target is a nominal target: the two earlier ECL cells returned 14 each rather than 15.

| Field | Class | Target | Previous | Catalogue | New selected | New pairs | New scored |
| --- | --- | --- | --- | --- | --- | --- | --- |
| F1 | stable | 30 | 30 | available | 0 | 0 | 0 |
| F1 | eclipsing | 15 | 14 | available | 0 | 0 | 0 |
| F1 | other_variable | 15 | 15 | available | 0 | 0 | 0 |
| F2 | stable | 30 | 0 | unavailable | 0 | 0 | 0 |
| F2 | eclipsing | 15 | 0 | unavailable | 0 | 0 | 0 |
| F2 | other_variable | 15 | 0 | unavailable | 0 | 0 | 0 |
| F3 | stable | 30 | 0 | unavailable | 0 | 0 | 0 |
| F3 | eclipsing | 15 | 14 | available | 0 | 0 | 0 |
| F3 | other_variable | 15 | 15 | available | 0 | 0 | 0 |
| F4 | stable | 30 | 0 | unavailable | 0 | 0 | 0 |
| F4 | eclipsing | 15 | 0 | unavailable | 0 | 0 | 0 |
| F4 | other_variable | 15 | 0 | unavailable | 0 | 0 | 0 |
| F5 | stable | 30 | 0 | unavailable | 0 | 0 | 0 |
| F5 | eclipsing | 15 | 0 | unavailable | 0 | 0 | 0 |
| F5 | other_variable | 15 | 0 | unavailable | 0 | 0 | 0 |
| F6 | stable | 30 | 0 | unavailable | 0 | 0 | 0 |
| F6 | eclipsing | 15 | 0 | unavailable | 0 | 0 | 0 |
| F6 | other_variable | 15 | 0 | unavailable | 0 | 0 | 0 |

## 2. Primary paired physical injections

All 30 already-observed F1 stable controls were selected by catalogue class without conditioning on scores. Four random physical radius strata, one independent draw in each stratum per source; 120 Ellis and 120 ordinary-lens events with identical geometry and noise per pair. Priors are given in PROTOCOL.md; their purpose is a benchmark across plausible scales, not a Galactic event-rate prediction. Source and lens distances, transverse speed, stellar size, blending, impact, orientation, event centre and annual parallax were varied. Uniform-disk lens profiles and co-centred flux-weighted dilution were injected into actual Gaia epoch residuals. The original point-source fitter and three-stage thresholds were unchanged. Includes the 54 of 120 Ellis draws outside at least one fitter-scale bound; this is an important part of the measured inefficiency.

| Throat scenario km | Truth | N | In bounds | Initial | Robust | Final | Final % (exact 95% CI) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1k–10k | ellis | 30 | 4 | 8 | 1 | 0 | 0.0% [0.0, 11.6] |
| 1k–10k | point | 30 | 4 | 1 | 0 | 0 | 0.0% [0.0, 11.6] |
| 10k–100k | ellis | 30 | 27 | 14 | 10 | 2 | 6.7% [0.8, 22.1] |
| 10k–100k | point | 30 | 27 | 1 | 0 | 0 | 0.0% [0.0, 11.6] |
| 100k–1M | ellis | 30 | 27 | 22 | 22 | 14 | 46.7% [28.3, 65.7] |
| 100k–1M | point | 30 | 27 | 0 | 0 | 0 | 0.0% [0.0, 11.6] |
| 1M–10M | ellis | 30 | 8 | 6 | 5 | 5 | 16.7% [5.6, 34.7] |
| 1M–10M | point | 30 | 8 | 1 | 1 | 0 | 0.0% [0.0, 11.6] |

Overall Ellis flags: 50/120 initial, 38/120 robust, 21/120 final. Of these, 20/66 in-bound and 1/54 outside-bound. Ordinary-lens flags: 3/120 initial, 1/120 robust, 0/120 final. All ordinary lenses are artificial paired controls, not independent Galactic lens events.

Pooled descriptive Ellis recovery 17.5%; percentile source-cluster bootstrap 95% interval 11.7–23.3%. The ordinary-lens bootstrap is degenerate at zero because all 30 source clusters had zero surviving ordinary flags; it does not establish a zero rate. Per-stratum intervals are binomial conditional descriptions of these benchmark draws; all share one sky field.

Cause of prior-draw mismatch with frozen fit bounds (overlap possible):

| Throat km | tE<10 d | tE>500 d | piE>1 | thetaE>20 mas |
| --- | --- | --- | --- | --- |
| 1k–10k | 20 | 0 | 18 | 0 |
| 10k–100k | 3 | 0 | 0 | 0 |
| 100k–1M | 0 | 3 | 0 | 0 |
| 1M–10M | 0 | 21 | 0 | 13 |

Among the 21 surviving Ellis simulated flags, 19 have |time error| <0.3 true tE, 21 duration within factor two, 19 angular scale within factor two, and only 12 parallax within factor two. 6 fit at a nonlinear bound. These are diagnostics, not a calibrated parameter posterior. Source blending mismatch and sparse sampling impede physical radius estimation even for flagged events.

## 3. Source-distance reality check (separate, exploratory)

The ap_xp query to retrieve Gaia GSP-Phot inferred distances and stellar radii failed at ESA and AIP. Instead, fit the ordinary five-parameter astrometric baseline using our stored epoch astrometry and the existing 0.15 mas floor. Positive parallax at SNR >=5 (variance inflated by max(1,reduced chi-square)) defines the subset; no Gaia zero-point adjustment or correlated error modelling. The original benchmark used illustrative synthetic distances. This alternative replaces only the source distance by inverse reconstructed parallax and retained the lens distance fraction and remaining draws. It still uses synthetic stellar radius and blend priors, not measured radii.

16 of 30 sources had positive parallax SNR >=5. Approximate distances 0.128–2.079 kpc, median 0.740 kpc. Median absolute difference in the transit and CCD AGIS-reconstructed parallaxes for this subset 0.0074 mas. This agreement is methodological, not independent external validation. Generic simulated median distance on the same paired subset 4.247 kpc; using actual epoch-fit parallaxes is important.

| Throat km | Truth | N | Generic in bounds | Anchored in bounds | Generic final | Anchored final | Lost | Gained |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 10k–100k | ellis | 16 | 15 | 10 | 1 | 2 | 0 | 1 |
| 10k–100k | point | 16 | 15 | 10 | 0 | 0 | 0 | 0 |
| 100k–1M | ellis | 16 | 14 | 10 | 7 | 5 | 4 | 2 |
| 100k–1M | point | 16 | 14 | 10 | 0 | 0 | 0 | 0 |

Only the same 16 eligible stellar cadences and two prespecified central radius bins are compared. The other 14 stars cannot support a simple inverse-parallax estimate under our criterion. The anchored sample is biased to closer/parallax-measurable stars. No claim of statistically different detection rates. Neither scenario is a population calibration; enlarged representative multi-field data are required.

## 4. False-alarm scale and readiness

With zero failures in N independent identically distributed trials, the exact one-sided 95% upper bound is 1 - 0.05^(1/N). In reality, catalogue class enrichment, field clustering, reused source residuals and simulation misspecification mean that this is an illustrative sample-size calculation, NOT a survey-wide confidence statement.

| Independent zero-failure trials (hypothetical) | 95% upper per-trial rate |
| --- | --- |
| 58 | 5.033934% |
| 88 | 3.346949% |
| 120 | 2.465540% |
| 360 | 0.828695% |
| 1000 | 0.299125% |
| 3000 | 0.099808% |
| 10000 | 0.029953% |
| 100000 | 0.002996% |
| 1000000 | 0.000300% |
| 3000000 | 0.000100% |

| Desired upper rate | Minimum independent zero-failure controls |
| --- | --- |
| 1% | 299 |
| 0.1% | 2995 |
| 0.01% | 29956 |
| 0.001% | 299572 |
| 0.0001% | 2995731 |

Even 360 independent zero-failure controls would only bound the per-source false-flag fraction to about 0.829%. For a search of a million sources that would be compatible with thousands of false flags in expectation. Conversely, 0/58 prospective real controls is insufficient to infer a very small false rate. Do not combine old exploratory controls or paired simulations as i.i.d. real controls. Candidate vetting must be staged, incorporate conventional lensing and variable/blend/orbit/systematics alternatives, use independent matched-control sampling, and calibrate the multiple-source search/selection function. No search of actual unknown candidates in this checkpoint.

**Decision:** the physical benchmark demonstrates a useful but incomplete response around 10^5–10^6 km under the chosen priors. The detector is not ready for a large blind search. Complete real controls using the existing selection when archives return, obtain source-specific Gaia properties and credible Galactic priors, then test a predeclared limited pilot with separate validation controls. The near-source result indicates fitter bounds and parameter-recovery quality should be reviewed on fresh development simulations; any altered detector needs entirely new prospective validation.

## References and data provenance

Abe (2010), ApJ 725,787, doi:10.1088/0004-637X/725/1/787; Toki et al. (2011), ApJ 740,121, doi:10.1088/0004-637X/740/2/121; Tsukamoto & Gong (2018), PRD 97,084051, doi:10.1103/PhysRevD.97.084051. The finite-source and event-rate theoretical ideas are published, not new discoveries. Gaia DR4 data model: https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrophysical_parameters/ssec_dm_ap_xp.html and https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html . Gaia@AIP DR4 access: https://gaia.aip.de/cms/data/gdr4/ . All input epoch Gaia data previously retrieved from ESA DPAC; no new data claim from failed services.
