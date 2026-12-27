# Phase 11 | Large-scale nuisance calibration and prospective candidate ranking

27 December 2026 (Melbourne). Unreviewed working supplement to the Phases 1–9 manuscript and Phase 10 supplement. **No claim of a wormhole discovery, population false-alarm probability, or exclusion.**

## 1. Design and provenance

The protocol was hashed before new catalogue queries or injection scoring. The existing Phase 8, 9 and 10 detectors and threshold gates were unchanged. Calibration used new draws on 64 previously tested cadence clusters; fresh transfer used only newly acquired stable-labelled cadence clusters selected independently of scores. All observations retain measured baseline G flux, along-scan position, scan geometry, uncertainties and CCD flags. The parameters are not a survey population prior.

- **Calibration:** 2048/2048 planned events, 64 source clusters, status complete.

- **Transfer:** 448/448 planned events, 56 source clusters, status complete.

- **Prospective Gaia:** 187/196 selected, 165 complete epoch pairs, 165 ingested, 165 scored.

The eccentric orbit and photocentre use a flux- and mass-weighted two-component position. Scan residuals and combined finite point-lens + companion variability are deliberately idealized challenge signals, not a full Gaia-specific response simulation or full binary-lens caustic model. The DR4 documentation describes a third harmonic for astrometric scan-angle checks and a second harmonic for G-flux; our prescribed second-harmonic AL perturbation is a toy stress test, not an implementation of the DPAC calibration model.

## 2. Synthetic recovery (all scored events, counts by family)

### Calibration

| truth | planned | N | source_clusters | old_final_flag | wide_after_orbit | predictive_screened | conditional_predictive | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ellis | 256 | 256 | 64 | 81 | 98 | 27 | 43 | 40 |
| point | 256 | 256 | 64 | 3 | 3 | 0 | 0 | 0 |
| visit_artifact | 192 | 192 | 64 | 53 | 36 | 8 | 10 | 4 |
| aperiodic_blend | 192 | 192 | 64 | 19 | 23 | 0 | 0 | 0 |
| multivisit_confound | 192 | 192 | 64 | 65 | 90 | 2 | 9 | 8 |
| double_visit_artifact | 192 | 192 | 64 | 84 | 64 | 3 | 2 | 1 |
| eclipse_blend | 192 | 192 | 64 | 1 | 0 | 0 | 0 | 0 |
| scan_correlated | 192 | 192 | 64 | 76 | 72 | 2 | 5 | 4 |
| eccentric_binary | 192 | 192 | 64 | 20 | 0 | 0 | 0 | 0 |
| variable_blend_point | 192 | 192 | 64 | 11 | 17 | 0 | 0 | 0 |

![Recovery](Phase11_Calibration_Recovery.png)

### Transfer

| truth | planned | N | source_clusters | old_final_flag | wide_after_orbit | predictive_screened | conditional_predictive | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ellis | 112 | 112 | 56 | 30 | 42 | 13 | 17 | 16 |
| point | 112 | 112 | 56 | 0 | 1 | 0 | 0 | 0 |
| multivisit_confound | 56 | 56 | 56 | 24 | 28 | 1 | 0 | 0 |
| scan_correlated | 56 | 56 | 56 | 22 | 20 | 1 | 2 | 1 |
| eccentric_binary | 56 | 56 | 56 | 7 | 0 | 0 | 0 | 0 |
| variable_blend_point | 56 | 56 | 56 | 5 | 5 | 0 | 0 | 0 |

![Recovery](Phase11_Transfer_Recovery.png)

## 3. False flags: event-level and source-level precision

Clopper–Pearson intervals use an independent Bernoulli model. Repeated draws within a cadence are dependent through shared baseline and observing geometry: event intervals are descriptive, not population-valid. Source-level any-flag is defined only on complete clusters. These selected sources are also not a representative random Galactic sample. The 64-cluster calibration reused prior cadences, so independent parameter draws are not independent sky observations.

| cohort | truth | gate | n | flags | rate | event_upper_95 | complete_clusters | flagged_clusters | cluster_any_upper_95 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| calibration | Ellis | predictive_screened | 256 | 27 | 0.1055 | 0.1425 | 64 | 19 | 0.4045 |
| calibration | Ellis | conditional_predictive | 256 | 43 | 0.168 | 0.2112 | 64 | 27 | 0.5323 |
| calibration | Ellis | influence_screened | 256 | 40 | 0.1562 | 0.1985 | 64 | 25 | 0.501 |
| calibration | Non-Ellis | predictive_screened | 1792 | 15 | 0.008371 | 0.01286 | 64 | 9 | 0.2326 |
| calibration | Non-Ellis | conditional_predictive | 1792 | 26 | 0.01451 | 0.02008 | 64 | 13 | 0.3034 |
| calibration | Non-Ellis | influence_screened | 1792 | 17 | 0.009487 | 0.0142 | 64 | 12 | 0.286 |
| transfer | Ellis | predictive_screened | 112 | 13 | 0.1161 | 0.1782 | 56 | 12 | 0.3239 |
| transfer | Ellis | conditional_predictive | 112 | 17 | 0.1518 | 0.2189 | 56 | 15 | 0.3821 |
| transfer | Ellis | influence_screened | 112 | 16 | 0.1429 | 0.2089 | 56 | 15 | 0.3821 |
| transfer | Non-Ellis | predictive_screened | 336 | 2 | 0.005952 | 0.01862 | 56 | 2 | 0.1082 |
| transfer | Non-Ellis | conditional_predictive | 336 | 2 | 0.005952 | 0.01862 | 56 | 2 | 0.1082 |
| transfer | Non-Ellis | influence_screened | 336 | 1 | 0.002976 | 0.01404 | 56 | 1 | 0.08193 |

![False alarms](Phase11_False_Alarm_Precision.png)

A one-sided 95% exact upper limit after zero independent flags is 1−0.05^(1/N). For perspective:

| probability_target | percent | minimum_independent_zero_flag_trials |
| --- | --- | --- |
| 0.001 | 0.1 | 2995 |
| 0.0001 | 0.01 | 29956 |
| 1e-05 | 0.001 | 299572 |

![Zero flag requirements](Phase11_Zero_Flag_Requirements.png)

Paired source-cluster bootstrap, 10,000 predeclared resamples. Zero-width estimates in all-zero strata are not proof of no risk.

| cohort | truth | contrast | rate_difference | lo | hi | source_clusters |
| --- | --- | --- | --- | --- | --- | --- |
| calibration | Ellis | influence_screened - conditional_predictive | -0.01172 | -0.02734 | 0 | 64 |
| calibration | Ellis | conditional_predictive - predictive_screened | 0.0625 | 0.03516 | 0.09375 | 64 |
| calibration | Non-Ellis | influence_screened - conditional_predictive | -0.005022 | -0.01004 | -0.001116 | 64 |
| calibration | Non-Ellis | conditional_predictive - predictive_screened | 0.006138 | 0.001116 | 0.01172 | 64 |
| transfer | Ellis | influence_screened - conditional_predictive | -0.008929 | -0.02679 | 0 | 56 |
| transfer | Ellis | conditional_predictive - predictive_screened | 0.03571 | 0 | 0.08036 | 56 |
| transfer | Non-Ellis | influence_screened - conditional_predictive | -0.002976 | -0.008929 | 0 | 56 |
| transfer | Non-Ellis | conditional_predictive - predictive_screened | 0 | -0.008929 | 0.008929 | 56 |

## 4. Conditional flags and failure modes

- **calibration:** P10 retains 40/43 P9 Ellis flags; 17/26 P9 non-Ellis flags survive.

- **transfer:** P10 retains 16/17 P9 Ellis flags; 1/2 P9 non-Ellis flags survive.

Known non-Ellis conditional flags (including surviving false flags):

| cohort | source_id | trial | truth | conditional_null_gap | influence_gain_without_top | influence_refit_delta | influence_refit_improvement | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| calibration | 2036865047305638656 | multivisit_confound_1 | multivisit_confound | 97.53 | 60.77 | 50.32 | 187.7 | True |
| calibration | 2036865047305638656 | multivisit_confound_2 | multivisit_confound | 72.13 | 40.05 | 228.5 | 411.1 | True |
| calibration | 2967991764985559808 | visit_artifact_1 | visit_artifact | 511.6 | 241 | 300.3 | 2458 | True |
| calibration | 2967991764985559808 | visit_artifact_2 | visit_artifact | 4202 | 2422 | 6.105 | 24.04 | False |
| calibration | 2967991764985559808 | scan_correlated_2 | scan_correlated | 17.56 | 5.367 | 34.19 | 68.01 | False |
| calibration | 2969217308132908928 | visit_artifact_1 | visit_artifact | 1421 | 344.1 | 40.17 | 2406 | True |
| calibration | 2969217308132908928 | visit_artifact_2 | visit_artifact | 299.8 | 148.4 | 3.303 | 7.831 | False |
| calibration | 2969217308132908928 | scan_correlated_2 | scan_correlated | 834.8 | 389.9 | 127 | 940.2 | True |
| calibration | 2969582242912996992 | visit_artifact_0 | visit_artifact | 169.7 | 139.9 | 16.59 | 796.4 | True |
| calibration | 2969582242912996992 | multivisit_confound_1 | multivisit_confound | 46.09 | 32.9 | 147.3 | 1942 | True |
| calibration | 2975388763821074432 | visit_artifact_2 | visit_artifact | 753.2 | 41.44 | 1.425 | 8.005 | False |
| calibration | 2975388763821074432 | scan_correlated_0 | scan_correlated | 17.99 | 12.66 | 443 | 587.8 | True |
| calibration | 4056877364497407616 | multivisit_confound_0 | multivisit_confound | 57.22 | 42.87 | 30.33 | 172.6 | True |
| calibration | 4056890081897291648 | multivisit_confound_1 | multivisit_confound | 73.75 | 52.79 | 97.8 | 982.8 | True |
| calibration | 4057208905910635264 | multivisit_confound_1 | multivisit_confound | 451.1 | 352.2 | 38.59 | 351.8 | True |
| calibration | 4057512160661005312 | multivisit_confound_2 | multivisit_confound | 212.3 | 114.9 | 288.1 | 475.1 | True |
| calibration | 4533135090986091392 | visit_artifact_0 | visit_artifact | 318.2 | 17.43 | 1.426 | 16.54 | False |
| calibration | 4533135090986091392 | visit_artifact_2 | visit_artifact | 699.2 | 344 | 1.109 | 16.57 | False |
| calibration | 4533135090986091392 | multivisit_confound_0 | multivisit_confound | 16.73 | 8.496 | 87.73 | 1310 | False |
| calibration | 4533135090986091392 | scan_correlated_2 | scan_correlated | 35.74 | 14.27 | 46.45 | 81.77 | True |
| calibration | 4533354924589336448 | visit_artifact_0 | visit_artifact | 1082 | 878 | 45.01 | 6703 | True |
| calibration | 4533354924589336448 | double_visit_artifact_0 | double_visit_artifact | 1798 | 173.4 | 163.4 | 301 | True |
| calibration | 4533826438973478144 | visit_artifact_2 | visit_artifact | 320 | 96.76 | 2.099 | 14.38 | False |
| calibration | 4534263086833871744 | multivisit_confound_1 | multivisit_confound | 59.28 | 28.44 | 391.7 | 7586 | True |
| calibration | 4534263086833871744 | double_visit_artifact_1 | double_visit_artifact | 1754 | 382.9 | 7.278 | 804.8 | False |
| calibration | 4534263086833871744 | scan_correlated_2 | scan_correlated | 362.9 | 33.61 | 32.32 | 333.8 | True |
| transfer | 2616990815461953536 | scan_correlated_0 | scan_correlated | 76 | -7.394 | 18.33 | 81.68 | False |
| transfer | 5330615371426028416 | scan_correlated_0 | scan_correlated | 46.24 | 33.88 | 21.66 | 51.04 | True |

![Influence diagnostics](Phase11_Influence_Prediction.png)

## 5. Prospective Gaia screening

The ordinal ranking is a detection-workflow priority, not a significance or wormhole probability.

| field | group | requested | selected | both | ingested | scored | old_final_flag | wide_after_orbit | conditional_predictive | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| F9 | stable | 16 | 16 | 16 | 16 | 16 | 0 | 0 | 0 | 0 |
| F9 | unclassified | 24 | 24 | 24 | 24 | 24 | 1 | 0 | 0 | 0 |
| F9 | classified | 9 | 9 | 9 | 9 | 9 | 0 | 0 | 0 | 0 |
| F10 | stable | 16 | 16 | 13 | 13 | 13 | 0 | 0 | 0 | 0 |
| F10 | unclassified | 24 | 24 | 24 | 24 | 24 | 1 | 0 | 0 | 0 |
| F10 | classified | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| F11 | stable | 16 | 16 | 16 | 16 | 16 | 0 | 0 | 0 | 0 |
| F11 | unclassified | 24 | 24 | 19 | 19 | 19 | 0 | 0 | 0 | 0 |
| F11 | classified | 9 | 9 | 9 | 9 | 9 | 0 | 0 | 0 | 0 |
| F12 | stable | 16 | 16 | 11 | 11 | 11 | 0 | 0 | 0 | 0 |
| F12 | unclassified | 24 | 24 | 16 | 16 | 16 | 0 | 0 | 0 | 0 |
| F12 | classified | 9 | 9 | 8 | 8 | 8 | 0 | 0 | 0 | 0 |

![Prospective search](Phase11_Prospective_Search.png)

Of 165 scored stars: 2 original, 0 expanded + orbit, 0 P9 and 0 P10 flags. Tiers: {'0': 163, '1': 2}. Missing observations and failed fits are not negative classifications.

Flagged sources, sorted by locked tier and margins:

| rank | tier | source_id | field | group | wide_delta | conditional_null_gap | influence_gain_without_top | wide_ellis_at_bound | orbit_chi2 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 1 | 5332132220734555136 | F10 | unclassified | 31.99 | — | — | True | 752 |
| 2 | 1 | 5003416142817303040 | F9 | unclassified | 25.91 | — | — | False | 403.2 |

Wide deletion-refit audit (the frozen broad comparison requires a point-minus-Ellis chi² advantage of at least 15 and null-minus-Ellis gain of at least 25 after deleting the most influential transit):

| source_id | wide_delta | wide_refit_delta | wide_refit_improvement | wide_robust_flag | wide_final_flag | wide_after_orbit |
| --- | --- | --- | --- | --- | --- | --- |
| 5003416142817303040 | 25.91 | 8.768 | 54.62 | False | False | False |
| 5332132220734555136 | 31.99 | 12.46 | 71.36 | False | False | False |

Exploratory conventional competitor replay (not a change to ranking):

| source_id | tier | wide_delta | wide_ellis_chi2 | orbit_chi2 | wide_ellis_at_bound | orbit_minus_wide_ellis |
| --- | --- | --- | --- | --- | --- | --- |
| 5332132220734555136 | 1 | 31.99 | 585.3 | 752 | True | 166.7 |
| 5003416142817303040 | 1 | 25.91 | 388.3 | 403.2 | False | 14.84 |

## 6. Scientific decision

The search cannot establish that a flag is a wormhole. Preserve P9 and P10 alongside all ranking tiers. Surviving non-Ellis injections are critical failure examples; robust reduction in such false flags would require fresh held-out calibration after specifying a separate Phase 12 competitor. For surviving real flags, follow independent conventional source vetting, multi-band photometry and external astrometric or spectroscopic measurements. With sparse sampling, poor signal recovery and dependent samples, no population abundance or survey false-discovery inference follows.

## 7. Reproducibility

Audit status: **passed**. Completed synthetic arrays reconstructed: 2496; conditional saved prediction evidence checked: 149; prior files verified: 8243; frozen code modules: 20. The audit does not independently re-optimize every numerical fit.

All source IDs, draws, scores, raw and derived products, masks, compressed injection arrays and evidence are included in the checkpoint. The published previous manuscript is unchanged.

## References

Abe, F. (2010), Gravitational microlensing by the Ellis wormhole, ApJ 725, 787. https://doi.org/10.1088/0004-637X/725/1/787

Toki, Y., Kitamura, T., Asada, H., & Abe, F. (2011), Astrometric image centroid displacements due to gravitational microlensing by the Ellis wormhole, ApJ 740, 121. https://doi.org/10.1088/0004-637X/740/2/121

Holl et al. (2023), Gaia DR3: Gaia scan-angle-dependent signals and spurious periods, A&A 674, A25. https://arxiv.org/abs/2212.11971

ESA/Gaia/DPAC (2026), Gaia DR4 documentation, epoch astrometry, astrometric binary models, and microlensing. https://gea.esac.esa.int/archive/documentation/GDR4/index.html


## 6a. Prespecified strata and posthoc diagnostics

Full calibration origin strata (repeated cadences, separate from fresh transfer):

| origin | truth | N | source_clusters | old_final_flag | wide_after_orbit | predictive_screened | conditional_predictive | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| archive_transfer | ellis | 96 | 24 | 23 | 25 | 3 | 8 | 7 |
| archive_transfer | point | 96 | 24 | 0 | 0 | 0 | 0 | 0 |
| archive_transfer | visit_artifact | 72 | 24 | 18 | 6 | 0 | 0 | 0 |
| archive_transfer | aperiodic_blend | 72 | 24 | 6 | 5 | 0 | 0 | 0 |
| archive_transfer | multivisit_confound | 72 | 24 | 22 | 25 | 1 | 4 | 4 |
| archive_transfer | double_visit_artifact | 72 | 24 | 27 | 21 | 0 | 0 | 0 |
| archive_transfer | eclipse_blend | 72 | 24 | 0 | 0 | 0 | 0 | 0 |
| archive_transfer | scan_correlated | 72 | 24 | 28 | 24 | 0 | 0 | 0 |
| archive_transfer | eccentric_binary | 72 | 24 | 8 | 0 | 0 | 0 | 0 |
| archive_transfer | variable_blend_point | 72 | 24 | 6 | 6 | 0 | 0 | 0 |
| fresh | ellis | 160 | 40 | 58 | 73 | 24 | 35 | 33 |
| fresh | point | 160 | 40 | 3 | 3 | 0 | 0 | 0 |
| fresh | visit_artifact | 120 | 40 | 35 | 30 | 8 | 10 | 4 |
| fresh | aperiodic_blend | 120 | 40 | 13 | 18 | 0 | 0 | 0 |
| fresh | multivisit_confound | 120 | 40 | 43 | 65 | 1 | 5 | 4 |
| fresh | double_visit_artifact | 120 | 40 | 57 | 43 | 3 | 2 | 1 |
| fresh | eclipse_blend | 120 | 40 | 1 | 0 | 0 | 0 | 0 |
| fresh | scan_correlated | 120 | 40 | 48 | 48 | 2 | 5 | 4 |
| fresh | eccentric_binary | 120 | 40 | 12 | 0 | 0 | 0 | 0 |
| fresh | variable_blend_point | 120 | 40 | 5 | 11 | 0 | 0 | 0 |

Radius strata:

| cohort | origin | log10_radius_lower | truth | N | source_clusters | old_final_flag | wide_after_orbit | predictive_screened | conditional_predictive | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| calibration | archive_transfer | 5 | ellis | 48 | 24 | 15 | 16 | 1 | 3 | 2 |
| calibration | archive_transfer | 5 | point | 48 | 24 | 0 | 0 | 0 | 0 | 0 |
| calibration | archive_transfer | 6 | ellis | 48 | 24 | 8 | 9 | 2 | 5 | 5 |
| calibration | archive_transfer | 6 | point | 48 | 24 | 0 | 0 | 0 | 0 | 0 |
| calibration | fresh | 5 | ellis | 80 | 40 | 36 | 44 | 10 | 14 | 12 |
| calibration | fresh | 5 | point | 80 | 40 | 1 | 2 | 0 | 0 | 0 |
| calibration | fresh | 6 | ellis | 80 | 40 | 22 | 29 | 14 | 21 | 21 |
| calibration | fresh | 6 | point | 80 | 40 | 2 | 1 | 0 | 0 | 0 |
| transfer | fresh_prospective | 5 | ellis | 56 | 56 | 18 | 24 | 6 | 8 | 7 |
| transfer | fresh_prospective | 5 | point | 56 | 56 | 0 | 0 | 0 | 0 | 0 |
| transfer | fresh_prospective | 6 | ellis | 56 | 56 | 12 | 18 | 7 | 9 | 9 |
| transfer | fresh_prospective | 6 | point | 56 | 56 | 0 | 1 | 0 | 0 | 0 |

CCD quality strata:

| cohort | origin | quality_stratum | truth | N | source_clusters | old_final_flag | wide_after_orbit | predictive_screened | conditional_predictive | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| calibration | archive_transfer | AGIS CCD fraction <0.98 | Ellis | 56 | 14 | 14 | 15 | 1 | 3 | 3 |
| calibration | archive_transfer | AGIS CCD fraction <0.98 | Non-Ellis | 392 | 14 | 60 | 47 | 0 | 2 | 2 |
| calibration | archive_transfer | AGIS CCD fraction >=0.98 | Ellis | 40 | 10 | 9 | 10 | 2 | 5 | 4 |
| calibration | archive_transfer | AGIS CCD fraction >=0.98 | Non-Ellis | 280 | 10 | 55 | 40 | 1 | 2 | 2 |
| calibration | fresh | AGIS <25 matched | Ellis | 8 | 2 | 0 | 1 | 0 | 0 | 0 |
| calibration | fresh | AGIS <25 matched | Non-Ellis | 56 | 2 | 5 | 5 | 0 | 0 | 0 |
| calibration | fresh | AGIS CCD fraction <0.98 | Ellis | 44 | 11 | 14 | 18 | 3 | 7 | 7 |
| calibration | fresh | AGIS CCD fraction <0.98 | Non-Ellis | 308 | 11 | 41 | 45 | 3 | 3 | 2 |
| calibration | fresh | AGIS CCD fraction >=0.98 | Ellis | 108 | 27 | 44 | 54 | 21 | 28 | 26 |
| calibration | fresh | AGIS CCD fraction >=0.98 | Non-Ellis | 756 | 27 | 171 | 168 | 11 | 19 | 11 |
| transfer | fresh_prospective | AGIS CCD fraction <0.98 | Ellis | 46 | 23 | 12 | 16 | 6 | 7 | 7 |
| transfer | fresh_prospective | AGIS CCD fraction <0.98 | Non-Ellis | 138 | 23 | 23 | 23 | 0 | 0 | 0 |
| transfer | fresh_prospective | AGIS CCD fraction >=0.98 | Ellis | 66 | 33 | 18 | 26 | 7 | 10 | 9 |
| transfer | fresh_prospective | AGIS CCD fraction >=0.98 | Non-Ellis | 198 | 33 | 35 | 31 | 2 | 2 | 1 |

![Radius and quality](Phase11_Radius_Quality_Strata.png)

Conditional gate attrition:

| cohort | truth | conditional_flags | ablation_pass | refit_pass | influence_unevaluable | retained |
| --- | --- | --- | --- | --- | --- | --- |
| calibration | double_visit_artifact | 2 | 2 | 1 | 0 | 1 |
| calibration | ellis | 43 | 40 | 43 | 0 | 40 |
| calibration | multivisit_confound | 9 | 8 | 9 | 0 | 8 |
| calibration | scan_correlated | 5 | 4 | 5 | 0 | 4 |
| calibration | visit_artifact | 10 | 10 | 4 | 0 | 4 |
| transfer | ellis | 17 | 16 | 17 | 0 | 16 |
| transfer | scan_correlated | 2 | 1 | 2 | 0 | 1 |

Known injected visit (posthoc oracle, unavailable for real observations)

| source_id | cohort | trial | nominated_visit | simulated_corrupted_visits | nominated_matches_corruption | known_corruption_gain | gain_after_nominated | oracle_wide_delta | oracle_wide_initial_flag |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2967991764985559808 | calibration | visit_artifact_1 | 1 | 6 | False | 0 | 241 | 7.959 | False |
| 2967991764985559808 | calibration | visit_artifact_2 | 2 | 2 | True | 1780 | 2422 | 6.104 | False |
| 2969217308132908928 | calibration | visit_artifact_1 | 0 | 7 | False | 71.58 | 344.1 | 3.251 | False |
| 2969217308132908928 | calibration | visit_artifact_2 | 37 | 37 | True | 151.4 | 148.4 | 3.303 | False |
| 2969582242912996992 | calibration | visit_artifact_0 | 3 | 12 | False | 0 | 139.9 | 3.783 | False |
| 2975388763821074432 | calibration | visit_artifact_2 | 25 | 25 | True | 711.8 | 41.44 | 1.425 | False |
| 4533135090986091392 | calibration | visit_artifact_0 | 22 | 22 | True | 300.8 | 17.43 | 1.426 | False |
| 4533135090986091392 | calibration | visit_artifact_2 | 48 | 48 | True | 355.1 | 344 | 1.109 | False |
| 4533354924589336448 | calibration | visit_artifact_0 | 2 | 3 | False | 198.9 | 878 | 0.213 | False |
| 4533354924589336448 | calibration | double_visit_artifact_0 | 51 | 40;51 | True | 1601 | 173.4 | 0.3471 | False |
| 4533826438973478144 | calibration | visit_artifact_2 | 44 | 44 | True | 223.2 | 96.76 | 2.099 | False |
| 4534263086833871744 | calibration | double_visit_artifact_1 | 7 | 6;7 | True | 1287 | 382.9 | -0.3028 | False |

Exploratory smooth morphology competitor (not a new gate)

| source_id | cohort | trial | wide_ellis_chi2 | chi2 | smooth_minus_ellis |
| --- | --- | --- | --- | --- | --- |
| 4533354924589336448 | calibration | visit_artifact_0 | 69.54 | 59.71 | -9.83 |
| 2969217308132908928 | calibration | scan_correlated_2 | 430.4 | 405.8 | -24.6 |
| 4057208905910635264 | calibration | multivisit_confound_1 | 161.8 | 182.7 | 20.87 |

Exploratory scan-dependent competitor (timing and width searched, same toy CCD multiplier, second-harmonic G; second or third AL harmonic; in-sample fit only, selected known scan survivors, not a gate):

| source_id | cohort | trial | al_harmonic | wide_ellis_chi2 | chi2 | scan_minus_ellis |
| --- | --- | --- | --- | --- | --- | --- |
| 2969217308132908928 | calibration | scan_correlated_2 | 2 | 430.4 | 153.2 | -277.2 |
| 2969217308132908928 | calibration | scan_correlated_2 | 3 | 430.4 | 232.1 | -198.3 |
| 2975388763821074432 | calibration | scan_correlated_0 | 2 | 331.9 | 224.7 | -107.2 |
| 2975388763821074432 | calibration | scan_correlated_0 | 3 | 331.9 | 227.2 | -104.7 |
| 4533135090986091392 | calibration | scan_correlated_2 | 2 | 315.8 | 299.6 | -16.21 |
| 4533135090986091392 | calibration | scan_correlated_2 | 3 | 315.8 | 339.5 | 23.69 |
| 4534263086833871744 | calibration | scan_correlated_2 | 2 | 169 | 49.98 | -119.1 |
| 4534263086833871744 | calibration | scan_correlated_2 | 3 | 169 | 309.1 | 140.1 |
| 5330615371426028416 | transfer | scan_correlated_0 | 2 | 214.4 | 186.5 | -27.92 |
| 5330615371426028416 | transfer | scan_correlated_0 | 3 | 214.4 | 235.4 | 21.02 |

![Known simulated scan-like survivor](Phase11_Scan_Diagnostic_2969217308132908928.png)

![Known simulated scan-like survivor](Phase11_Scan_Diagnostic_2975388763821074432.png)

![Known simulated scan-like survivor](Phase11_Scan_Diagnostic_4533135090986091392.png)

![Known simulated scan-like survivor](Phase11_Scan_Diagnostic_4534263086833871744.png)

![Known simulated scan-like survivor](Phase11_Scan_Diagnostic_5330615371426028416.png)

![Posthoc known non-Ellis survivor](Phase11_False_Flag_Case_1.png)

![Posthoc known non-Ellis survivor](Phase11_False_Flag_Case_2.png)

![Posthoc known non-Ellis survivor](Phase11_False_Flag_Case_3.png)

![Exploratory conventional fit, not classification](Phase11_Smooth_injected_case_1.png)

![Exploratory conventional fit, not classification](Phase11_Smooth_injected_case_2.png)

![Exploratory conventional fit, not classification](Phase11_Smooth_injected_case_3.png)
