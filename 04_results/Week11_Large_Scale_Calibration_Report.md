# Phase 11 | Large-scale nuisance calibration and prospective candidate ranking

27 December 2026 (Melbourne). Unreviewed working supplement to the Phases 1–9 manuscript and Phase 10 supplement. **No claim of a wormhole discovery, population false-alarm probability, or exclusion.**

## 1. Design and provenance

The protocol was hashed before new catalogue queries or injection scoring. The existing Phase 8, 9 and 10 detectors and threshold gates were unchanged. Calibration used new draws on 64 previously tested cadence clusters; fresh transfer used only newly acquired stable-labelled cadence clusters selected independently of scores. All observations retain measured baseline G flux, along-scan position, scan geometry, uncertainties and CCD flags. The parameters are not a survey population prior.

- **Calibration:** 1193/2048 planned events, 41 source clusters, status incomplete.

- **Transfer:** 448/448 planned events, 56 source clusters, status complete.

**Compute-limited checkpoint:** simulation estimates are provisional. Scored rows follow source and trial processing order, not a randomized stopping sample. Unscored planned events are not negatives. Retain the frozen draw manifests and resume missing trials without re-selecting cases or thresholds.

- **Prospective Gaia:** 187/196 selected, 165 complete epoch pairs, 165 ingested, 165 scored.

The eccentric orbit and photocentre use a flux- and mass-weighted two-component position. Scan residuals and combined finite point-lens + companion variability are deliberately idealized challenge signals, not a full Gaia-specific response simulation or full binary-lens caustic model. The DR4 documentation describes a third harmonic for astrometric scan-angle checks and a second harmonic for G-flux; our prescribed second-harmonic AL perturbation is a toy stress test, not an implementation of the DPAC calibration model.

## 2. Synthetic recovery (all scored events, counts by family)

### Calibration

| truth | planned | N | source_clusters | old_final_flag | wide_after_orbit | predictive_screened | conditional_predictive | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ellis | 256 | 163 | 41 | 51 | 58 | 12 | 19 | 17 |
| point | 256 | 163 | 41 | 2 | 3 | 0 | 0 | 0 |
| visit_artifact | 192 | 117 | 39 | 26 | 20 | 5 | 6 | 3 |
| aperiodic_blend | 192 | 115 | 39 | 13 | 16 | 0 | 0 | 0 |
| multivisit_confound | 192 | 114 | 38 | 38 | 51 | 0 | 6 | 6 |
| double_visit_artifact | 192 | 112 | 38 | 55 | 45 | 1 | 0 | 0 |
| eclipse_blend | 192 | 105 | 35 | 1 | 0 | 0 | 0 | 0 |
| scan_correlated | 192 | 104 | 35 | 35 | 37 | 1 | 2 | 1 |
| eccentric_binary | 192 | 101 | 34 | 11 | 0 | 0 | 0 | 0 |
| variable_blend_point | 192 | 99 | 33 | 6 | 11 | 0 | 0 | 0 |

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
| calibration | Ellis | predictive_screened | 163 | 12 | 0.07362 | 0.1166 | 40 | 10 | 0.3871 |
| calibration | Ellis | conditional_predictive | 163 | 19 | 0.1166 | 0.1663 | 40 | 15 | 0.5172 |
| calibration | Ellis | influence_screened | 163 | 17 | 0.1043 | 0.1523 | 40 | 14 | 0.4919 |
| calibration | Non-Ellis | predictive_screened | 1030 | 7 | 0.006796 | 0.01273 | 33 | 4 | 0.2563 |
| calibration | Non-Ellis | conditional_predictive | 1030 | 14 | 0.01359 | 0.02117 | 33 | 6 | 0.3276 |
| calibration | Non-Ellis | influence_screened | 1030 | 10 | 0.009709 | 0.01641 | 33 | 6 | 0.3276 |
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
| calibration | Ellis | influence_screened - conditional_predictive | -0.01227 | -0.03067 | 0 | 41 |
| calibration | Ellis | conditional_predictive - predictive_screened | 0.04294 | 0.01227 | 0.07975 | 41 |
| calibration | Non-Ellis | influence_screened - conditional_predictive | -0.003883 | -0.008991 | 0 | 41 |
| calibration | Non-Ellis | conditional_predictive - predictive_screened | 0.006796 | 0.0009587 | 0.01369 | 41 |
| transfer | Ellis | influence_screened - conditional_predictive | -0.008929 | -0.02679 | 0 | 56 |
| transfer | Ellis | conditional_predictive - predictive_screened | 0.03571 | 0 | 0.08036 | 56 |
| transfer | Non-Ellis | influence_screened - conditional_predictive | -0.002976 | -0.008929 | 0 | 56 |
| transfer | Non-Ellis | conditional_predictive - predictive_screened | 0 | -0.008929 | 0.008929 | 56 |

## 4. Conditional flags and failure modes

- **calibration:** P10 retains 17/19 P9 Ellis flags; 10/14 P9 non-Ellis flags survive.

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
| calibration | 4056877364497407616 | multivisit_confound_0 | multivisit_confound | 57.22 | 42.87 | 30.33 | 172.6 | True |
| calibration | 4056890081897291648 | multivisit_confound_1 | multivisit_confound | 73.75 | 52.79 | 97.8 | 982.8 | True |
| calibration | 4057208905910635264 | multivisit_confound_1 | multivisit_confound | 451.1 | 352.2 | 38.59 | 351.8 | True |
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

Audit status: **passed**. Completed synthetic arrays reconstructed: 1641; conditional saved prediction evidence checked: 87; prior files verified: 8243; frozen code modules: 20. The audit does not independently re-optimize every numerical fit.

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
| archive_transfer | ellis | 47 | 12 | 11 | 10 | 0 | 0 | 0 |
| archive_transfer | point | 47 | 12 | 0 | 0 | 0 | 0 | 0 |
| archive_transfer | visit_artifact | 30 | 10 | 8 | 1 | 0 | 0 | 0 |
| archive_transfer | aperiodic_blend | 28 | 10 | 3 | 2 | 0 | 0 | 0 |
| archive_transfer | multivisit_confound | 27 | 9 | 9 | 12 | 0 | 3 | 3 |
| archive_transfer | double_visit_artifact | 25 | 9 | 9 | 9 | 0 | 0 | 0 |
| archive_transfer | eclipse_blend | 21 | 7 | 0 | 0 | 0 | 0 | 0 |
| archive_transfer | scan_correlated | 20 | 7 | 6 | 6 | 0 | 0 | 0 |
| archive_transfer | eccentric_binary | 17 | 6 | 2 | 0 | 0 | 0 | 0 |
| archive_transfer | variable_blend_point | 15 | 5 | 1 | 1 | 0 | 0 | 0 |
| fresh | ellis | 116 | 29 | 40 | 48 | 12 | 19 | 17 |
| fresh | point | 116 | 29 | 2 | 3 | 0 | 0 | 0 |
| fresh | visit_artifact | 87 | 29 | 18 | 19 | 5 | 6 | 3 |
| fresh | aperiodic_blend | 87 | 29 | 10 | 14 | 0 | 0 | 0 |
| fresh | multivisit_confound | 87 | 29 | 29 | 39 | 0 | 3 | 3 |
| fresh | double_visit_artifact | 87 | 29 | 46 | 36 | 1 | 0 | 0 |
| fresh | eclipse_blend | 84 | 28 | 1 | 0 | 0 | 0 | 0 |
| fresh | scan_correlated | 84 | 28 | 29 | 31 | 1 | 2 | 1 |
| fresh | eccentric_binary | 84 | 28 | 9 | 0 | 0 | 0 | 0 |
| fresh | variable_blend_point | 84 | 28 | 5 | 10 | 0 | 0 | 0 |

Radius strata:

| cohort | origin | log10_radius_lower | truth | N | source_clusters | old_final_flag | wide_after_orbit | predictive_screened | conditional_predictive | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| calibration | archive_transfer | 5 | ellis | 24 | 12 | 8 | 7 | 0 | 0 | 0 |
| calibration | archive_transfer | 5 | point | 24 | 12 | 0 | 0 | 0 | 0 | 0 |
| calibration | archive_transfer | 6 | ellis | 23 | 12 | 3 | 3 | 0 | 0 | 0 |
| calibration | archive_transfer | 6 | point | 23 | 12 | 0 | 0 | 0 | 0 | 0 |
| calibration | fresh | 5 | ellis | 58 | 29 | 23 | 28 | 2 | 4 | 2 |
| calibration | fresh | 5 | point | 58 | 29 | 1 | 2 | 0 | 0 | 0 |
| calibration | fresh | 6 | ellis | 58 | 29 | 17 | 20 | 10 | 15 | 15 |
| calibration | fresh | 6 | point | 58 | 29 | 1 | 1 | 0 | 0 | 0 |
| transfer | fresh_prospective | 5 | ellis | 56 | 56 | 18 | 24 | 6 | 8 | 7 |
| transfer | fresh_prospective | 5 | point | 56 | 56 | 0 | 0 | 0 | 0 | 0 |
| transfer | fresh_prospective | 6 | ellis | 56 | 56 | 12 | 18 | 7 | 9 | 9 |
| transfer | fresh_prospective | 6 | point | 56 | 56 | 0 | 1 | 0 | 0 | 0 |

CCD quality strata:

| cohort | origin | quality_stratum | truth | N | source_clusters | old_final_flag | wide_after_orbit | predictive_screened | conditional_predictive | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| calibration | archive_transfer | AGIS CCD fraction <0.98 | Ellis | 31 | 8 | 8 | 7 | 0 | 0 | 0 |
| calibration | archive_transfer | AGIS CCD fraction <0.98 | Non-Ellis | 156 | 8 | 23 | 22 | 0 | 2 | 2 |
| calibration | archive_transfer | AGIS CCD fraction >=0.98 | Ellis | 16 | 4 | 3 | 3 | 0 | 0 | 0 |
| calibration | archive_transfer | AGIS CCD fraction >=0.98 | Non-Ellis | 74 | 4 | 15 | 9 | 0 | 1 | 1 |
| calibration | fresh | AGIS <25 matched | Ellis | 8 | 2 | 0 | 1 | 0 | 0 | 0 |
| calibration | fresh | AGIS <25 matched | Non-Ellis | 56 | 2 | 5 | 5 | 0 | 0 | 0 |
| calibration | fresh | AGIS CCD fraction <0.98 | Ellis | 28 | 7 | 9 | 10 | 0 | 3 | 3 |
| calibration | fresh | AGIS CCD fraction <0.98 | Non-Ellis | 196 | 7 | 22 | 27 | 1 | 0 | 0 |
| calibration | fresh | AGIS CCD fraction >=0.98 | Ellis | 80 | 20 | 31 | 37 | 12 | 16 | 14 |
| calibration | fresh | AGIS CCD fraction >=0.98 | Non-Ellis | 548 | 20 | 122 | 120 | 6 | 11 | 7 |
| transfer | fresh_prospective | AGIS CCD fraction <0.98 | Ellis | 46 | 23 | 12 | 16 | 6 | 7 | 7 |
| transfer | fresh_prospective | AGIS CCD fraction <0.98 | Non-Ellis | 138 | 23 | 23 | 23 | 0 | 0 | 0 |
| transfer | fresh_prospective | AGIS CCD fraction >=0.98 | Ellis | 66 | 33 | 18 | 26 | 7 | 10 | 9 |
| transfer | fresh_prospective | AGIS CCD fraction >=0.98 | Non-Ellis | 198 | 33 | 35 | 31 | 2 | 2 | 1 |

![Radius and quality](Phase11_Radius_Quality_Strata.png)

Conditional gate attrition:

| cohort | truth | conditional_flags | ablation_pass | refit_pass | influence_unevaluable | retained |
| --- | --- | --- | --- | --- | --- | --- |
| calibration | ellis | 19 | 17 | 19 | 0 | 17 |
| calibration | multivisit_confound | 6 | 6 | 6 | 0 | 6 |
| calibration | scan_correlated | 2 | 1 | 2 | 0 | 1 |
| calibration | visit_artifact | 6 | 6 | 3 | 0 | 3 |
| transfer | ellis | 17 | 16 | 17 | 0 | 16 |
| transfer | scan_correlated | 2 | 1 | 2 | 0 | 1 |

Known injected visit (posthoc oracle, unavailable for real observations)

| source_id | cohort | trial | nominated_visit | simulated_corrupted_visits | nominated_matches_corruption | known_corruption_gain | gain_after_nominated | oracle_wide_delta | oracle_wide_initial_flag |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2967991764985559808 | calibration | visit_artifact_1 | 1 | 6 | False | 0 | 241 | 7.96 | False |
| 2967991764985559808 | calibration | visit_artifact_2 | 2 | 2 | True | 1780 | 2422 | 6.105 | False |
| 2969217308132908928 | calibration | visit_artifact_1 | 0 | 7 | False | 71.58 | 344.1 | 3.251 | False |
| 2969217308132908928 | calibration | visit_artifact_2 | 37 | 37 | True | 151.4 | 148.4 | 3.303 | False |
| 2969582242912996992 | calibration | visit_artifact_0 | 3 | 12 | False | 0 | 139.9 | 3.783 | False |
| 2975388763821074432 | calibration | visit_artifact_2 | 25 | 25 | True | 711.8 | 41.44 | 1.425 | False |

Exploratory smooth morphology competitor (not a new gate)

| source_id | cohort | trial | wide_ellis_chi2 | chi2 | smooth_minus_ellis |
| --- | --- | --- | --- | --- | --- |
| 2969217308132908928 | calibration | scan_correlated_2 | 430.4 | 405.8 | -24.6 |
| 4057208905910635264 | calibration | multivisit_confound_1 | 161.8 | 182.7 | 20.87 |
| 2969217308132908928 | calibration | visit_artifact_1 | 157.9 | 159.3 | 1.436 |

Exploratory scan-dependent competitor (timing and width searched, same toy CCD multiplier, second-harmonic G; second or third AL harmonic; in-sample fit only, selected known scan survivors, not a gate):

| source_id | cohort | trial | al_harmonic | wide_ellis_chi2 | chi2 | scan_minus_ellis |
| --- | --- | --- | --- | --- | --- | --- |
| 2969217308132908928 | calibration | scan_correlated_2 | 2 | 430.4 | 153.2 | -277.2 |
| 2969217308132908928 | calibration | scan_correlated_2 | 3 | 430.4 | 232.1 | -198.3 |
| 5330615371426028416 | transfer | scan_correlated_0 | 2 | 214.4 | 186.5 | -27.92 |
| 5330615371426028416 | transfer | scan_correlated_0 | 3 | 214.4 | 235.4 | 21.02 |

![Known simulated scan-like survivor](Phase11_Scan_Diagnostic_2969217308132908928.png)

![Known simulated scan-like survivor](Phase11_Scan_Diagnostic_5330615371426028416.png)

![Posthoc known non-Ellis survivor](Phase11_False_Flag_Case_1.png)

![Posthoc known non-Ellis survivor](Phase11_False_Flag_Case_2.png)

![Posthoc known non-Ellis survivor](Phase11_False_Flag_Case_3.png)

![Exploratory conventional fit, not classification](Phase11_Smooth_injected_case_1.png)

![Exploratory conventional fit, not classification](Phase11_Smooth_injected_case_2.png)

![Exploratory conventional fit, not classification](Phase11_Smooth_injected_case_3.png)
