# Phase 8 | Quality-aware detector and held-out astrometric prediction

26 December 2026. Locked protocol: 03_validation/phase8/PROTOCOL.md. This is detection-method calibration, not evidence of an Ellis wormhole. All inherited detector source files and thresholds unchanged.

## Executive result

126 completed cases on 21 new Phase7 stable-star injection cadences. Original 14/42 true Ellis recovered; expanded+orbit 15/42; quality-screened 7/42; held-out prediction 4/42. The reference flagged 4/84 simulated non-Ellis cases; all four fail quality screening. Four retrospective real reference flags also fail, but motivated the design. New real control transfer: 30/45 planned selected; 30 scored; 0 reference, 0 quality, 0 strict prediction flags. No credible candidate. Use the two stricter labels for ranking/follow-up alongside the reference, not a hard replacement or calibrated discovery statistic.

## 1. Locked design

Require the frozen expanded+orbit flag. Full joint model must show G improvement >=9 vs constant, AL improvement >=9 vs five-parameter null and AL ordinary-minus-Ellis delta >=5. Geometry shared by channels, so these are conditional, not independent statistical tests. Each channel chi-square per observation <=2 is a residual screen, not a p-value. Require constant or cubic fixed 100/200/400-day spline plus null AL not favoured under a rank-penalized heuristic criterion. Reaggregate selected CCDs marked as used by Gaia AGIS, refit both lens families and repeat initial, channel and absolute gates. Delete the entire strongest visit (consecutive gaps <=1 day) on that subset; require both initial fit gaps after refitting. Require >=25 matched transits on quality and deletion sets. For strict tier independently fit alternating visits, then predict AL of the other fold without using any of its observations to fit the shape or baseline. Summed held-out null-minus-Ellis >=9 and ordinary-minus-Ellis >=0. Neither tier is a calibrated significance threshold.

Gaia DR4 data model defines used_by_agis_al as whether a CCD AL measurement was used in AGIS final astrometric update. It is not a truth label; our quality sensitivity preserves project floors and weights, not a full reproduction of AGIS weighting. Source: https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html

## 2. Fresh CCD-aware simulations

42 matched physical draws, 21 in each radius stratum; 42 finite-source Ellis plus 42 ordinary injections, and 21 single-visit flux/astrometric artefacts and 21 nonperiodic unresolved variable blends. Distances, velocities, stellar radii and blend fractions drawn from illustrative priors, not measured properties. Add finite-source signal at each selected CCD time/scan angle before weighted aggregation; leave real residuals, cadence, recorded quality flags, errors and original selected mask fixed. A real lens might change Gaia inclusion decisions: no Gaia-processing or selection-function simulation. Mean AGIS-selected CCD fraction 97.6%, quality-subset median 48 transits (range 44–54).

| truth | N | Original | Expanded + orbit | Quality-screened | Held-out prediction |
| --- | --- | --- | --- | --- | --- |
| Ellis lens | 42 | 14 | 15 | 7 | 4 |
| Ordinary lens | 42 | 0 | 0 | 0 | 0 |
| Visit artefact | 21 | 4 | 2 | 0 | 0 |
| Variable blend | 21 | 2 | 2 | 0 | 0 |

![Recovery tradeoff](Phase8_Recovery_Tradeoff.png)

| radius | N | Original | Expanded + orbit | Quality-screened | Held-out prediction |
| --- | --- | --- | --- | --- | --- |
| 10^5–10^6 km | 21 | 6 | 7 | 2 | 1 |
| 10^6–10^7 km | 21 | 8 | 8 | 5 | 3 |

38/42 within expanded search parameter bounds. Within these 38 placements, 15 reference and 7 quality recoveries. Four out-of-bounds draws remain in denominators. Source-cluster bootstrap (10,000 resamples over 21 distinct cadence IDs; descriptive conditional intervals):

| method | rate | cluster_bootstrap_low | cluster_bootstrap_high |
| --- | --- | --- | --- |
| old_final_flag | 0.3333 | 0.1905 | 0.4762 |
| wide_after_orbit | 0.3571 | 0.2143 | 0.5 |
| quality_screened | 0.1667 | 0.07143 | 0.2619 |
| predictive_screened | 0.09524 | 0.02381 | 0.1905 |

No simulated non-Ellis tier flags does not establish survey specificity. Even assuming 84 independent negative trials, zero flags would give a nominal one-sided 95% upper bound of 3.50%; our correlated simulations do not justify this as a real sky rate.

## 3. Gate attrition

| gate | ellis | non_ellis |
| --- | --- | --- |
| Reference expanded + orbit | 15 | 4 |
| Full channel support | 8 | 2 |
| Full absolute fit | 7 | 1 |
| Conventional spline | 7 | 1 |
| AGIS re-fit | 7 | 1 |
| AGIS channel support | 7 | 1 |
| AGIS absolute fit | 7 | 1 |
| Delete whole visit | 7 | 0 |
| Held-out AL prediction | 4 | 0 |

![Gate attrition](Phase8_Gate_Attrition.png)

Of 15 reference Ellis flags, 8 pass full channel support; the absolute fit gate removes one more. All 15 independently pass spline, AGIS initial and whole-visit removal. Both simulated variable-blend flags fail the full channel gate, both visit artefacts fail visit removal and one fails absolute fit as well. AGIS quality check rejects the old pilot outlier, but on stable cadences the high observed AGIS retention makes this a comparatively mild lens test. Do not tune cutoffs against these results.

## 4. Out-of-sample astrometric prediction

| source_id | trial | predictive_null_gap | predictive_point_gap | predictive_screened |
| --- | --- | --- | --- | --- |
| 4145428113985343744 | 5 | 451.6 | 198.8 | True |
| 4145548476151030528 | 6 | -67.56 | 4724 | False |
| 4146932593821942016 | 6 | -690.2 | 1572 | False |
| 4148445487445484032 | 6 | 20.62 | 309.3 | True |
| 4148774649425573888 | 6 | 40.58 | 616.3 | True |
| 4148824883371631488 | 5 | -24.82 | 532.4 | False |
| 4148814201842470912 | 6 | 86.57 | 332.3 | True |

![Held-out AL prediction](Phase8_Predictive_Validation.png)

All seven quality-tier hits had evaluable folds. Four beat both null and ordinary predictions on held-out AL. The other three beat point lens but are worse than the null, so cannot claim independent position-prediction support. Sparse cadence and parameter degeneracy can drive real signal loss. Folds share the source/systematic errors; not independent-source validation.

## 5. Retrospective flags (development diagnostics only)

| source_id | delta_al | al_improvement | channel_pass | absolute_pass | conventional_pass | quality_initial | visit_pass | quality_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2920640948841313024 | 0 | -5.684e-14 | False | False | False | True | True | False |
| 4145257900196643072 | 0.2809 | 1.288 | False | False | False | True | True | False |
| 4057409184527476096 | 10.34 | 160.5 | True | False | True | False | False | False |
| 4145945777814459264 | 5.685 | 6.313 | False | False | False | True | False | False |

All four historical wide+orbit flags fail. Three have inadequate channel support, and the pilot outlier fails absolute, AGIS refit and visit tests. These previously examined examples helped motivate the rule. Phase7 original-only LPV flag never passed reference expanded+orbit and is not eligible for this nested comparison. Historical detector flags preserved.

## 6. Independent prospective real-sky control transfer

F2 eclipsing TOP15 (terminal ABORTED), F3 stable TOP30 (successful complete ranked-prefix). Fixed selection disjoint from all earlier sources. Photometry 30/30, astrometry 30/30, both and fitted 30/30. Missing 0 selected scores are attrition, not negatives. Original 0, expanded+orbit 0, quality 0, predictive 0. All scored new controls are stable-labelled, not proven non-lenses. Missing eclipsing cell prevents fresh classified-variable testing. A nested stricter rule cannot demonstrate incremental specificity on real stars that never passed the reference.

Cumulative original 360-control plan: 163 selected, 154 scored. 18 DataLink batch requests; 15 successful; 60 hash-verified source products. Per-source audit: 03_validation/phase8/real/audit.csv. No all-sky rate.

![New controls](Phase8_Prospective_Controls.png)

## 7. Verification and next decision

Byte-compared 9 inherited code files against Week7 ZIP. Regenerated deterministic draws and cadence records; verified 126 event scores and 378 injection files against model calculations, flags, CCD IDs, error alignment, nested rules, score decomposition and prediction fold sums. Recorded SHA-256s. CSV resume/verification index and all-null variability-class dtype normalization only; no selection, draw, threshold or fit changes.

Retain the original/expanded reference list plus two conservative evidence tiers. Strict screen has sensitivity cost and does not yet justify adoption as a sole detector. Next: independent classified-variable controls and greater quality diversity; alternative predictive fitting on sparse cadences; injection coverage and candidate ranking with false-alert calibration; external light curves and image-level checks for plausible survivors. No discovery or abundance constraint.

Data provenance: public ESA Gaia DR4 epoch astrometry and photometry (Gaia DPAC); catalogue and raw product manifests preserved. This work has made use of ESA Gaia mission (https://www.cosmos.esa.int/gaia), processed by DPAC (https://www.cosmos.esa.int/web/gaia/dpac/consortium).
