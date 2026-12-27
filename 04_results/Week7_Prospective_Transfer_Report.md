# Ellis wormhole search | Week 7 prospective transfer and anomaly investigation
26 December 2026. **No credible Ellis wormhole has been identified.** Keep the prospectively locked original and expanded rules unchanged during the new-data test.

## 1. New prospective multi-region catalogue and acquisition
Fixed 2-degree cones F2 (105°, −25°) and F5 (270°, −15°), equal quality cuts: G 15–19, RUWE <1.4, matched astrometric transits ≥45 and both product flags present. Top source IDs by random_index, not fit scores. 84 source target: three previously absent original-control cells (60 sources) plus 24 unclassified variable/possible-variable targets. No substitutions. Complete ranked prefixes retain identical TOP-N original results; any terminal failure is separately recorded. Previous 88-source holdout and 48-source Phase 6 catalogue remain unchanged.

| Field | Class | Target | Selected | Overlap | Phot | Ast | Paired | Scored | Catalogue status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| F2 | eclipsing | 15 | 0 | 0 | 0 | 0 | 0 | 0 | submit_failed, terminal_error |
| F5 | other_variable | 15 | 15 | 0 | 15 | 15 | 15 | 15 | ok |
| F5 | stable | 30 | 30 | 0 | 30 | 21 | 21 | 21 | ok |
| F2 | unclassified | 12 | 12 | 0 | 12 | 12 | 12 | 12 | ok |
| F5 | unclassified | 12 | 12 | 0 | 12 | 12 | 12 | 12 | ok |

**69 selected of 84**, with 60 complete epoch pairs and 60 fitted to both original and expanded pipelines. Of the 45 classified controls selected (separate original cohort expansion), 36 scored; of the 24 unclassified selected, 24 scored. Original 360 control plan: 88 prior + 45 distinct newly selected controls = 133 selected; 88 prior + 36 new complete scored controls = 124 scored, not 360. The 45-source retrospective bridge and pilot follow-up are not part of that original cohort. 47 epoch batch attempts, 34 successful, 129 verified source-product files. Unavailable data and failed fits are not negatives.

## 2. Frozen prospective detector comparison
Same original 15/25 and deletion thresholds, dip gap ≥15; wider Phase 6 rule adds equal blend freedom and expanded limits to both lens families and final orbit competitor gap ≥15. Exact old-only, wide-only, and both flagged counts are measured on the same eligible sources. Primary pilot discovery gate still original (without orbit); expanded-plus-orbit is prospective control test and secondary anomaly flag for unknowns.

| Group | Scored | Old initial | Old robust | Old final | Old + orbit* | Wide initial | Wide robust | Wide dip gate | Wide + orbit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Classified controls | 36 | 9 | 5 | 2 | 2 | 10 | 5 | 1 | 1 |
| Unclassified | 24 | 13 | 8 | 1 | 1 | 14 | 9 | 3 | 2 |
| Total | 60 | 22 | 13 | 3 | 3 | 24 | 14 | 4 | 3 |

*Auxiliary comparison only.

| Group | Both original final and wide + orbit | Original only | Wide only | Neither among scored |
| --- | --- | --- | --- | --- |
| Controls | 1 | 1 | 0 | 34 |
| Unclassified | 1 | 0 | 1 | 22 |

Among scored classified controls, original final flag fraction 2/36; wide+orbit 1/36. Conditional hypothetical i.i.d. one-sided 95% exact upper bounds 16.47% and 12.51%, respectively; not survey-level rates. Controls are catalogue-labelled likely conventional objects, not proven negatives. The sample is small and selected/nonrepresentative.

Top expanded preference (actual new data, not necessarily final flags):

| Source ID | Field | Class | Matched transits | Old Δχ² | Wide Δχ² | Original final | Wide + orbit |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 4146758974068427264 | F5 | other_variable | 48 | 470.28 | 465.46 | False | False |
| 4145257900196643072 | F5 | other_variable | 49 | 307.23 | 295.62 | True | True |
| 4144384265136439296 | F5 | other_variable | 51 | 269.18 | 269.18 | False | False |
| 4145945777814459264 | F5 | unclassified | 55 | 161.28 | 157.33 | True | True |
| 2920640948841313024 | F2 | unclassified | 117 | 22.96 | 104.51 | False | True |
| 2921160678544790656 | F2 | unclassified | 136 | 107.51 | 103.41 | False | False |
| 4145061637402132736 | F5 | other_variable | 50 | 81.34 | 84.66 | False | False |
| 2921886253135600128 | F2 | unclassified | 108 | 72.43 | 81.66 | False | False |
| 4148539014641084160 | F5 | unclassified | 42 | 31.12 | 50.74 | False | False |
| 4145246802024495104 | F5 | unclassified | 48 | 69.81 | 44.16 | False | False |

## 3. Retrospective bridge: previous 45 Gaia sources
Distinct from prospective evaluation. Exact original 45 scores reproduced at numerical tolerance 1e-6, same classifications and gates. Expanded model applied without changes.

| Group | N | Original initial | Original robust | Original final | Original + orbit | Expanded initial | Expanded robust | Expanded dip gate | Expanded + orbit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| stable_control | 21 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 |
| uncategorised_variable | 24 | 8 | 2 | 0 | 0 | 6 | 4 | 1 | 1 |

One previously rejected variable source 4057409184527476096 passes the expanded frozen four-stage rule (it was never a new independent validation object). This triggered post-hoc quality investigation, not a claim.

| Gate | Original | Expanded |
| --- | --- | --- |
| Initial ordinary-vs-Ellis Δχ² | 70.728 | 20.360 |
| Delete-one Δχ² | 2.912 | 16.029 |
| Delete-one improvement vs null | 15.120 | 29.560 |
| Dip Δχ² | 77.420 (auxiliary) | 77.421 |
| Orbit Δχ² | 46.920 (auxiliary) | 46.921 |
| Joint χ² | 882.316 | 882.315 |

Wide fitted duration 12.75 days, angular scale 8.93 mas, relative parallax near zero, source fraction near 1, and nonlinear parameter at bound. Ordinary competitor uses duration 5 days and angular scale 40 mas at bounds. Joint fit χ² 882.32 across 2×59 matched observations is very poor in absolute terms under these adopted errors. Large score gaps alone are not adequate.

Most discriminating transit 70525919614358404: 0/9 selected CCDs used by Gaia AGIS. Observed residual -5.689 mas vs -0.009 mas in next closest transit 70530011927597224, separated by 1.776 hours and scan-angle difference 0.290°. Observed discontinuity 5.680 mas compared with 0.0072 mas for the fitted Ellis predictions on the same AGIS baseline (0.0065 mas when evaluating difference of fitted lens residual relative to fitted null). Nominal difference 20.4 times the quadrature adopted errors, not calibrated Gaussian significance. Three selected transits have no AGIS-used CCDs; two have extreme residuals. Colour BP−RP at decisive transit 2.265 vs median 2.549; colour changes could reflect variability/blending or data quality. Gaia's exclusion flag by itself does not establish artefact (true lensing could also be excluded), but paired close-in-time observations at almost identical scan angle contradict the smooth fitted lens waveform.

| Post-hoc quality variation | Matched transits | Wide Δχ² | Wide improvement vs null | Wide initial | Wide + orbit |
| --- | --- | --- | --- | --- | --- |
| exclude_zero_AGIS_transits | 56 | -2.744 | 8.737 | False | False |
| remove_max_support_1day_visit | 55 | 14.651 | 29.354 | False | False |
| AGIS_used_CCDs_only | 56 | -0.277 | 7.349 | False | False |

**Verdict: reject this anomaly as a credible Ellis candidate.** The preference disappears when fully Gaia-rejected transits are excluded or CCDs not used by AGIS are discarded. Removing the complete strongest 1-day visit also drops below the initial gap. These are source-specific retrospective diagnostics, not a new threshold or prospectively validated veto. Retain the original frozen expanded flag in score table.

External queries (failed request ≠ no crossmatch):

| Service | Status | Rows/error |
| --- | --- | --- |
| simbad | failed | <HTTPError 404: 'Not Found'> |
| gaia_source | failed | <HTTPError 400: 'Bad Request'> |
| gaia_neighbours | ok | 13 |
| ogle_eclipsing | failed | <HTTPError 503: 'Service Unavailable'> |
| ogle_microlensing | failed | <HTTPError 503: 'Service Unavailable'> |

Gaia catalogue cone returned 12 other resolved sources within 10 arcsec, closest 2.827 arcsec. This alone does not establish blending with the target. No independent OGLE or SIMBAD identification established.

## 4. Phase 6 missing-product follow-up
Separate follow-up of three previously selected stable controls. 3 scored from the 3 returned astrometry products. These are not new Phase 7 controls. All three previous missing objects were analysed in separate follow-up.
| Source ID | Original final | Expanded + orbit |
| --- | --- | --- |
| 4057588301857463296 | False | False |
| 4057543771621422336 | False | False |
| 4057261678173181184 | False | False |

## 5. Prospective survivor vetting
- 4145257900196643072 (F5/other_variable): original final=True; expanded+orbit=True. Post-hoc quality diagnostics saved; inspect before any interpretation.
- 4145491821294935168 (F5/other_variable): original final=True; expanded+orbit=False. Post-hoc quality diagnostics saved; inspect before any interpretation.
- 2920640948841313024 (F2/unclassified): original final=False; expanded+orbit=True. Post-hoc quality diagnostics saved; inspect before any interpretation.
- 4145945777814459264 (F5/unclassified): original final=True; expanded+orbit=True. Post-hoc quality diagnostics saved; inspect before any interpretation.

Separate channel contributions to the expanded-fit comparison (these sum to joint Δχ²):

| Source ID | Catalogue class | Photometry Δχ² | Astrometry Δχ² | Expanded Ellis joint χ² | Original final | Expanded + orbit |
| --- | --- | --- | --- | --- | --- | --- |
| 4145257900196643072 | SOLARLIKE | 295.34 | 0.28 | 342.28 | True | True |
| 4145491821294935168 | LPV | -61.46 | 83.91 | 328.90 | True | False |
| 2920640948841313024 | unclassified | 104.51 | 0.00 | 1612.48 | False | True |
| 4145945777814459264 | unclassified | 151.65 | 5.69 | 777.92 | True | True |

Exploratory conventional photometric-variability alternatives (constant astrometry with a smooth spline or harmonic flux model):

| Source ID | Best descriptive conventional model | Conventional χ² | Ellis χ² | Approx. BIC conventional | Approx. BIC Ellis |
| --- | --- | --- | --- | --- | --- |
| 4145257900196643072 | nonperiodic_spline_100d | 116.36 | 342.28 | 240.15 | 401.88 |
| 4145491821294935168 | nonperiodic_spline_100d | 244.31 | 328.90 | 368.11 | 388.50 |
| 2920640948841313024 | nonperiodic_spline_100d | 1162.57 | 1612.48 | 1315.32 | 1683.40 |
| 4145945777814459264 | nonperiodic_spline_100d | 409.36 | 777.92 | 536.28 | 839.03 |

These additional models were considered after flags appeared. Their BIC-like metric is descriptive only; the frequency/knot search, sparse time coverage, non-Gaussian data errors and boundary effects are not fully calibrated. A flexible spline is not a physical identification or prediction of unobserved epochs. The flagged classified controls have conventional catalogue classes; both the classified and unclassified flagged sources have apparent lensing readily matched or surpassed by a non-lensing variability description. The SOLARLIKE control 4145257900196643072 has 295.34 of 295.62 joint Δχ² from photometry, with only 0.28 from astrometry, despite passing the original and expanded gates and all source-specific AGIS sensitivity variants. Its fit is poor in absolute terms. The LPV 4145491821294935168 fails the expanded deletion test and is sensitive to CCD selection; it also has a much better conventional spline by descriptive BIC. Neither is a credible Ellis candidate; do not count them as confirmed negative astrophysical classes, but count their pipeline flags on labelled controls. Need independent astrometric support, channel-specific evidence and conventional broad variability alternatives prospectively validated before adoption.

**Unclassified F2 2920640948841313024:** all 104.51 joint Δχ² comes from photometry; both models fit angular astrometric scale exactly zero. Expanded χ² 1612.48 across 234 matched channel observations is poor; descriptive non-lensing spline χ² 1162.57, BIC-like 1315.32 vs 1683.40 Ellis. No independent astrometric support.

**Unclassified F5 4145945777814459264:** passes both original and expanded rules but G contributes 151.65 of 157.33 preference, AL only 5.69. Expanded χ² 777.92 across 110 observations. The strongest complete 1-day visit exclusion gives wide Δχ² −201.54, despite passing leave-one-transit deletion. AGIS-only still flags it, so this is not the same failure mechanism as the first retrospective anomaly; a selected Gaia-rejected CCD has substantial leverage in an outlying AL transit. Non-lensing spline χ² 409.36, BIC-like 536.28 vs 839.03 Ellis; even flexible 3-harmonic plus null AL has smaller joint χ² than Ellis. These are exploratory conventional descriptions, not identifications. Neither unclassified object merits a wormhole-candidate claim.

Independent positional ASAS-SN catalogue query (VizieR II/366/catv2021, 5 arcsec; no proper-motion epoch adjustment and no light-curve retrieval):

| Gaia source ID | Result |
| --- | --- |
| 4057409184527476096 | failed <HTTPError 404: 'Not Found'> |
| 4145945777814459264 | failed <HTTPError 404: 'Not Found'> |
| 4145257900196643072 | failed <HTTPError 404: 'Not Found'> |
| 2920640948841313024 | failed <HTTPError 404: 'Not Found'> |

No independent positional counterpart was established. HTTP errors are not evidence of absence. Catalogue reference: https://vizier.cds.unistra.fr/viz-bin/w/VizieR-3?-source=II%2F366.

## 6. Verification and decisions
- 9 frozen source files byte-identical to Week 6 checkpoint (dev_fit.py, holdout_fit.py, dip_veto.py, dev_prepare.py, prepare.py, lens.py, finite_source.py, phase6_wide.py, phase6_orbit.py). Nested objective and gate monotonicity verified for all completed fits, plus original 45 exact bridge reproduction. All successful raw batch file hashes and split-source product hashes verified. New catalogue IDs and selection/order verified.
- Retain original detector for primary search. Expanded model can recover additional spurious anomalies, as the real retrospective flag shows. Do not equate zero control flags with survey readiness; do not use repeated observations as independent controls.
- Next: predeclare AGIS/visit-coherence and absolute-fit diagnostics on a new independent sample, test sensitivity with injections explicitly preserving realistic Gaia rejection/quality patterns; compare with and without quality cuts to avoid rejecting genuine unusual lenses. Obtain independent light curves and image-level evidence for plausible survivors. Continue exact frozen original catalogue cells when the archive is available.

## Data provenance
ESA Gaia DR4 epoch photometry and astrometry: https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html and https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html (used_by_agis_al denotes inclusion in the final AGIS source update). Archive DataLink documentation: https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html . Gaia@AIP alternate Data Delivery documented scripted workflow requires API token: https://gaia.aip.de/files/cms/services/data-delivery-service/ ; no token available, not used. This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). All selection, fit and catalogue request manifests retained.
