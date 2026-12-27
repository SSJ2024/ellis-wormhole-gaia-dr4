# Phase 10 | Prospective validation of predictive visit-influence screening

27 December 2026 (Melbourne). **Locked Track A pilot.** Protocol: `03_validation/phase10/PROTOCOL.md`. This is an unreviewed model-testing experiment, not a discovery or a survey completeness/false-alarm calibration.

## 1. Executive findings

**Archival transfer:** 312 scored simulated cases on 24 distinct real cadences; Ellis recovery Phase 8 predictive 4/96, Phase 9 10/96, Phase 10 10/96. Non-Ellis flags Phase 9 1/216, Phase 10 0/216. Conditional true-signal retention 10/10 and non-Ellis rejection 1/1 (if denominator zero, not estimable). complete relative to locked eligible cohort (312 planned cases).

**Fresh independent stars:** 520 scored simulated cases on 40 distinct real cadences; Ellis recovery Phase 8 predictive 25/160, Phase 9 35/160, Phase 10 32/160. Non-Ellis flags Phase 9 1/360, Phase 10 0/360. Conditional true-signal retention 32/35 and non-Ellis rejection 1/1 (if denominator zero, not estimable). complete relative to locked eligible cohort (520 planned cases).

**Prospective Gaia controls:** 78 of 78 predeclared sources selected; 68 have both products, 66 ingested, 66 scored; 1 original-only or original-complete flags, 0 expanded reference, 0 conditional predictive and 0 influence-screened flags. No missing or failed sources count as negatives. Real controls are catalogue-labelled, not proven physical nulls.

## 2. Locked design and statistical interpretation

Phase 9 identified a false synthetic flag whose apparent predictive gain was concentrated in one observing visit. Before acquiring new sources or generating new draws, Phase 10 freezes its targeted remedy. On each conditional predictive flag, group cross-fitted AL squared-pull improvements (null minus Ellis) by quality-subset visit; choose the largest signed contributor, using earliest visit for a tie. Arithmetic deletion of its contribution (without refitting predictions) must leave gain ≥9. Additionally refit unchanged wide joint models after deleting the entire selected visit from both G and AL; require at least 25 remaining matched transits, rank 5, point-minus-Ellis χ² ≥15 and null-minus-Ellis χ² ≥25. These are sensitivity screens, not calibrated p-values. All inherited gates unchanged. Unevaluable cases cannot pass and are reported separately. The refit is deliberately not a held-out prediction.

Fresh F7 (RA 80°, Dec −20°) and F8 (RA 285°, Dec +25°) catalogue cells: 2° cones, fixed ranked random_index selection, G 15–19, both epoch flags. Each field targets 12 standard stable stars (RUWE <1.4, ≥45 catalogue matched transits) and 12 challenge stable stars (1.4≤RUWE<2, ≥30 transits). Also 15 F7 eclipsing and 15 F8 classified other variables. No substitutions. Archive transfer uses all eligible previously scored pilot stable-control cadences never injected in Phases 1–9, not an independent real-sky control cohort.

Each eligible stable cadence receives eight paired physical finite-source simulations (4 Ellis, 4 point on matched parameters) and five nuisance cases, including new double-visit artefacts and eclipsing blends. Prior illustrative ranges, actual noise, scan times, angles and recorded CCD masks retained; no Gaia processing rerun. All draws scored including out-of-bound parameters and inadequate event sampling. Truth labels describe the added synthetic signal, not the underlying object. 10000 source-cluster bootstrap resamples quantify paired differences within the selected cadence distribution. Exact binomial intervals are descriptive per-event intervals that ignore within-source dependence; they are not sky-wide rate intervals.

## 3. Synthetic recovery and non-Ellis flags

### Archival transfer

| Signal | N | Original | Reference | P8 quality | P8 predictive | P9 joint | P9 predictive | P10 influence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ellis lens | 96 | 26 | 32 | 5 | 4 | 11 | 10 | 10 |
| Point lens | 96 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Single-visit artefact | 24 | 6 | 4 | 0 | 0 | 0 | 0 | 0 |
| Aperiodic blend | 24 | 3 | 4 | 0 | 0 | 0 | 0 | 0 |
| Multi-visit confound | 24 | 5 | 4 | 0 | 0 | 1 | 1 | 0 |
| Double-visit artefact | 24 | 10 | 9 | 1 | 0 | 1 | 0 | 0 |
| Eclipsing blend | 24 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

| Radius | N | Original | Reference | P8 quality | P8 predictive | P9 joint | P9 predictive | P10 influence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 10^5–10^6 km | 48 | 16 | 22 | 2 | 1 | 5 | 4 | 4 |
| 10^6–10^7 km | 48 | 10 | 10 | 3 | 3 | 6 | 6 | 6 |

AGIS selected CCD retention median 96.98% (range 95.36–99.63%); matched AGIS transit count median 60 (range 50–68); 0/24 cadences have fewer than 25 AGIS-matched transits (including 0 with zero). 79/96 matched physical draws within wide bounds.

### Fresh independent stars

| Signal | N | Original | Reference | P8 quality | P8 predictive | P9 joint | P9 predictive | P10 influence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ellis lens | 160 | 52 | 66 | 28 | 25 | 39 | 35 | 32 |
| Point lens | 160 | 0 | 3 | 0 | 0 | 0 | 0 | 0 |
| Single-visit artefact | 40 | 17 | 14 | 5 | 3 | 5 | 0 | 0 |
| Aperiodic blend | 40 | 6 | 6 | 0 | 0 | 0 | 0 | 0 |
| Multi-visit confound | 40 | 17 | 20 | 2 | 0 | 3 | 1 | 0 |
| Double-visit artefact | 40 | 17 | 14 | 1 | 1 | 1 | 0 | 0 |
| Eclipsing blend | 40 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

| Radius | N | Original | Reference | P8 quality | P8 predictive | P9 joint | P9 predictive | P10 influence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 10^5–10^6 km | 80 | 34 | 40 | 12 | 9 | 18 | 16 | 13 |
| 10^6–10^7 km | 80 | 18 | 26 | 16 | 16 | 21 | 19 | 19 |

AGIS selected CCD retention median 98.44% (range 0.00–100.00%); matched AGIS transit count median 123 (range 0–159); 2/40 cadences have fewer than 25 AGIS-matched transits (including 2 with zero). 132/160 matched physical draws within wide bounds.

![Recovery and nuisance flags](Phase10_Recovery_and_Nuisance.png)

### Paired source-cluster bootstrap (proportions; differences are P10 − P9 and P9 − P8)

| cohort | truth | contrast | rate_difference | cluster_lo | cluster_hi | source_clusters | events |
| --- | --- | --- | --- | --- | --- | --- | --- |
| archive_transfer | Ellis | P10 − P9 | 0 | 0 | 0 | 24 | 96 |
| archive_transfer | Ellis | P9 − P8 | 0.0625 | 0.02083 | 0.125 | 24 | 96 |
| archive_transfer | Non-Ellis | P10 − P9 | -0.00463 | -0.01389 | 0 | 24 | 216 |
| archive_transfer | Non-Ellis | P9 − P8 | 0.00463 | 0 | 0.01389 | 24 | 216 |
| fresh | Ellis | P10 − P9 | -0.01875 | -0.04375 | 0 | 40 | 160 |
| fresh | Ellis | P9 − P8 | 0.0625 | 0.025 | 0.1 | 40 | 160 |
| fresh | Non-Ellis | P10 − P9 | -0.002778 | -0.008333 | 0 | 40 | 360 |
| fresh | Non-Ellis | P9 − P8 | -0.008333 | -0.025 | 0.002778 | 40 | 360 |

### Descriptive exact 95% event-level intervals (dependent events)

| cohort | truth | gate | flags | n | rate | event_exact_lo | event_exact_hi |
| --- | --- | --- | --- | --- | --- | --- | --- |
| archive_transfer | Ellis | predictive_screened | 4 | 96 | 0.04167 | 0.01147 | 0.1033 |
| archive_transfer | Ellis | conditional_predictive | 10 | 96 | 0.1042 | 0.05109 | 0.1832 |
| archive_transfer | Ellis | influence_screened | 10 | 96 | 0.1042 | 0.05109 | 0.1832 |
| archive_transfer | Ellis | P10 retention given P9 | 10 | 10 | 1 | 0.6915 | 1 |
| archive_transfer | Non-Ellis | predictive_screened | 0 | 216 | 0 | 0 | 0.01693 |
| archive_transfer | Non-Ellis | conditional_predictive | 1 | 216 | 0.00463 | 0.0001172 | 0.02552 |
| archive_transfer | Non-Ellis | influence_screened | 0 | 216 | 0 | 0 | 0.01693 |
| archive_transfer | Non-Ellis | P10 retention given P9 | 0 | 1 | 0 | 0 | 0.975 |
| fresh | Ellis | predictive_screened | 25 | 160 | 0.1562 | 0.1037 | 0.222 |
| fresh | Ellis | conditional_predictive | 35 | 160 | 0.2188 | 0.1573 | 0.2909 |
| fresh | Ellis | influence_screened | 32 | 160 | 0.2 | 0.141 | 0.2704 |
| fresh | Ellis | P10 retention given P9 | 32 | 35 | 0.9143 | 0.7694 | 0.982 |
| fresh | Non-Ellis | predictive_screened | 4 | 360 | 0.01111 | 0.003035 | 0.0282 |
| fresh | Non-Ellis | conditional_predictive | 1 | 360 | 0.002778 | 7.032e-05 | 0.01538 |
| fresh | Non-Ellis | influence_screened | 0 | 360 | 0 | 0 | 0.01019 |
| fresh | Non-Ellis | P10 retention given P9 | 0 | 1 | 0 | 0 | 0.975 |

### Quality-stratified transfer (descriptive)

| cohort | stratum | truth | sources | N | conditional_predictive | influence_screened |
| --- | --- | --- | --- | --- | --- | --- |
| archive_transfer | CCD fraction < 0.98 | Ellis | 14 | 56 | 5 | 5 |
| archive_transfer | CCD fraction < 0.98 | Non-Ellis | 14 | 126 | 1 | 0 |
| archive_transfer | CCD fraction ≥ 0.98 | Ellis | 10 | 40 | 5 | 5 |
| archive_transfer | CCD fraction ≥ 0.98 | Non-Ellis | 10 | 90 | 0 | 0 |
| fresh | CCD fraction < 0.98 | Ellis | 13 | 52 | 7 | 6 |
| fresh | CCD fraction < 0.98 | Non-Ellis | 13 | 117 | 0 | 0 |
| fresh | CCD fraction ≥ 0.98 | Ellis | 27 | 108 | 28 | 26 |
| fresh | CCD fraction ≥ 0.98 | Non-Ellis | 27 | 243 | 1 | 0 |

![Quality transfer](Phase10_Quality_Transfer.png)

## 4. Influence diagnostic among conditional predictive flags

| cohort | truth | conditional_flags | ablation_pass | refit_pass | unevaluable | both_pass |
| --- | --- | --- | --- | --- | --- | --- |
| archive_transfer | Ellis | 10 | 10 | 10 | 0 | 10 |
| archive_transfer | Non-Ellis | 1 | 0 | 1 | 0 | 0 |
| fresh | Ellis | 35 | 32 | 35 | 0 | 32 |
| fresh | Non-Ellis | 1 | 0 | 1 | 0 | 0 |

![Influence margins](Phase10_Influence_Margins.png)

Non-Ellis conditional flags, including any surviving:

| cohort | source_id | trial | truth | conditional_null_gap | influence_gain_without_top | influence_refit_delta | influence_refit_improvement | influence_status | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| archive_transfer | 4057471689191670656 | smooth | multivisit_confound | 18.18 | 8.686 | 88.44 | 1980 | evaluated | False |
| fresh | 2969217308132908928 | smooth | multivisit_confound | 24.39 | 4.729 | 367.1 | 1607 | evaluated | False |

Illustrative archival transfer nuisance rejection: cadence 4057471689191670656, multivisit_confound; conditional gain 18.179, after ablation 8.686 (margin from locked threshold: -0.314). The independent refit point−Ellis and null−Ellis gaps are 88.436 and 1979.785. A threshold crossing is not a claim of robust universal rejection.

![Rejected nuisance case](Phase10_Nuisance_Case_Study.png)

Illustrative fresh independent stars nuisance rejection: cadence 2969217308132908928, multivisit_confound; conditional gain 24.393, after ablation 4.729 (margin from locked threshold: -4.271). The independent refit point−Ellis and null−Ellis gaps are 367.126 and 1606.693. A threshold crossing is not a claim of robust universal rejection.

![Rejected nuisance case](Phase10_Fresh_Nuisance_Case_Study.png)

Ellis conditional flags rejected by the new gate:

| cohort | source_id | trial | truth | conditional_null_gap | influence_gain_without_top | influence_refit_delta | influence_refit_improvement | influence_status | influence_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| fresh | 2037035952649621248 | r5_0 | ellis | 10.27 | 7.802 | 23.91 | 78.56 | evaluated | False |
| fresh | 2975388763821074432 | r5_1 | ellis | 9.423 | 3.559 | 115.3 | 758.3 | evaluated | False |
| fresh | 2969684806731814016 | r5_0 | ellis | 13.03 | 4.155 | 171.2 | 1057 | evaluated | False |

## 5. Fresh prospective real observations

| field | group | selected | photometry | astrometry | both | ingested | N | Original | Reference | P8 quality | P8 predictive | P9 joint | P9 predictive | P10 influence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| F7 | stable_standard | 12 | 12 | 12 | 12 | 12 | 12 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| F7 | stable_challenge | 12 | 10 | 12 | 10 | 9 | 9 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| F8 | stable_standard | 12 | 12 | 12 | 12 | 12 | 12 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| F8 | stable_challenge | 12 | 11 | 8 | 7 | 7 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| F7 | eclipsing | 15 | 15 | 15 | 15 | 15 | 15 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| F8 | other_variable | 15 | 13 | 13 | 12 | 11 | 11 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

![Prospective controls](Phase10_Prospective_Controls.png)

No expanded+orbit reference flags; the nested screens cannot establish incremental real-data rejection in a cohort with no expanded reference flags.

### Original-detector flags: descriptive post hoc follow-up

| source_id | field | group | old_delta | wide_delta | wide_ellis_chi2 | wide_ellis_at_bound | orbit_chi2 | wide_after_orbit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2962023340992149376 | F7 | stable_challenge | 57 | 13.34 | 471.4 | True | 460.7 | False |

Gaia 2962023340992149376 passes the original complete detector, but the expanded point-minus-Ellis gap is 13.342 (initial required ≥15). Expanded Ellis χ² 471.377; periodic orbital-motion competitor χ² 460.713. The expanded Ellis fit is at a parameter bound: True. Raw χ² comparisons do not establish physical orbital identity. This source is not a Phase 9 or Phase 10 candidate, and no external confirmation is claimed.

![Post hoc real-source model comparison](Phase10_Real_Diagnostic_2962023340992149376.png)

| source_id | orbit_period_days | orbit_max_projected_amp_mas | orbit_flux_fractional_amp | orbit_g_chi2 | orbit_al_chi2 | orbit_minus_wide_ellis |
| --- | --- | --- | --- | --- | --- | --- |
| 2962023340992149376 | 1878 | 0.7024 | 0.0007407 | 157.5 | 303.2 | -10.66 |

The orbital competitor was repeated from the frozen model, and the saved expanded fit predictions independently reconstructed; this is an exploratory post hoc diagnostic, not part of the locked selection rule.

These are new F7/F8 cells, separate from the original 360-target programme (178 selected/169 scored through Phase 9). Catalogue classes and stable labels are imperfect; a real flag would require independent conventional-source vetting, not be a confirmed wormhole. No external follow-up or candidate counterpart confirmation is claimed.

## 6. Interpretation and next step

All 2 new conditional non-Ellis flags fail the added rule. This is encouraging independent rejection evidence for these injected nuisance distributions, not sufficient to estimate a low survey false-alarm rate.

The additional gate rejects 3 conditional Ellis injections in this experiment. Keep all preceding rankings available; neither a pass nor a failure proves source identity. A much larger, representative validation incorporating blended variable stars, binaries, compact-object microlensing, scan-correlated errors, quality changes that Gaia would make for real events, and survey-scale trials calibration is required. Predeclare new thresholds if desired and validate on held-out cadences rather than retuning this cohort. Then perform a broader anomaly search with independent astrometric/photometric and spectroscopic follow-up. The bounded Phase 10 pilot cannot support an abundance bound, false discovery rate or existence claim.

## 7. Reproducibility and data provenance

Protocol SHA-256: `870067a64916fb58558520788559f1232e04eab5d0c0a9a69884bf094b0de95c`. Verification status: passed; 14 inherited code files compared against Week 9 archive; 832 synthetic events checked, 2496 injection files hashed; 145 raw split Gaia products verified. Reconstructed signal, mask, fold, residual and nested gate checks are separate from re-optimizing every numerical fit. Code, draw tables, scores, full manifests, plots and raw/derived products archived.

Data credit: ESA/Gaia/DPAC. Public Gaia DR4 archive and DataLink: https://gea.esac.esa.int/archive/ . The previous scientific manuscript describes phases 1–9; this report is a supplementary update, not a new peer-reviewed paper.
