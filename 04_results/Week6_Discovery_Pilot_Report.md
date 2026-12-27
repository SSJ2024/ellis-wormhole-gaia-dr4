# Ellis wormhole search | Week 6 checkpoint
26 December 2026. Restricted Gaia DR4 pilot, original-detector comparison and independent-cadence transfer stress test. **These are exploratory anomaly tests, not detection of an Ellis wormhole, nor a survey abundance constraint.**

## 1. Frozen pilot selection and real-sky results
First predeclared narrow search beyond the earlier benchmark/control samples. One previously unused inner-Galactic cone (ICRS RA 266.4°, Dec −29.0°, radius 1°). Gaia G magnitude 15–18.5, RUWE below 1.8, at least 45 catalogue matched astrometric transits and both epoch data availability flags. Select TOP 24 variable/possible-variable without best catalogue class and TOP 24 NON_VARIABLE, ascending random_index. The final 48 IDs are distinct and disjoint from the prior 88 holdout and 20 development sources. The selected variable group contains 19 VARIABLE and 5 POSSIBLE entries. These ensemble labels are not astrophysical identifications.

Initial synchronous ESA TAP and AIP mirror attempts failed. Earlier asynchronous jobs entered EXECUTING but their job IDs were lost during the interruption; no data were attributed to them. The rerun successfully obtained both complete sorted TOP-24 lists using identical selection plus random_index <50,000,000. This is logically equivalent to the unrestricted TOP-24 because the respective maximum returned ranks are 3,357,745 and 569,473, both inside the prefix. Verified the query selection and file hashes; official UWS job URLs, ADQL, raw catalogue responses, raw epoch products and SHA-256 retrieval manifests are retained. The catalogue is distinct from the original 360-control plan.

| Group | Selected | G epoch | AL epoch | Paired | Scored | Initial flag | Robust flag | Final flag |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| stable_control | 24 | 24 | 21 | 21 | 21 | 1 | 0 | 0 |
| uncategorised_variable | 24 | 24 | 24 | 24 | 24 | 8 | 2 | 0 |

Original detector only. Same canonical quality/matched-transit preprocessing, ≥25 matched transits, 0.5% photometric and 0.15 mas astrometric floors, constant G + five-parameter astrometry null. Ordinary point-mass vs weak-field Ellis lens joint fit: require χ²(point)−χ²(Ellis) ≥15 and χ²(null)−χ²(Ellis) ≥25; remove most supportive transit and require both gates on refit; require best non-lensing dip-model χ²−χ²(Ellis) ≥15. No threshold or modified model tuning on new pilot sources. Data availability and ingestion failures are counted separately, not as negatives.

**Real data:** 45/48 have both epoch products; 45/48 were actually scored; 0 final flags among the 45 scored. No inference is possible for unscored objects. No source survived all three frozen gates; no candidate was discovered in this limited field.

Top initial-fit Ellis preferences (actual real-source scores, not candidates unless all gates pass):

| Gaia DR4 source_id | Group | Matched transits | Δχ² | Initial | Robust | Final |
| --- | --- | --- | --- | --- | --- | --- |
| 4057409184527476096 | uncategorised_variable | 59 | 70.73 | True | False | False |
| 4057296690742341760 | stable_control | 57 | 60.97 | True | False | False |
| 4057141114141832192 | uncategorised_variable | 77 | 41.38 | True | True | False |
| 4057215193772174464 | uncategorised_variable | 60 | 40.97 | True | True | False |
| 4057531956177067904 | uncategorised_variable | 52 | 30.74 | True | False | False |
| 4060587185449748992 | uncategorised_variable | 67 | 19.56 | True | False | False |
| 4056890081897291648 | stable_control | 66 | 17.67 | False | False | False |
| 4056873928523434880 | uncategorised_variable | 70 | 16.85 | True | False | False |
| 4057253122597452800 | uncategorised_variable | 66 | 15.22 | True | False | False |
| 4056879632240232448 | uncategorised_variable | 60 | 15.06 | True | False | False |

### Real anomalies rejected by the final non-lensing competitor

| Gaia DR4 source ID | Joint Δχ² | Delete-one Δχ² | Best dip model | Dip gap (need ≥15) | Fitted angular scale (mas) |
| --- | --- | --- | --- | --- | --- |
| 4057215193772174464 | 40.97 | 21.35 | periodic | -56.30 | 0.296 |
| 4057141114141832192 | 41.38 | 26.31 | pair | 5.14 | 0.000 |

Large original improvements alone are not reliable: the competing non-lensing solutions must also be excluded. A zero fitted angular scale does not give independent astrometric evidence. See Phase6_Rejected_Flags.png for the observed flux and along-scan residuals with the sampled lens predictions for up to three rejected high-score objects.

## 2. Development experiment
Eight reused development star cadences; 48 matched Ellis/ordinary lens placements (2 per star in each of three log-radius bins), plus 24 nuisance cases, all drawn and saved before scoring. Finite uniform stellar disk, co-centred constant blending, actual residuals and scan angles. Wider detector: jointly fit source fraction 0.2–1 and expand duration to 5–1000 d, angular scale to 0–40 mas and relative parallax to 0–3. Fit both lens types with the same freedom; nested original model non-worse for both objectives, which does not guarantee improved classification. Full-window grid plus local fits. Original 15/25/15 thresholds and deletion test remain. Because nuisance flags emerged, a shared-period sinusoidal flux + astrometric ellipse competitor (5–2000 days, 15-point gap) was added in development, so development gains are exploratory.

| Truth | N | Original initial | Original robust | Original final | Original + orbit | Expanded initial | Expanded robust | Expanded final | Expanded + orbit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| dips_jitter | 8 | 2 | 0 | 0 | 0 | 1 | 0 | 0 | 0 |
| ellis | 48 | 20 | 14 | 6 | 6 | 26 | 19 | 11 | 11 |
| orbit | 8 | 0 | 0 | 0 | 0 | 1 | 1 | 1 | 0 |
| point | 48 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 |
| variable_blend | 8 | 6 | 6 | 2 | 0 | 6 | 6 | 2 | 0 |

| Throat km | N | Original final | Expanded final | Original + orbit | Expanded + orbit | Original in bounds | Expanded in bounds |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 10^4–10^5 | 16 | 1 | 2 | 1 | 2 | 16 | 16 |
| 10^5–10^6 | 16 | 3 | 4 | 3 | 4 | 16 | 16 |
| 10^6–10^7 | 16 | 2 | 5 | 2 | 5 | 5 | 11 |

Of the Ellis events, 6 passed both orbital-gated rules, 5 only expanded, 0 only original. The expanded model improves recovery from 6/48 to 11/48, with 3 nuisance flags before the orbital check, zero after. No unbiased false-alarm estimate follows.

## 3. Locked transfer stress test
Disjoint observing cadences from development: 30 earlier F1 stable holdout stars, 60 matched lens placements (one each in two radius bins) with 30 eccentric Keplerian orbit cases and 30 harmonic variable-blend cases. New injections, but these cadences were previously used in Phase 5 and are not independent newly observed stars. Sixteen source distances are anchored to inverse epoch-fit parallax; other source distances, stellar radii, and event geometry assumed as documented. All 180 cases included irrespective of fitter bounds. Test frozen widened model and shared-period competitor unchanged. No tuning to transfer scores.

| Truth | N | Original initial | Original robust | Original final | Original + orbit | Expanded initial | Expanded robust | Expanded final | Expanded + orbit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| eccentric_orbit | 30 | 1 | 0 | 0 | 0 | 8 | 2 | 2 | 0 |
| ellis | 60 | 24 | 18 | 17 | 13 | 31 | 24 | 24 | 22 |
| harmonic_blend | 30 | 25 | 24 | 1 | 0 | 25 | 24 | 2 | 0 |
| point | 60 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

| Throat km | N | Original final | Expanded final | Original + orbit | Expanded + orbit | Original in bounds | Expanded in bounds |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 10^5–10^6 | 30 | 10 | 12 | 9 | 11 | 22 | 26 |
| 10^6–10^7 | 30 | 7 | 12 | 4 | 11 | 6 | 15 |

Original final (no orbit): 17/60 Ellis, 1/120 non-Ellis. Expanded without orbit: 24/60 Ellis, 4/120 non-Ellis. Expanded plus orbit: 22/60 Ellis, 0/120 non-Ellis. The additional orbital gate removes two genuine simulated expanded-model Ellis flags alongside four nuisance flags. Comparing the two orbital-gated algorithms, 13 shared Ellis recoveries, 9 expanded-only, and 0 original-only; comparing the original frozen detector and the modified full pipeline, 14 shared, 8 new and 3 lost. Exact descriptive rates are conditional on the chosen injections and observing cadences; trials share source-level noise and selection, so a naive i.i.d. uncertainty interval would not describe the real sky. Even hypothetically independent 0/120 non-Ellis flags gives a one-sided 95% upper bound of 2.47%, not a usable survey-level false-alarm bound.

## 4. Verification and limits
- 300 unique simulated cases, 600 photometry/astrometry files audited with per-file SHA-256, verified matched transit IDs, exact draw/score identity and exact orbital-gate union. Both models satisfy the nested fit objective at tolerance 1e-7. All selected real source IDs verified, successful raw product hashes checked. 
- Original fitter/preprocessing/physics/veto verified byte-identical to Week 5 for 7 files: dev_fit.py, holdout_fit.py, dip_veto.py, dev_prepare.py, prepare.py, lens.py, finite_source.py.
- The search is a local 48-source enrichment pilot rather than a complete unbiased sky search. Catalogue and quality cuts can exclude real lensing; sparse sampling, residual correlations, astrometric systematics, blending and variable stars remain limiting. Report zero flags as 0 among scored sources, not as a rule-out of wormholes.
- The weak-field Ellis template is one specific lens geometry, not a general wormhole test. Ordinary dark lenses, binaries, blended variability, non-lensing dips and calibration artefacts may imitate individual signatures. No inferred throat radius, space density or all-sky discovery significance from an anomaly.
- Expanded detector is promising but not adopted for real-sky discovery: need newly selected prospective independent, multi-field real controls and independently constructed astrophysical nuisance populations. The original 360-control target is still a separate incomplete cohort. If no pilot survivors, scale the predeclared original-detector search and matched real controls while improving population priors; if survivors, independently vet those sources before further claims.

## Files and provenance
Gaia catalogue and epoch input from ESA DR4 Archive; sample and raw data under 01_data/pilot, complete acquisition manifests under 03_validation/phase6. See PROTOCOL.md and transfer/PROTOCOL.md for the locked selections and observational/physical assumptions. All figures are regenerated from included CSVs by 02_code/phase6_report.py. Scientific/theoretical references and DataLink provenance are carried forward in the Week 1–5 reports. Pilot results are actual archive observations; development and transfer time series are synthetic injected or nuisance cases.
