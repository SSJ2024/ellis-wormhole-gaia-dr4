# Phase 13b: corrected conditional astrometric cross-validation
**28 December 2026 | Technical research addendum | Unreviewed**  
Baseline: [v0.13.0](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/releases/tag/v0.13.0), commit `2994852c343170d364314553705138e15400f387`. Data: ESA/Gaia/DPAC. Original Phase 13 code, protocols and release remain unchanged.

## Executive finding
The original Phase 13 used full-AGIS joint-fit parameters to seed each apparently held-out AL fold, including a sign fixed from full data. This allowed excluded AL values to influence predictions through orientation and local optimization basins. A controlled perturbation of 18 held-out astrometric transits, retaining the same 62 training AL values and all photometry, changed previous predictions by up to 2.953209 mas (point lens) and 4.260680 mas (Ellis lens). Training-only Phase 13b predictions changed by exactly 0 mas for all three models. Perturbing TRAINING AL did alter predictions, confirming the invariance test has power. All three regression tests passed.

The corrected retrospective cascade recovered **88/363 (24.24%)** Ellis injections, compared with 88/363 (24.24%) for Phase 13 and 56/363 (15.43%) for Phase 12b. All detectors had zero flags among 1,331 non-Ellis injections. One prior Ellis recovery was lost and another gained. The stricter complete-ablation category also retained all 88. No additional real-source flag appeared. These are method-validation results, not evidence of astrophysical wormholes.

![Recovery](phase13b/Phase13b_Recovery.png)

## Reproducibility
- Exact v0.11.0 prerequisite ZIP SHA-256 matched the release; all five v0.13.0 ZIPs and the gzip manifest SHA-256 matched the published digests.
- All 9,205 manifest entries had the declared byte counts and SHA-256 hashes on extraction; ZIP CRC checks passed. The source and report files tracked by the repository were overlaid separately. The remotely tracked Phase 11 RESOURCE_CHECKPOINT.md differs from its archived earlier copy; this was not part of the frozen code.
- All 27 original Phase 13 frozen modules matched, as did 22 P12, 20 P11 and 14 P10 modules. The original release tagged code is neither edited nor retagged.
- All 1,694 validation injection arrays were regenerated from locked draws, derived Gaia cadences, and frozen injection generator; all ratio, CCD shifts, G flux, AL and AL shift fields matched tolerance (rtol 1e-9, atol 1e-8), and all original NPZ SHA-256 hashes matched.
- Real-source accounting follows the original report generator's exclusion of source 3089372935251242752 (9 transits), which is actually the excluded shard present in the archive; release prose instead names 3095656369325529600, not present in that shard directory. This is a corrected provenance note, not a change to the 1,054-source denominator.

## Methods
For quality-selected visits, assign sorted distinct visit indexes round-robin to up to five folds. Use all AGIS-eligible G photometry as conditional input; each fold only receives training AL values. Train-only grid ranks, both sign branches, three diverse seeds plus opposite sign of top two, 160 least-squares evaluations; same bounds (5–3000 d, thetaE <=100 mas, piE <=3, source fraction 0.2–1). Fit nuisance linear astrometric coefficients on training AL only. Predict AL for known excluded epoch geometry and compute squared standardized residuals. Null minus Ellis gap >=9, point minus Ellis gap >=-9. All original prescreen, conventional and secondary in-sample deletion thresholds unchanged.

![Perturbation test](phase13b/Phase13b_Leakage_Test.png)

**Important distinction:** all photometry is observed during conditional prediction; full-data prescreen selection still conditions which candidates are tested, so this is not unconditional or nested out-of-sample performance. Deletion robustness diagnostics remain warm-started in-sample procedures, and are not interpreted as independent forecasts. The stricter category explicitly requires complete nominated LOVO/L2VO cover.

## Retrospective corrected outcomes
2,748 records were re-evaluated: 1,694 injections and 1,054 real sources. All 189 original CV-eligible records were refitted (120 F13–18, 65 F19–24 injections, 4 real F25–32); 2,559 genuine upstream negative gates were carried from immutable archival scores because unchanged. No record reaching CV was excluded based on previous outcome. Original full-data scan/smooth comparisons were reused only where computed; newly passing records were evaluated where needed. AGIS full-data model was reconstructed only AFTER CV for deletion nomination; maximum absolute replay delta difference 0.001209, maximum improvement difference 0.000000068. All eligible post-morphology cases had newly nominated LOVO/L2VO refits. 0 errors and 0 unevaluable.

| Cohort | P12b Ellis | P13 Ellis | P13b Ellis | P13b non-Ellis |
|---|---:|---:|---:|---:|
| F13–F18 | 36/219 | 59/219 | 59/219 | 0/803 |
| F19–F24 | 20/144 | 29/144 | 29/144 | 0/528 |
| Combined | 56/363 | 88/363 | 88/363 | 0/1331 |

Paired bootstrap (20,000 replicates, source cluster resampling, 121 combined clusters) P13b vs P12b +8.815 percentage points, 95% percentile interval [+5.785, +12.121] pp. Relative recovery improvement +57.1%. P13b vs P13 delta 0.000 pp, 95% interval [-0.826, +0.826] pp. CV pass count changed from 126 to 110. Final-event swaps: 4267842176698409856/r5_0_ellis lost; 6776348710978160640/r6_0_ellis gained. Both on F19–24.

![Corrected out-of-fold gaps](phase13b/Phase13b_CV_Comparison.png)

![Gate outcomes](phase13b/Phase13b_Gate_Attrition.png)

The corrected combined real-source outcome is 0/1,054 flags, including 0/268 F25–32, 0/133 F19–24 and 0/653 historical sources. No real source labels establish truth, so this is not a false-positive-rate estimate.

The one-sided binomial zero-event upper bound for 1,331 nuisance events is 0.2248% **if independent**; the source-cluster 121-cluster zero-flag bound is 2.4454% under independent clusters. These synthetic nuisance samples are not an all-sky prior. A 0.1% bound would require >=2,995 independent trials; 0.01% requires >=29,956. The sparse sampling, limited nuisance classes, nonrepresentative stable-source design and correlated cadence trials limit extrapolation.

## Reproduce
Reconstruct the baseline using v0.11.0 plus the five v0.13.0 ZIPs. Overlay the repository's Phase 13b code and protocols. From the reconstructed root:
```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python 02_code/phase13b_tests.py
python 02_code/phase13b_verify_archive.py
python 02_code/phase13b_replay.py --workers 7
python 02_code/phase13b_report.py
```
The shard runner resumes from existing JSON files. Complete score CSV, per-transit predictions, fold fits, subset refits, checksums and logs are retained in the corrective evidence archive. All earlier protocols remain frozen. For any new forward scoring use phase13b_detector.screen in a single-worker process, not concurrent threading (the scoped legacy callback adapter is process-local).

## Decision
The correction preserves retrospective sensitivity and nuisance rejection. Freeze P13b for independent prospective testing; do not tune from these retrospective data. No scale-up decision before the genuinely new F33–36 transfer yields adequate completion, zero errors, no nuisance flags and a positive paired recovery comparison. The new synthetic transfer from earlier released F25–32 real-hunt cadences, if scored, is secondary evidence and not a substitute for new fields. Do not use Phase 13/13b as a confirmed discovery or population-level exclusion.
