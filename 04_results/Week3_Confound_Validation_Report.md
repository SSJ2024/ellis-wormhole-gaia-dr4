# Ellis wormhole | Phase 3 validation and confound stress checkpoint

26 December 2026. Development-only model revisions and limited independent control validation; no astronomical candidate survey.

## Independent control experiment (frozen protocol)

See PROTOCOL.md for the selection and classifier rules locked before new-field scoring. Six new sky fields and 360 catalogue targets were planned. Gaia archive service errors and timeouts prevented full retrieval. Acquisition was deliberately paused after repeated timeouts and slow batch responses; uncompleted requests must be resumed rather than treated as missing observations or negative events. The equivalent two-stage catalogue retry preserves the order and eligibility of the original query if sufficient candidates are returned. Only actual fitted sources enter counts; catalogue flags are proxies, not verified negative physical truth.

Catalogue candidates: 88; fields represented: 2; photometry products received: 50; astrometry products received: 30; complete product pairs: 30.

| Control class | Catalogue-selected | Both products received | Joint fit completed |
| --- | --- | --- | --- |
| stable | 30 | 1 | 1 |
| eclipsing | 28 | 14 | 14 |
| other_variable | 30 | 15 | 15 |

Actually scored fields: F1. Although new relative to development, the available subset is geographically concentrated.

The two-stage flag uses the unchanged original thresholds plus deletion and refit of the most influential transit. Results are source-level descriptive flag rates. Exact binomial intervals shown assume independent sources; spatial clustering and incomplete retrieval limit inference. The deliberately enriched class mix is not representative of Gaia.

| Mode | Control class | Scored | Initial flags | Robust flags | Robust rate [95% CI] |
| --- | --- | --- | --- | --- | --- |
| joint | stable | 1 | 0/1 | 0/1 | 0.0% [0.0, 97.5] |
| joint | eclipsing | 14 | 10/14 | 8/14 | 57.1% [28.9, 82.3] |
| joint | other_variable | 15 | 2/15 | 2/15 | 13.3% [1.7, 40.5] |
| g | stable | 1 | 0/1 | 0/1 | 0.0% [0.0, 97.5] |
| g | eclipsing | 14 | 10/14 | 9/14 | 64.3% [35.1, 87.2] |
| g | other_variable | 15 | 2/15 | 2/15 | 13.3% [1.7, 40.5] |

Sources passing the robust rule are not confirmed wormholes and require explicit non-lensing alternative fits. They are independent controls, not a search sample.

| Gaia source ID | Control class | Initial Δχ² | Refit Δχ² |
| --- | --- | --- | --- |
| 2539802870103519104 | other_variable | 32.93 | 31.57 |
| 2552671794713220096 | eclipsing | 286.35 | 213.61 |
| 2551957387033051392 | eclipsing | 338.93 | 50.26 |
| 2551776723528311168 | other_variable | 33.77 | 21.09 |
| 2551967660595236864 | eclipsing | 211.39 | 117.25 |
| 2551841354196634496 | eclipsing | 242.10 | 171.65 |
| 2551976078730731776 | eclipsing | 238.82 | 299.73 |
| 2577257768063417856 | eclipsing | 1182.20 | 484.37 |
| 2552557509927801216 | eclipsing | 433.78 | 588.88 |
| 2577292845061108224 | eclipsing | 254.23 | 84.10 |

## Blending stress test (development stars only)

Eight stable stars from Week 2, one new simulated geometry per star; paired ordinary/Ellis injections at source fractions 1, 0.5, 0.25. Real flux and AL residuals preserved; uncertainties fixed. The unresolved constant blend shares baseline position and motion, and dilutes the photometric signal by source fraction and the astrometric centroid by f_s A/(1−f_s+f_s A). Actual blends can have different positions and motion.

Three fractions per star are correlated; rates are descriptive. Both lens models use the original unblended fitter. The exploratory blend-aware variant fits a free source fraction for BOTH models and locally refines Week 2 solutions from several blend fraction starts; it is not a complete independent global search. Its results below use the original first-stage flag only, not a robustness refit.

| Truth | Lensed source light fraction | Unblended fitter initial | Unblended fitter robust | Blend-aware fitter initial |
| --- | --- | --- | --- | --- |
| ellis | 100% | 6/8 | 6/8 | 6/8 |
| ellis | 50% | 4/8 | 3/8 | 5/8 |
| ellis | 25% | 0/8 | 0/8 | 0/8 |
| point | 100% | 0/8 | 0/8 | 0/8 |
| point | 50% | 0/8 | 0/8 | 0/8 |
| point | 25% | 0/8 | 0/8 | 0/8 |

## Synthetic non-lensing dimming confounds (development stars only)

On the same eight stars, inject a periodic Gaussian primary/secondary eclipse, a single localized Gaussian dip, and two equal Gaussian dips, with sky-position photocentre unchanged. These are phenomenological stress tests, not self-consistent binary or dust simulations. They intentionally probe the shallow dimming features used by the Ellis model.

| Synthetic non-lensing class | Initial Ellis flags | Robust Ellis flags |
| --- | --- | --- |
| periodic_eclipses | 5/8 | 4/8 |
| single_dip | 4/8 | 2/8 |
| two_dips | 5/8 | 3/8 |

## Exploratory competing dimming models

Fit non-lensing single-Gaussian dip, symmetric double dip and repeating two-eclipse templates to the same flux data, with null astrometry. An Ellis fit must beat the best dimming model by Δχ² ≥15. Approximate all-window grid, period range 1–200 d and local refinement; parameter complexity, multiple trials and possible photocentre motion are not calibrated. This rule was motivated by synthetic confounds and is not independently validated. Only previously robust events are evaluated; the following counts are conditional and refer to the development set.

| Known simulation | Previously robust events evaluated | Still passed dip veto |
| --- | --- | --- |
| ellis | 56 | 41 |
| periodic_eclipses | 4 | 0 |
| single_dip | 2 | 0 |
| two_dips | 3 | 0 |

## Secondary exploratory test on real control flags

The dip-veto model was constructed from development simulations, not fitted/tuned to these control-class outcomes. However, this extension was not in the original frozen holdout protocol. It is therefore a secondary exploratory analysis. The original joint robust flags remain the primary result.

| Control class | Robust flags tested | Still passed dip veto |
| --- | --- | --- |
| stable | 0 | 0 |
| eclipsing | 8 | 0 |
| other_variable | 2 | 0 |

The best dimming alternative is not a confirmed period or physical identification. Strongly variable real sources may show non-lensing periodic or other structures. Even zero surviving flags in this enriched incomplete sample does not establish a survey false-alarm rate.

For the original 72 Ellis injections, sequential original, robustness and competing-dip rules retain 41/72. For the 24 synthetic non-lensing confounds all previously robust flags were vetoed in this development test.

## Scientific decision

Do not run an all-sky candidate search. The frozen test was designed for 360 controls; database attrition and incomplete field coverage prevent its completion. The development simulations show robust false flags from non-lensing dips and loss of sensitivity with blending. Explicit alternative hypotheses must be evaluated and the new combined decision rule locked on further independent control data before a real candidate search. The detection efficiency depends on source fraction, cadence, noise and lens geometry.

## Credits

ESA Gaia DR4, DPAC. Documentation: https://gea.esac.esa.int/archive/documentation/GDR4/. Source data/query provenance in 01_data/holdout; Week 2 precedent in Week2_Development_Report.md.
