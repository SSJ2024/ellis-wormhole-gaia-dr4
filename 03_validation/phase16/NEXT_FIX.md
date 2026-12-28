# Phase 16 decision and Phase 17 research direction

**Phase 16 technical NO-GO (6/7 conditions); survey NO-GO.** Both prior
multivisit witnesses abstain, but a new ordinary point-lens injection
survives. New-draw archival validation: 63/360 Ellis, 1/3240 conventional,
0 errors. The source and trial ID, all raw/derived data and holdout
predictions are archived.

## Root cause and testable correction
See [failure diagnosis](diagnostics/REPORT.md). The known true AL point
displacement predicts held-out visits better than fitted Ellis, but a wider,
truth-independent optimization improved training without fixing predictive
failure. Fitted model parameters are poorly identified on this sparse
variable background. Do not use true injection parameters or tune thresholds
on the locked Phase 16 archive.

The conservative boundary-abstention option addresses the epistemic issue
without asserting a conventional class. It has a separately frozen
[development protocol](boundary_development/PROTOCOL.md); its retrospective
and secondary transfer results do not change the Phase 16 NO-GO result.

## Required further work
1. Recover original Antigravity A/B source code, witness 4700349128558770560,
   original draw locks and raw/derived evidence, then test both Phase 16
   and the development rule on the known witness.
2. Develop training-only predictive uncertainty over joint point-lens and
   variable-background morphology: multi-basin parameter sets / predictive
   mixtures, high-impact short-duration events, parallax and blend
   uncertainty, measured visit covariance, separate photometric and AL
   model-mismatch checks. Use equally defensible competitor complexity
   treatment. Do not certify ambiguous point-hypothesis fits as Ellis.
3. Freeze new, source/field-disjoint stable and variable controls with
   normal point lenses including difficult short, high-impact, parallax and
   variable-background cases. Assess paired Ellis retention and family
   specificity without post-score tuning. An exploratory gate pass on
   post-hoc or secondary analysis is not blinded discovery validation.
4. Establish representative independent source-level calibration and
   account for selection/missingness, then cross-match known real survey
   lenses and appropriate control populations. See SURVEY_READINESS.md.
   Do not run a 10,000-source candidate hunt until the scientific readiness
   gate passes. No wormhole is claimed.
