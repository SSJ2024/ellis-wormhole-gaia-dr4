# Post-lock analysis of the Phase 16 surviving conventional control

**This is development evidence, not blind validation and not a real candidate.**
The one surviving synthetic conventional control is
`3096079956177547008 / r4_point`, a point-lens injection on a real Gaia
SOLARLIKE variable background. The locked draw has tE = 10.2964 d, thetaE =
9.8165 mas, signed u0 = -1.8541, piE = 1.8202 and source fraction = 0.7145.
The fitted full-data point model hits piE=3 and source fraction=0.2,
while its fitted tE is about 10 d. The fitted Ellis model takes tE
approximately 130 d. All five conditional point fits hit the inherited
geometric/angle-scale boundary flag; two find a different long event.

- Locked held-out point minus Ellis visit-mean squared-pull sum: +20.8469;
  after deleting the most supportive visit: +10.1967.
- Unblinded oracle: use ONLY the stored exact injected AL displacement
  and fit the five nuisance astrometric linear coefficients using training
  visits. No oracle parameters enter any detector. The held-out oracle point
  minus Ellis sum is -10.8712; after deleting the most supportive visit,
  -11.5196. This demonstrates that a known true point signal can predict the
  held-out AL more accurately than fitted Ellis; it does NOT prove a
  recoverable optimum using the observed data without truth information.
- Separate development-only denser point search: 65,536 Sobol samples
  spanning the same bounds with nonzero parallax, both signs, 40 diverse
  duration-stratified starts plus the existing training-only fit, and
  training-only objective selection. It improves training chi-square for
  three of five folds, but the held-out point gap becomes +31.6856
  (deletion +21.0355). The false flag is NOT removed. More optimization
  alone cannot certify identification; sparse sampling, a variable flux
  background, and nuisance/physical-model degeneracy remain plausible.
- A separate Phase 17 development candidate, conditional abstention when
  all five point fits are boundary-constrained, is specified and frozen in
  `../boundary_development/PROTOCOL.md`. This is intentionally conservative
  and reduces sensitivity. The Phase 16 detector and gate are unchanged.

The figure, fold predictions, regression inputs, parameters, code and
per-visit numeric evidence are preserved. Exact truth is used only in
the oracle diagnostic and annotations, never as a detector comparator.
