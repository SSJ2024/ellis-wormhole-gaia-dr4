# Testing the weak-field Ellis wormhole lens with Gaia DR4 epoch photometry and astrometry

@subtitle A staged benchmark, injection-recovery study, and restricted anomaly search

@byline Ellis Wormhole Project • Scientific working manuscript v0.1 • 26 December 2026

@status PRELIMINARY RESEARCH — NOT PEER REVIEWED. NO WORMHOLE DETECTION OR POPULATION CONSTRAINT. Authorship and affiliations require author approval before journal submission.

## Abstract

**Context.** The weak-field, massless Ellis wormhole predicts a microlensing magnification profile with shallow demagnification troughs and an astrometric centroid displacement different from that of an ordinary positive-mass lens. Gaia Data Release 4 (DR4) provides epoch photometry and along-scan (AL) astrometry with which these templates can be confronted.

**Aims.** We construct and stress-test a joint template detector, quantify its conditional recovery on observational cadences, identify ordinary confounds, and evaluate a restricted real-sky pilot without interpreting a template preference as a discovery.

**Methods.** Nine staged experiments used publicly archived Gaia measurements, a profiled least-squares joint flux and AL fit, a finite-source injection model, paired ordinary and Ellis events on real stellar cadences, progressively richer non-lensing competitors, and prospectively locked selection and scoring rules. Quality masks, whole-visit deletion, conventional variability comparisons and held-out AL prediction were evaluated separately from the initial reference detector. Reused sources and post-hoc diagnostics are identified explicitly.

**Results.** Nine published ordinary-lens events favored the ordinary model. For Izanamisia, the independently fitted crossing time was 108.35 d and the angular scale was 4.627 mas, compared with published values of 107.6 d and 4.68 mas; the ordinary model had a 125.94-point joint chi-square advantage. In the physical-injection benchmark, 21/120 Ellis and 0/120 matched ordinary events passed the original three-stage rule; 14/30 Ellis placements in the 10⁵–10⁶ km throat-radius stratum passed. Widening the detector and adding an orbital competitor recovered 22/60 Ellis and flagged 0/120 non-Ellis cases in a later locked transfer stress test. On the Phase 9 fresh injection cohort (210 total cases), a photometry-conditioned AL prediction tier recovered 8/60 Ellis versus 3/60 with the Phase 8 strict tier, with the same single contaminated-visit flag among 150 non-Ellis cases. Post-hoc removal of the largest predictive-gain visit rejected that artefact and preserved all eight recovered Ellis simulations; this observation has not been independently validated. The original nominal 360-control cohort remains incomplete (178 selected, 169 scored). Across separate enriched discovery cohorts, 60 unclassified targets were scored; no credible candidate emerged after vetting.

**Conclusions.** The joint analysis is feasible but current sensitivity, confound rejection and sample representativeness are insufficient for an all-sky discovery or a physical abundance limit. The next priority is an independently locked validation of predictive influence, followed by a source-specific selection function and a calibrated, staged real-sky survey.

@keywords Gravitational microlensing • exotic compact objects • Gaia DR4 • epoch astrometry • time-domain astronomy • injection recovery

## 1. Introduction

The Ellis drainhole is a horizonless theoretical spacetime with a throat connecting two asymptotic regions [1]. We consider only the symmetric, massless Ellis weak-field lens, not generic wormholes, exotic negative-mass lenses, rotating wormholes, or proof of traversability. Abe [2] calculated the characteristic weak-deflection light curve, while Toki et al. [3] derived the displaced unresolved image centroid. Finite source size can partially fill the demagnification troughs [4]. Thus a physically informative test should require coherence between flux, centroid motion, event geometry and ordinary alternatives.

Gaia has opened a new practical measurement regime. Its fourth release publishes individual astrometric measurements, photometric time series and a catalogue of microlensing candidates [5–8]. A conventional dark compact object can produce a strong joint lensing signal; the recent Gaia microlensing analysis identifies Izanamisia as a black hole [9]. The previously published Ellis signatures are not a discovery of this project. Our contribution is a transparent experimental pipeline for confronting this particular alternative with Gaia epoch measurements, and documenting where it fails.

A photometric deviation by itself is not decisive. An eclipsing system, extinction event, unresolved variable blend, photocentre orbit, a poorly calibrated CCD measurement or a visit-level systematic may fit part of the Ellis template. Moreover, Gaia samples irregularly and measures primarily one projected astrometric coordinate at each epoch. A claimed lens must survive conventional explanations, quality sensitivity and cross-visit prediction, not simply yield a large improvement over one ordinary template.

We organize the work as development (Phases 1–3), physical reach and calibration (Phases 4–5), limited prospective searches and expanded alternatives (Phases 6–7), and quality-aware evidence tiers (Phases 8–9). A result obtained on a previously inspected source is explicitly designated retrospective. A synthetic event added to an observed source is not a new observed lens. We preserve all nine checkpoints to make these distinctions auditable.

## 2. Physical and statistical framework

### 2.1 Weak-field lens models

Let θE denote the angular Einstein scale, u the dimensionless angular source-lens separation, and a the Ellis throat radius. Under the small-angle, thin-lens weak-field approximation, the ordinary point-mass lens magnification is

@equation Aₚ(u) = (u² + 2) / [u √(u² + 4)] ;     δθₚ = θE u⃗ / (u² + 2).     (1)

The massless Ellis weak-field deflection varies as the inverse square of impact parameter (instead of inverse first power for a point mass). In Einstein units the positive and negative image radii r and s satisfy

@equation r³ − ur² − 1 = 0 ;     s³ + us² − 1 = 0 ;     r, s > 0.     (2)

The two absolute image magnifications are μ₊ = r/[u(1+2/r³)] and μ₋ = s/[u(1+2/s³)]. The total brightness is Aₑ = μ₊ + μ₋. The centroid displacement along the lens-source direction, relative to the unlensed position, is

@equation δθₑ/θE = (μ₊r − μ₋s)/(μ₊ + μ₋) − u.     (3)

Our vectorized Newton solver was compared with an independent bracketed solver at 500 separations. The minimum point-source magnification was 0.957797 at u = 1.67087 (4.2203% dimming). Its small transverse centroid differences reproduce the results of Toki et al. [3]. In an illustrative rectilinear trajectory at impact u₀ = 0.5, with tE = 107.6 d, the minima appear at ±171.55 d relative to closest approach. Figure 1 is a theoretical illustration, not an observed Gaia event.

![Figure 1. Predicted ordinary and Ellis point-source lensing. The shallow below-baseline Ellis troughs and different centroid trajectory are computed for matched geometries. The absolute two-dimensional separation is not the Gaia AL measurement after refitting.](../04_results/Ellis_Theory.png)

### 2.2 Geometry and observable model

The rectilinear trajectory is parametrized by closest approach t₀, signed impact u₀, event duration tE and sky orientation φ. Projected annual relative parallax adds a time-varying displacement proportional to πE using the contemporaneous Gaia parallax factors. The baseline astrometric model contains two components of location, two proper-motion components and source parallax. If ψᵢ is the Gaia scan angle, the east/north lens displacement contributes δE sin ψᵢ + δN cos ψᵢ. No unmeasured across-scan positions are imputed as observations.

The flux model for unresolved, co-centred constant blending is Fᵢ = F₀[1 + fₛ(Aᵢ − 1)], with source fraction fₛ in (0,1]. For the simple shared-baseline blend approximation, lens centroid displacement is diluted by fₛA/[1 − fₛ + fₛA]. A differently moving or offset blend need not follow that relation. Uniform stellar discs are integrated in lens-centred polar coordinates using positive magnification and flux-weighted image positions. The finite-disc radius is ρ = θ★/θE. Limb darkening, chromatic structure and strong-field throat-image corrections are not included.

In Galactic Euclidean geometry, for source distance DS, lens distance DL, and relative transverse velocity v⊥ [2,3],

@equation θE³ = (π/4) a² (DS − DL)/(DL² DS) ;     tE = DL θE/v⊥.     (4)

The relative parallax πrel = AU(1/DL − 1/DS), and πE = πrel/θE. Distances, stellar sizes and velocities are not independently measured for most injection configurations. A fit in angular units therefore does not independently establish a physical throat radius.

### 2.3 Joint objective, scan, and evidence gates

For flux and AL observations with adopted diagonal uncertainties, the model objective is

@equation χ²(H) = Σᵢ [(Fᵢ − F̂ᵢ,H)/σFi]² + Σⱼ [(ALⱼ − ÂLⱼ,H)/σALj]².     (5)

The reference null H₀ is constant flux and five-parameter source astrometry. Both positive-mass point lens Hₚ and Ellis Hₑ use the same event freedom in each detector version. The ordinary-minus-Ellis improvement Δₚ = χ²(Hₚ) − χ²(Hₑ), and null-minus-Ellis improvement Δ₀ = χ²(H₀) − χ²(Hₑ), are positive when Ellis fits better. These nonnested model comparisons, searched over many event windows and parameter bounds, are not chi-square-distribution significances. We report score gaps and diagnostic counts, not calibrated p-values.

The nonlinear optimizer scans times, durations and impact parameters in both signs, refines diverse starts, and profiles linear baseline parameters. Original bounds were tE = 10–500 d, |u₀| = 0.02–3, θE = 0–20 mas and πE = 0–1. The expanded detector uses 5–1000 d, θE up to 40 mas, πE up to 3 and source fraction 0.2–1 for both hypotheses; the original parameter space is nested in the expanded one.

| Tier | Required evidence | Role |
| --- | --- | --- |
| Initial | Δₚ ≥ 15 and Δ₀ ≥ 25 | Exploratory flag only |
| Robust | Repeat both gaps after deletion/refit of most supportive transit | Reduce single-transit influence |
| Original final | Best single, paired or periodic dip competitor minus Ellis ≥ 15 | Non-lensing flux challenge |
| Expanded reference | Equal blend freedom and wider bounds; original three gates plus shared-period flux/AL orbit gap ≥ 15 | Secondary reference, not discovery |
| Phase 8 quality | Reference plus separate channel, absolute-fit, spline, AGIS-subset and whole-visit tests | Conservative evidence label |
| Phase 8 predictive | Quality plus both-channel train/test visit splits; held-out AL null gain ≥ 9 and ordinary gap ≥ 0 | Strict predictive label |
| Phase 9 predictive | Reference-based joint-supported tier; all G, held-out AL; null gain ≥ 9 and ordinary gap ≥ −9 | Complementary ranking, not replacement |

@tablecaption Table 1. Detector definitions. Every threshold is a project heuristic, frozen for the relevant prospective test. "AGIS" is Gaia's astrometric global iterative solution; its use flag is not an astrophysical truth label.

## 3. Observations and experimental design

### 3.1 Epoch products and quality

The source identifiers, catalogue queries, raw Gaia epoch G photometry and AL measurements are archived with retrieval manifests and hashes. IDs are exact decimal strings, never rounded floating-point identifiers. The astrometric timestamp in nanoseconds from J2010.0 TCB is converted to days. The provided barycentric light-time correction aligns astrometric epochs with the photometric epoch for lensing. Native time is retained for proper motion. At the benchmark, matched G and AL times agreed within 3.71 seconds. Local-plane astrometry and the projected scan direction follow Gaia DR4 documentation [10].

Quality processing removes Sky Mapper and unacceptable flags, uses an AGIS-mask baseline to identify only extreme raw AL outliers (five adopted sigmas), and inverse-variance aggregates AF CCDs per transit. The main lens fit does not initially require inclusion in AGIS, since real unusual astrometry may have been rejected by a conventional pipeline. The initial adopted floors are 0.5% in relative flux and 0.15 mas in AL. Preliminary stable-star MAD scalings stayed at unity. These are not calibrated correlated-noise models; uncertainty at injected high magnification and Gaia's inclusion decisions are held fixed.

The Phase 3–9 original-control plan sought 360 labelled sources over six 2-degree fields, usually 30 stable-labelled, 15 eclipsing and 15 otherwise variable per field; the query uses G 15–19, RUWE <1.4, at least 45 catalogue matched transits, both epoch flags and ascending random_index. Some early eclipsing cells provided only 14 sources. The scored sample requires at least 25 matched usable transits. A returned complete ranked prefix can reproduce TOP-N exactly; absent cells, failed product retrieval and fit attrition are recorded separately. Labels are proxies, not known non-wormhole truth. The enriched local pilot and unclassified variable cohorts are kept separate from the original controls.

### 3.2 Injection design and statistical interpretation

Injections add model-specific finite-source or point-source flux and centroid perturbations to actual stable-labelled stellar cadences and observed residuals. Each ordinary/Ellis pair shares geometry, underlying source and noise, preserving scan direction and irregular sampling. Later phases inject at selected CCD times before aggregation, leaving measured flags, masks and uncertainties unchanged. This does not emulate the complete Gaia processing response to a genuinely lensed star.

Development uses previously observed stars, so events on the same star share residuals. Fresh physical draws on new injection cadences are distinguished from genuinely newly selected real controls. We count all draws including those outside fitter bounds, and use paired source-cluster bootstrap intervals in selected phases to describe uncertainty conditional on those stars and priors. None of these counts is a random all-sky population estimate.

## 4. Development and known-lens evidence (Phases 1–3)

### 4.1 Phase 1: benchmark against Izanamisia

The first benchmark used GaiaDR4-ULENS-0826 (source 4511290951726598656), selected as a published ordinary dark lens [9]. Of 99 photometric and 101 astrometric transits, 95 G and matched AL transits entered the principal fit, representing 839 AF astrometric CCDs. A separate 830-CCD AGIS-only ordinary astrometric baseline agreed closely with catalogue proper motion and parallax. The negative fitted source parallax is a noisy estimate, not a physical distance. The benchmark lens fit used a source-parallax prior interval of 0.01–1 mas and 48 optimizer starts per hypothesis.

| Quantity | Published ordinary lens | Independent ordinary | Independent Ellis |
| --- | --- | --- | --- |
| tE (days) | 107.6 ± 2.4 | 108.350 | 243.540 |
| θE (mas) | 4.68 (+0.37/−0.36) | 4.627 | 9.455 |
| πE | 0.106 | 0.1106 | 0.1214 |
| G χ² | — | 71.46 | 173.19 |
| AL χ² | — | 91.69 | 115.89 |
| Joint χ² | — | 163.15 | 289.09 |

@tablecaption Table 2. Fixed known-lens benchmark; 190 matched channel observations and 12 fitted parameters per lens model. Published posterior intervals are from Kaczmarek et al. [9]; our optimization estimates are not posterior intervals.

The two fitted ordinary parameters differ from the published values by +0.70% and −1.14%. The joint ordinary advantage is 125.94 points, primarily photometric (101.74) with additional AL contribution (24.20). Repeating the comparison with formal errors, larger floors, rebuilt CCD photometry and removing the strongest individual transit produces ordinary-model advantages of 180.74, 71.04, 121.41 and 108.05, respectively. These robustness variants support the benchmark, which was centered on a known event and is not a blind search.

![Figure 2. Izanamisia independent joint benchmark. Gaia measurements and separate ordinary/Ellis predictions are shown at sampled epochs. AL residuals are relative to the same fitted baseline. Ordinary lensing dominates the comparison.](../04_results/Izanamisia_Benchmark.png)

### 4.2 Phase 2: controls, paired injections and initial false flags

The development experiment scored nine published microlensing lenses, eight stable-labelled sources and three variable sources (1,403 matched usable transits in total). All nine published lenses preferred ordinary fits; the joint initial rule flagged 1/8 stable and 1/3 variable controls. Two high-score real flags lost their preference after removing one influential transit. This motivated robustness as a separate stage.

For 72 matched placements per lens family over eight stable-star cadences, the joint initial rule recovered 64/72 Ellis and flagged 0/72 ordinary cases. Flux-only recovered 65/72 Ellis and astrometry-only 0/72. The original joint lens fits demonstrate that photometry supplied most sensitivity in this easy injected grid. Deletion/refit retained 56/72 Ellis, while both original real-control flags failed. Noise and geometry are shared within source; these are not independent trials.

![Figure 3. Phase 2 development controls and paired injection recovery. Flags in observed stable and variable controls reveal the limitation of a simple model-gap rule.](../04_results/Development_Control_Results.png)

### 4.3 Phase 3: independent variability challenges

The first prospective control selection yielded 88 catalogue IDs but only 30 paired fits, all from F1: one stable, 14 eclipsing and 15 other variables. The frozen robustness rule retained 8/14 eclipsing and 2/15 other-variable flags. This demonstrated that deletion alone does not remove astrophysical variability. An explicit competing dip model was then developed on synthetic periodic eclipses, isolated dips and paired dips (eight cases each). Robust flags were 4, 2 and 3, respectively. All nine were rejected by the added dip comparator, as were all ten historical robust real flags in retrospective application. The new gate also removed 15 of 56 previously robust true simulations, leaving 41/72 Ellis in the original paired development study.

Blending stress tested eight placements at source fractions 1, 0.5 and 0.25. Unblended-fitter robust recovery was 6/8, 3/8 and 0/8. Locally refined equal-flexibility blend-aware fits at the initial gate yielded 6/8, 5/8 and 0/8. Eclipses and variable blends thus motivate broader conventional models and matched controls rather than a single photometric-signature criterion.

![Figure 4. Phase 3 real-control flags and applied dip-model discrimination. The new veto is development-motivated, retrospective for these 30 sources.](../04_results/Phase3_Control_Validation.png)

## 5. Finite sources, physical reach and calibration (Phases 4–5)

### 5.1 Phase 4: prospective gate transfer

All 58 previously selected but unscored IDs were retrieved and scored: 29 stable controls in F1, 14 eclipsing and 15 otherwise variable in F3. The frozen original final detector returned 0/58; the robust intermediate gate returned 11/58. The 30 earlier controls are not included in this independent test. Across both cohorts, 88 real controls were scored and 21 had robust intermediate flags, all triaged, but retrospective design on the first 30 prevents treating all 88 as independent validation of the final dip gate.

### 5.2 Finite-size effects and observability

The uniform-disc numerical integration was checked against the analytic on-axis ordinary disc, point-source limit, symmetry and increased quadrature. Its maximum relative magnification discrepancy was 1.69 × 10⁻⁶, maximum absolute centroid discrepancy 2.00 × 10⁻⁶ Einstein units. The demagnification amplitude declines from 4.220% for ρ=0 to 1.866% at ρ=2 and 0.787% at ρ=4. This confirms that large projected sources suppress the distinctive signal. In 96 finite-disc injections on eight reused stars, original-final Ellis counts across six ρ values (0, 0.01, 0.1, 0.5, 1, 2; eight each) were 2, 2, 2, 2, 4, 1; ordinary final flags were zero. Nonmonotonic recovery is possible because cadence and imperfect point-template fits, not merely depth, determine score.

![Figure 5. Finite-source lensing calculations and injection recovery. Larger disks reduce photometric gutter depth and change centroid response. The recovered cases in the right panel are simulations, not observed lens events.](../04_results/Phase4_Finite_Source_Physics.png)

At DL=4 kpc, DS=8 kpc and v⊥=100 km s⁻¹, Eq. (4) gives tE ≈ 4.22 d for a=10³ km, 19.59 d for 10⁴ km, 90.92 d for 10⁵ km and 422.0 d for 10⁶ km. The original fitting duration bounds exclude the shortest such scenarios; a small θE also limits measurable AL. For eight observed cadences, 10,000 illustrative placements per star and configuration were assessed for sampling of a peak window and two shoulder windows, each ±0.5tE. At 10³ km and 100 km s⁻¹ none sampled all three windows; at 10⁵ km and 100 km s⁻¹ around 42.22% did. These are geometric cadence diagnostics, not event-detection completeness.

A separate 112-event physical experiment paired seven configurations (eight stars each, two truth families), assumed a 10 solar-radius source, and retained parallax and finite size. Original-final Ellis recovery ranged from 0/8 at short or overly long timescales to 7/8 at 10⁶ km and 100 km s⁻¹; ordinary false flags were 0/56. Flags with out-of-bound true scales do not imply accurate physical parameter recovery.

![Figure 6. Physical reach and cadence-only sampling at assumed distances and velocities. The dashed search-scale boundaries are algorithm limits, not excluded wormhole sizes.](../04_results/Phase4_Physical_Reach.png)

### 5.3 Phase 5: paired population-like stress test

After archive failures yielded no new controls, 120 Ellis and 120 matched ordinary injections were generated over all 30 earlier F1 stable cadence IDs, four radius strata and varying source distance, lens distance fraction, speed, stellar radius, blending and orientation. These benchmark priors are not a Galactic population. The original three-stage detector was unchanged. Of 120 Ellis draws, 54 were outside at least one original fitter scale bound; these remained in the denominator.

| Radius (km) | N Ellis | In bounds | Initial | Robust | Final | Ordinary final / N |
| --- | --- | --- | --- | --- | --- | --- |
| 10³–10⁴ | 30 | 4 | 8 | 1 | 0 | 0/30 |
| 10⁴–10⁵ | 30 | 27 | 14 | 10 | 2 | 0/30 |
| 10⁵–10⁶ | 30 | 27 | 22 | 22 | 14 | 0/30 |
| 10⁶–10⁷ | 30 | 8 | 6 | 5 | 5 | 0/30 |
| All | 120 | 66 | 50 | 38 | 21 | 0/120 |

@tablecaption Table 3. Primary Phase 5 paired physical benchmark. Radii describe the simulated Ellis side; ordinary controls share angular geometry but have no wormhole throat. Final pooled descriptive recovery is 17.5% (source-cluster bootstrap 95% interval 11.7–23.3%).

![Figure 7. Primary physical-injection recovery by simulated throat-radius stratum, generated from the archived Phase 5 summary table. Each bar uses 30 Ellis placements. Counts, not a Galactic completeness function.](figures/Figure_Physical_Recovery.png)

A separate 64-event distance-anchored test used 16 stars with positive inverse-epoch-fit parallax S/N≥5, distances 0.128–2.079 kpc (median 0.740 kpc). This replaces only synthetic source distance, holding other draws fixed; stellar radii, blend and lens properties remained assumed. For the central radius strata 10⁴–10⁵ and 10⁵–10⁶ km, generic- versus anchored-distance final Ellis counts were 1 versus 2 and 7 versus 5 out of 16, respectively. Both sets gave zero matched ordinary flags. Epoch-fit inverse parallaxes are not validated distance posteriors, especially without zero-point and systematics treatment; the eligible subset is nearby and parallax selected.

## 6. Restricted discovery pilot and expanded detector (Phases 6–7)

### 6.1 Phase 6: first restricted blind-target pilot

A prospectively defined 1-degree cone at RA=266.4°, Dec=−29.0° selected 24 stable and 24 variable/possible-variable sources without a best variability class, G 15–18.5, RUWE <1.8, and the two epoch-product flags. Forty-five matched and scored initially; the three missing stable astrometry products were later recovered in Phase 7. The primary original final rule returned 0/45 initially and 0/3 on follow-up. All 24 unknown targets were scored. Nine initial flags fell to two robustness flags and then zero after the dip competitor. Source 4057215193772174464 had a better periodic dip alternative, and 4057141114141832192 had fitted angular scale zero and inadequate margin against the paired-dip alternative.

The expanded detector increased freedom in both lens families and incorporated constant co-centred blending. In 120 development cases (48 Ellis, 48 ordinary, 24 nuisances), original final recovery was 6/48, widened final 11/48. A shared-period sinusoidal flux plus AL projected ellipse (period 5–2000 d) was added following nuisance flags; it removed three widened non-Ellis flags while retaining 11/48 Ellis. This is development performance.

In the subsequent locked transfer stress test on 30 F1 cadences distinct from those development stars (but used in Phase 5), fresh 60 matched physical configurations and 60 nuisance events were scored with all bounds and rules fixed.

| Truth | N | Original final | Original + orbit | Widened dip-gated | Widened + orbit |
| --- | --- | --- | --- | --- | --- |
| Ellis | 60 | 17 | 13 | 24 | 22 |
| Ordinary | 60 | 0 | 0 | 0 | 0 |
| Eccentric orbit | 30 | 0 | 0 | 2 | 0 |
| Harmonic blend | 30 | 1 | 0 | 2 | 0 |

@tablecaption Table 4. Phase 6 locked transfer stress test. Expanded-plus-orbit: 22/60 Ellis, 0/120 non-Ellis, conditional on the injected distributions and reused observational cadences. Both orbital-gated variants were tested on the same cases.

![Figure 8. Phase 6 transfer validation. More parameter freedom improves sensitivity in matched synthetic events but also permits new nuisance flags before the orbital gate.](../04_results/Phase6_Transfer_Validation.png)

### 6.2 Phase 7: prospective multi-region validation

A prospective F2 and F5 search selected 69 of 84 planned sources, 60 of which had complete matched pairs and were scored. This included 36 classified controls and 24 unclassified variables. A selected stable group lacked nine astrometry products; the F2 eclipsing cell failed. Each of the original final detector and widened-plus-orbit detector flagged 3/60, with a four-source union. Classified controls had 2/36 original final and 1/36 widened flags; unknowns had 1/24 original and 2/24 widened flags. These are source-level descriptive rates for enriched sets. No verified independence or representative field weighting justifies a global false-alarm rate.

Post-hoc scrutiny demonstrated why large joint score gaps are insufficient. The SOLARLIKE control 4145257900196643072 had photometric Δₚ=295.34 and AL Δₚ=0.28, despite joint Δₚ=295.62. Unclassified source 2920640948841313024 had all 104.51 points from flux with both lens models fitting zero angular scale. The second unclassified reference flag 4145945777814459264 had photometric Δₚ=151.65 and AL Δₚ=5.69; removing the strongest one-day visit inverted the joint preference to −201.54. All four prospective union flags had better post-hoc non-lensing spline descriptions by descriptive BIC-like scores; these do not prove the physical nature of a source. Nine stable targets were not scored and were not counted as negatives.

| Source (Gaia DR4 ID) | Label | G Δₚ | AL Δₚ | Result of investigation |
| --- | --- | --- | --- | --- |
| 4145257900196643072 | SOLARLIKE | 295.34 | 0.28 | Weak AL support; spline favored |
| 4145491821294935168 | LPV | −61.46 | 83.91 | Original-only flag; quality and spline concerns |
| 2920640948841313024 | Unclassified | 104.51 | 0.00 | Zero angular scale; inadequate absolute fit |
| 4145945777814459264 | Unclassified | 151.65 | 5.69 | Whole-visit influence; spline favored |

@tablecaption Table 5. Prospective Phase 7 union flags. Channel score contributions are from joint fits, not independently optimized channel-only comparisons. No credible Ellis candidate.

### 6.3 Retrospective bridge and quality anomaly

The expanded detector was separately applied to the prior 45 pilot sources and produced one new expanded flag, 4057409184527476096. Its absolute fit χ² was 882.32 for 118 matched channel observations. The most discriminating transit had none of its nine selected CCDs used by Gaia's AGIS and an AL residual −5.689 mas. The next closest transit, 1.776 hours apart and only 0.290° different in scan angle, had residual −0.009 mas. Their observed 5.680 mas discontinuity is inconsistent with the fitted smooth Ellis waveform, which predicts only 0.0072 mas change on the same baseline. An AGIS-only refit gave Δₚ=−0.277; omitting whole strongest visit gave 14.651, below the initial margin. AGIS exclusion is not proof of an artefact, but the joint quality and coherence results undermine a credible lens interpretation.

![Figure 9. Retrospective Phase 7 anomaly 4057409184527476096. The expanded fit's preference is driven by poor-quality AL observations rather than a coherent lens waveform; source-specific diagnostics were applied after the flag.](../04_results/Phase7_Anomaly_4057409184527476096.png)

Requests to independent catalogues (including OGLE, SIMBAD and ASAS-SN via VizieR) were unsuccessful in the checkpoint. A Gaia-neighbour cone yielded nearby resolved sources, not proof of blending. Failed queries cannot establish counterpart absence. External observational confirmation remains outstanding.

## 7. Quality and predictive discrimination (Phases 8–9)

### 7.1 Phase 8: locked quality-aware and held-out tiers

Phase 8 requires an expanded-plus-orbit reference flag, with G and AL improvements against their nulls each ≥9 and AL point-minus-Ellis Δₚ≥5. Require per-channel χ²/n≤2; a rank-penalized conventional null-AL-plus-fixed-knot spline must not be favored. Reaggregate AGIS-used CCDs, repeat fit, channel and absolute gates, delete the most supportive complete visit (successive gaps ≤1 d), and refit; at least 25 matched transits on these subsets. These are quality tests, not independent probability calculations. The strict predictive tier fits alternating chronological visits without either measurement channel from the held-out visits; evaluate AL on the omitted visits using training-only baselines and shapes. Summed AL null-minus-Ellis≥9 and point-minus-Ellis≥0 are required.

Forty-two paired finite-source injections (two radius strata) over 21 previously unused F5 injection cadence IDs, plus 21 single-visit artefacts and 21 aperiodic unresolved variable blends produced 126 cases. Thirty-eight of 42 Ellis placements were within expanded bounds; the mean AGIS CCD retention was 97.6%. The reference flagged 15/42 Ellis and 4/84 non-Ellis. Full channel support retained 8 and 2; the absolute gate retained 7 and 1; whole-visit deletion left 7 and zero; strict prediction retained 4 and zero. All four historical reference real flags failed the quality rule, but those examples motivated the tests. Thirty fresh F3 stable-labelled real sources scored zero at all tiers, offering no incremental specificity estimate because none passed reference.

![Figure 10. Phase 8 gate attrition. The added quality screens remove all four non-Ellis reference flags in this cohort, at substantial cost to Ellis recoveries.](../04_results/Phase8_Gate_Attrition.png)

The four strictly predictive recoveries beat null and ordinary AL predictions; three otherwise quality-screened events did not improve on null AL. Consequently astrometric prediction can strengthen evidence, but a lack of prediction can also reflect poor cadence rather than physical incompatibility.

### 7.2 Phase 9: photometry-conditioned AL validation

The Phase 9 joint-supported variant keeps the reference and Phase 8 quality screens but permits a full/AGIS AL ordinary-minus-Ellis gap ≥−9 rather than ≥5. Both G and AL null gains remain ≥9. The conditional predictive version anchors geometry on all quality-subset G photometry and alternates only AL visits for out-of-fold testing. Each training AL fold requires at least 12 observations, rank five and three visits. The held-out AL null-minus-Ellis gap must be ≥9 and ordinary-minus-Ellis ≥−9. Because all flux data are used, this tests AL prediction conditional on photometry, not fully independent cross-channel identity or a calibrated likelihood ratio.

The retrospective bridge of the Phase 8 simulation flags improved 4/42 to 7/42 without recovering prior non-Ellis or inspected real reference flags. This analysis is not independent. A new prospectively locked injection experiment used all 30 earlier F3 stable-star cadence IDs, never previously used for injections, generating 60 new matched Ellis and ordinary geometry pairs, 30 visit artefacts, 30 aperiodic blends and 30 multivisit confounds (central brightening plus adjacent dips and temporally displaced smooth AL perturbation). No thresholds were adapted to outcomes. Forty-eight of 60 true Ellis placements fell inside expanded bounds. The new cadence set is cleaner than Phase 8: mean AGIS CCD retention 99.62%, median 68 usable AGIS-matched transits, versus 97.59% and median 48. This difference limits quality-generalization claims.

| Simulation truth | N | Original | Reference | P8 quality | P8 predictive | P9 joint | P9 predictive |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Ellis | 60 | 12 | 20 | 4 | 3 | 11 | 8 |
| Ordinary | 60 | 1 | 0 | 0 | 0 | 0 | 0 |
| Single-visit artefact | 30 | 6 | 1 | 1 | 1 | 1 | 1 |
| Aperiodic blend | 30 | 1 | 1 | 0 | 0 | 0 | 0 |
| Multi-visit confound | 30 | 12 | 12 | 0 | 0 | 1 | 0 |
| Non-Ellis aggregate | 150 | 20 | 14 | 1 | 1 | 2 | 1 |

@tablecaption Table 6. Phase 9 fresh paired cohort. All stages refer to the same 210 completed simulated cases. The Phase 9 predictive tier retained all 3 Phase 8 predictive true hits plus 5 additional. Both tiers flagged the same artefact.

![Figure 11. Comparison of quality and predictive tiers on Phase 8 and 9 simulation cohorts. Bars are conditional fractions; annotations are flagged counts. Different cohorts are not pooled. Phase 9 predictive recovery is 8/60 versus 3/60 under Phase 8's method on the same fresh cohort.](figures/Figure_Tier_Comparison.png)

Phase 9 expanded reference recovery was 20/60, Phase 8 predictive 3/60 (5.0%), conditional predictive 8/60 (13.3%). The paired difference is +8.33 percentage points, conditional source-cluster bootstrap 95% interval +1.67 to +15.0 percentage points (10,000 resamples). The 2.67-fold ratio is descriptive, not proof of a general detector improvement: one non-Ellis artefact among 150 flagged both prediction tiers, and the cohort relies on high-quality stable-labelled cadences. Conditional prediction cannot substitute for independent astrometric discrimination between lens geometries.

### 7.3 The predictive false flag

The single false predictive flag (simulated source cadence 723713671687144192) had two injected contaminated transits in visit 21, with an approximately 4.79 mas AL offset and correlated G change. The locked strongest ordinary-versus-Ellis deletion removed a different visit. Across AL prediction folds, null-minus-Ellis total gain was +135.31, combining +522.65 in one fold with −387.34 in the other. The largest single visit contributed +550.33 (81.4% of the sum of positive visit gains). Excluding that contribution without refitting changed total to −415.03.

![Figure 12. Phase 9 false predictive flag. Per-visit and fold contributions show that one artificially corrupted visit dominates a nominally favorable aggregate held-out score. This is a synthetic confound, not a real wormhole candidate.](../04_results/Phase9_False_Flag_Influence.png)

Post-hoc deletion of the top out-of-fold AL gain visit and refitting gave Δₚ=2.156 (<15), despite Δ₀=26.278. It correctly targeted the known corrupt visit in this particular simulation. All eight recovered Ellis simulations retained predictive null gain ≥9 after subtracting their maximum contributor without refitting, and all eight retained the initial 15/25 gates on a full-model refit after maximum-gain visit removal. This motivates a new visit-level coherence rule, but does not establish independent false-positive rejection. The original false flag remains in Table 6.

![Figure 13. Post-hoc predictive visit deletion stress test on the nine conditional predictive flags: eight known Ellis simulations and one injected artefact. The tests retain the eight in this dataset while rejecting the artefact. The procedure must be frozen and tested on fresh cases.](../04_results/Phase9_Visit_Deletion_Stress.png)

### 7.4 Prospective real sky and cumulative acquisition

Phase 9 attempted four further field/class cells. F4 other-variable and unclassified queries terminated before selection; F6 returned all 15 eclipsing controls and 12 unclassified targets under the fixed ranked-prefix queries. All 27 had both products and completed all tiers, with 0 flags. These new classified controls never passed reference, so incremental specificity cannot be estimated from them. The cumulative original cohort reached 178 selected and 169 scored of 360 nominally planned.

| Phase | Added selected original controls | Added scored original controls | Cumulative selected | Cumulative scored |
| --- | --- | --- | --- | --- |
| 3 | 88 | 30 | 88 | 30 |
| 4 | 0 | 58 | 88 | 88 |
| 5 | 0 | 0 | 88 | 88 |
| 6 | 0 | 0 | 88 | 88 |
| 7 | 45 | 36 | 133 | 124 |
| 8 | 30 | 30 | 163 | 154 |
| 9 | 15 | 15 | 178 | 169 |

@tablecaption Table 7. Original nominal 360-control experiment only. Phase 6 restricted pilot, Phase 7 separate retrospective bridge and unclassified targets, and Phase 9 unclassified targets are excluded. Missing observations are not negative results.

![Figure 14. Cumulative acquisition of the original control cohort. Scored 169/360 (46.9% of nominal targets); 9 selected sources lack completed scores and 182 of the nominal target were not selected. Archive failures are kept visible.](figures/Figure_Control_Coverage.png)

The separate unclassified discovery samples contained 24 (Phase 6), 24 (Phase 7) and 12 (Phase 9) distinct scored targets, totalling 60. No credible candidate survives the documented scrutiny; this is a limited enriched sample rather than an all-sky catalogue search. Historical flags are not erased by later vetoes, because detector versions and tests have different independence status.

## 8. Interpretation and limits

The project identifies a useful methodological tension: a photometric signature can distinguish a clean Ellis event from an ordinary point lens, but real variable stars and instrumental noise may create much larger score improvements than the expected shallow troughs. Wider parameters recover cases outside the original search range but increase opportunity to fit spurious structures. Astrometric condition and predictive tests offer more demanding coherence criteria at a substantial sensitivity cost.

It is inappropriate to compare Phase 2 recovery of 64/72, Phase 5 final 21/120, Phase 6 widened+orbit 22/60 and Phase 9 conditional 8/60 as a single trend: the prior geometries, cadences, nuisance distributions, models and stopping rules differ. Only same-cohort, paired comparisons measure algorithmic changes. The Phase 9 gain (+8.33 points) describes a conditional distribution, not a population-wide effect. The post-hoc 8/8 retained events motivate the next experiment, and the one false flag demonstrates an unresolved problem, not zero false alarms.

Gaia AGIS usage is a fitting decision; excluding observations may preferentially remove genuinely lensed events, so quality gates require independent selection-function evaluation. The use of flux as a geometry anchor also conditions astrometric prediction on selection, and shared visit errors and data reduction may correlate the channels. Adopted diagonal error floors, all-window searches and flexible nuisance fits do not yield a universally calibrated test statistic. Simulations retain Gaia selection flags rather than rerunning the mission pipeline. Unknown sources lack independent external light curves or image-level confirmations. Even strong score gaps cannot prove unusual compact-object identity or wormhole topology.

### 8.1 False-alarm scale versus survey size

For N hypothetically independent and identically distributed negative trials with zero flags, the one-sided exact 95% upper per-trial bound is

@equation p₉₅ = 1 − 0.05^(1/N) ≃ 2.996/N.     (6)

For N=58, the hypothetical bound is 5.03%; for 360, 0.829%; for 3,000, 0.0998%. For a million independent zero-failure negatives, the bound remains 0.000300% (roughly three errors per million). This is a planning calculation, not a confidence bound on the actual incomplete, clustered or enriched samples. In our tests, there are also nonzero nuisance flags, so the zero-event formula cannot be applied to the latest synthetic tier. A scalable search requires estimating false-alert rates under representative ordinary populations and managing multiple-source selection and follow-up.

![Figure 15. Hypothetical independent zero-failure sample-size calculation. The curve illustrates why even hundreds of controls do not demonstrate suitable all-sky specificity; it is not estimated from our real control cohort.](figures/Figure_False_Alarm_Planning.png)

### 8.2 What can be claimed now

- The independent software can recover parameters of a known ordinary Gaia lens and numerically reproduce published weak-field Ellis signature properties.
- On the explicitly constructed simulated distributions, the detectors can recover a subset of finite-source Ellis events and reject many ordinary and nuisance cases. Wider parameters and conditional AL prediction improve matched recovery in certain trials.
- Significant-looking joint preferences are not unique evidence of Ellis lensing: eclipse-like variability, weak AL discrimination and individual corrupted visits repeatedly produce flags.
- No real source supports a credible wormhole-candidate claim after scrutiny. The available data and method cannot establish a null result for Gaia as a whole, an excluded throat-size interval or a population-density bound.

## 9. Proposed next research: Phases 10–14

The following is planned work. None of the validation, new observations, candidate detections or constraints described below has been performed. The primary original/reference scores must remain accessible even if new ranking tiers are adopted.

### 9.1 Phase 10 — independent predictive influence validation

Before any new fitting, lock a protocol and hash the new code, source selection and injection priors. Preserve all Phase 9 tiers; add a separate influence-vetted label. Proposed rule (to be frozen before data): require Phase 9 conditional predictive eligibility, signed held-out null-minus-Ellis gain ≥9 after omission of the maximum-gain visit, and initial joint gaps Δₚ≥15 and Δ₀≥25 after a full AGIS-subset refit deleting that visit. Unevaluable folds are counted as such, not negatives. Report the maximum positive visit share and both fold contributions without tuning their cutoffs on validation.

Aim for at least 120 fresh matched physical Ellis/ordinary pairs across 60+ new source cadences, and at least 300 nuisance cases including single- and multi-visit correlated artefacts, nonperiodic and chromatic blends, eclipsing/dust dips, pulsation, Keplerian binary photocentres and conventional microlensing variants. Counterparts should include real stable and classified variable controls, not just synthetic distributions. Sample deliberately across magnitude, crowding, transit count, sky fields, AGIS retention and noise; include poorer cadences rather than conditioning on unusually clean stars. Freeze all placements before scoring; split sources and fields across development and validation so no residual/cadence is reused for tuning, and count independent sources separately from correlated events.

Primary estimands: paired incremental Ellis recall, incremental nuisance rejection, gate attrition, evaluability and source-cluster uncertainty on predeclared strata. Use exact binomial intervals only as conditional descriptions when independence assumptions are plausible. Test whether reference flags rejected by the new tier are genuinely degraded rather than simply weaker. Provisionally require that the new rule meets a prespecified acceptable sensitivity-loss budget (e.g., no more than 10 percentage points relative to Phase 9 predictive, with uncertainty reported) and that nuisance flag counts improve on the same cases; thresholds and operating point must be justified from pilot resources and frozen before execution. If high nuisance rates persist or intervals are uninformative, do not move to a large search. Do not tune on failed holdouts; any revision requires a new labelled validation cohort.

### 9.2 Phase 11 — realistic physical selection function

Extend radius, DL, DS, v⊥, relative parallax, source radius, blending, orientation, impact, event phase and magnitude with justified Galactic priors. Obtain external or Gaia distance/radius estimates with uncertainty (not simple inverse parallaxes for low-S/N sources). Use actual scan geometries; distinguish physical visibility, fitter-bound exclusion, successful fit, gate passage and prediction evaluability. Include finite-source fits where necessary, realistic non-co-centred blend alternatives, astrometric error correlation and Gaia source/CCD selection response. For each stratum report efficiency ε(geometry, survey properties), uncertainty and parameter recovery; interpolate only within adequately sampled regions. Quantify dependence on alternative model and quality assumptions.

### 9.3 Phase 12 — staged real-sky search and alert calibration

Complete the outstanding nominal 360-control cells using their original selection if archives allow, and add new representative control samples separate from enriched difficult-variable strata. Establish prospective sampling, data-quality attrition accounting and a per-source calibrated false-alert budget before expanding. Predeclare a pilot, for instance 1,000–3,000 fresh targets balanced across fields or a physically motivated weighting scheme; this is a design target, not a completed catalogue query. Use batch processing, acquisition logs, checksum verification, reproducible versioning and stage-aware compute limits. Retain all ranked flags and conventional competitor scores. No candidate is an automatic detection; adapt the planned search size to false-alert counts and available follow-up resources, not to promising-looking outcomes.

### 9.4 Phase 13 — independent candidate adjudication

Require coherent G/AL signals across visits, finite-source and blend sensitivity, residual quality, acceptable absolute fit and competing models including binary and orbital microlensing, dust/eclipses, pulsation and instrument/systematic alternatives. Inspect epoch CCDs, scan-angle signatures, neighbours and colour; ask whether realistic errors can account for residuals. Obtain independently sampled optical light curves and astrometry (where available), source-distance and radius estimates, catalogue classification with uncertainty, and repeat observations or image-level corroboration. Correct for multiple selection and report alternative model degeneracies. Report candidate-level evidence separately; a candidate ranking is not evidence of throat topology or traversability.

### 9.5 Phase 14 — inference and scientific reporting

Only after validated source-level selection and astrophysical priors, evaluate expected detected count Λ for a specified lens density model by integrating event rate × survey exposure × selection efficiency over physical and observational variables. For an ideal Poisson zero-detection experiment with known background and exposure, an illustrative 95% upper expected signal count is approximately 2.996; translate to abundance only with the actual efficiency integral, uncertainty, background and coverage explicitly modeled. Incomplete labelled controls and enriched local searches cannot supply this exposure. A useful publishable outcome may be a method/null result and sensitivity map rather than a candidate. Release documented reproducible inputs, protocols, processed tables, scored outputs, figures and methods with stable version identifiers; check novelty, statistical methods and physical assumptions in expert peer review.

## 10. Conclusions

The first nine phases provide a transparent proof of methodology rather than evidence for a wormhole. Rigorous benchmark agreement, finite-source modelling and paired injection tests demonstrate practical potential in some regimes. The prospective real controls and anomalies also demonstrate that astrophysical variability and astrometric quality can mimic a distinctive-looking waveform. In the latest matched experiment, conditional AL prediction recovered 8/60 simulated Ellis events versus 3/60 with strict prediction, but both accepted the same single-visit confound. A promising post-hoc influence test must be prospectively validated. No credible real-sky candidate is established; the data cannot support a population abundance constraint. The next scientific decision hinges on independent Phase 10 validation and a physically justified survey selection function.

## Data availability, code and reproducibility

The project snapshot contains the recorded public Gaia archive responses, split products, derived matched tables, all archived scoring and injection files, input/query/quality manifests, locked protocols and phase-specific analysis code, results and figures. All 5,594 archive entries (including directories) in the Week 9 checkpoint were ZIP integrity tested. Phase 9 verification checked 210 events, 630 injection files, 11 inherited code files, draw/score identity, exact prediction-fold partitions and score reconciliation. Earlier checkpoints are retained separately; their original ZIPs are required for byte-level checks against predecessor code. The manuscript's synthesis figures use archived CSVs and explicitly transcribed control-plan counts, and can be regenerated with 05_manuscript/make_manuscript_figures.py. PDF source and build code accompany this draft.

The computational code is Python; core versions are pinned in 02_code/requirements.txt. To reproduce tables and charts without new archive access, run the phase-specific report scripts and the manuscript figure script from the project directory. Full fit re-runs are expensive and should preserve existing score tables first. Acquisition scripts document historical selections; do not substitute objects for failed cells or mistake a repeat archive response for a fresh prospective cohort.

The project is preliminary and not yet independently reviewed. Authorship, contributor statements, funding and any code license must be confirmed by the project owner before formal submission. No institutional affiliation or funding is inferred. Gaia DR4 source data are open with appropriate credit [10,11].

## Acknowledgements

This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement. Data credit: ESA/Gaia/DPAC.

## References

[1] Ellis, H. G. (1973). Ether flow through a drainhole: A particle model in general relativity. Journal of Mathematical Physics, 14, 104–118. https://doi.org/10.1063/1.1666161

[2] Abe, F. (2010). Gravitational microlensing by the Ellis wormhole. The Astrophysical Journal, 725, 787–793. https://doi.org/10.1088/0004-637X/725/1/787

[3] Toki, Y., Kitamura, T., Asada, H., & Abe, F. (2011). Astrometric image centroid displacements due to gravitational microlensing by the Ellis wormhole. The Astrophysical Journal, 740, 121. https://doi.org/10.1088/0004-637X/740/2/121

[4] Tsukamoto, N., & Gong, Y. (2018). Extended source effect on microlensing light curves by an Ellis wormhole. Physical Review D, 97, 084051. https://doi.org/10.1103/PhysRevD.97.084051

[5] Gaia Collaboration, Prusti, T., et al. (2016). The Gaia mission. Astronomy & Astrophysics, 595, A1. https://doi.org/10.1051/0004-6361/201629272

[6] Gaia Collaboration, Brown, A. G. A., et al. (2026). Gaia Data Release 4: Content and Properties. Preprint, arXiv:2612.06191. https://arxiv.org/abs/2612.06191

[7] Wyrzykowski, Ł., et al. (2026). Gaia Data Release 4: Microlensing events from all over the sky with photometry, astrometry, and lens masses. Preprint, arXiv:2612.04044. https://arxiv.org/abs/2612.04044

[8] Chornay, N., et al. (2026). Gaia Data Release 4: Supervised Classification of Variable Sources. Preprint, arXiv:2612.02893. https://arxiv.org/abs/2612.02893

[9] Kaczmarek, Z., Wyrzykowski, Ł., Wicker, M., Kruszyńska, K., & Rybicki, K. A. (2026). Microlensing black holes from Gaia Data Release 4. Preprint, arXiv:2612.06217, Table 3. https://arxiv.org/abs/2612.06217

[10] ESA/Gaia/DPAC (2026). Gaia DR4 documentation, release 1.0, Chapters 4.5 and 25.3.1, 25.12.1, archive DataLink and data model. https://gea.esac.esa.int/archive/documentation/GDR4/

[11] ESA/Gaia/DPAC (2026). Gaia DR4 credit and citation instructions. https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/

## Appendix A. Audit map for completed phases

| Phase | Frozen or retrospective evidence | Archived report / principal evidence folders |
| --- | --- | --- |
| 1 | Known preselected lens benchmark | Week1_Benchmark_Report; validation root |
| 2 | Development control and paired sample | Week2_Development_Report; development/ |
| 3 | Locked initial holdout; retrospective extra veto | Week3_Confound_Validation_Report; holdout/ |
| 4 | 58 prospective controls; finite and physical development | Week4_Physical_Reach_Report; phase4/ |
| 5 | 240 paired and 64 exploratory distance anchored | Week5_Search_Calibration_Report; phase5/ |
| 6 | 45 initial real pilot; 120 development and 180 locked transfer cases | Week6_Discovery_Pilot_Report; phase6/ |
| 7 | 60 prospective fits; 45 retrospective; 3 pilot follow-up | Week7_Prospective_Transfer_Report; phase7/ |
| 8 | 126 locked new simulation placements; 30 real controls | Week8_Quality_Aware_Detector_Report; phase8/ |
| 9 | 210 locked new simulations; 27 real fits; 9 post-hoc flag diagnostics | Week9_Conditional_Prediction_Report; phase9/ |

@tablecaption Table A1. Report filenames are under 04_results (Markdown extension); evidence folders under 03_validation. The original selection and raw data are under 01_data. The full phase reports, protocols and logs are part of the reproducibility package.

## Appendix B. Reproducibility checklist before external submission

**Checklist:** (1) Confirm authorship, consent, licensing and data credits. (2) Verify checksums, frozen rules, sample partitions and figure denominators. (3) Regenerate charts and preserve documented revisions. (4) Seek specialist review of equations, scan geometry and time conversion. (5) Independently validate nuisance models, uncertainties, finite sources, blending and population priors. (6) Preserve non-evaluable sources, archive failures, historical flags and post-hoc analyses without double-counting. (7) Withhold discovery and abundance claims until warranted.
