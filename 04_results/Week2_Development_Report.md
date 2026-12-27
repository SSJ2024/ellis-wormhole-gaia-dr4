# Ellis wormhole | Development control and injection checkpoint

**26 December 2026 — exploratory only.** This extends the first session’s known-lens benchmark, not a candidate search or evidence for a wormhole.

## Archive selection and ingestion

The predefined enquiry attempted nine published microlensing events (including Izanamisia), 12 catalogue NON_VARIABLE controls (2 brighter and 2 fainter per field), and three VARIABLE controls. The field cones were near Izanamisia (281.488°, 16.967°), Galactic-bulge region (267.5°, −30.0°), anticentre region (90°, 20°) with 0.6° radius. Each query applied G magnitude bounds, RUWE < 1.4, at least 45 astrometric matched transits, both epoch product flags, and ordered by random_index. Actual catalogue selection and source IDs are in the CSVs. Missing archive responses or quality failures remain recorded and are not silently substituted.

| Class | Retrieved catalogue sample | Successfully fitted sources |
| --- | --- | --- |
| published_lens | 9 | 9 |
| stable | 8 | 8 |
| variable | 3 | 3 |

The matched data use the Week 1 AF-CCD flags, AGIS five-parameter baseline for conservative extreme outlier clipping, barycentric time correction for lensing, and the native astrometry epoch for proper motion. A minimum 25 matched usable transits is required. Unmodified CSVs and hashes are archived.

1403 matched usable transits across 20 sources. All 40 final per-source epoch products are included; download and retry manifests record earlier transient failures.

## Noise settings and search

Provisional floors: 0.5% flux, 0.15 mas AL. The median normalized robust scatter of the stable stars was used to multiply uncertainty by max(1, median MAD), yielding flux ×1.000 and AL ×1.000. This is a development-only scaling and not an independently calibrated correlated-noise model.

All models share an all-window time scan, durations 10–500 d, |u0| 0.02–3, thetaE 0–20 mas and relative parallax amplitude 0–1. Rectilinear templates span times, durations and impact parameters. The best diverse grid starts in both impact signs are refined with annual parallax using the exact contemporaneous projected Gaia parallax factors. Linear five-parameter baseline, source flux and angular scale are profiled; the astrometric baseline parallax is unconstrained (allowing noisy negative estimates). In contrast, Week 1 used a physical source parallax interval. Both hypotheses are unblended point-source models. No source truth is supplied to the fitter, but the development set is not blind holdout. Full multi-modal coverage is not guaranteed, especially astrometry-only.

An exploratory **Ellis flag** requires Δχ² = χ²(point) − χ²(Ellis) ≥ 15 AND χ²(null) − χ²(Ellis) ≥ 25. These arbitrary provisional values were set before scoring; not calibrated significance or a discovery threshold.

## Published microlensing benchmarks

| Lens | Published tE (d) | Fit tE (d) | Published θE (mas) | Fit θE (mas) | Joint Δχ² |
| --- | --- | --- | --- | --- | --- |
| Acherysia | 105.40 | 106.13 | 1.62 | 1.88 | -37.94 |
| Velysia | 116.96 | 119.30 | 1.57 | 1.59 | -146.46 |
| Izanamisia | 107.60 | 108.35 | 4.68 | 4.63 | -125.94 |
| Asphodelysia | 162.40 | 165.31 | 3.23 | 3.23 | -129.15 |
| Nyxia | 126.50 | 124.18 | 0.91 | 1.03 | -114.20 |
| Anubysia | 86.39 | 83.17 | 3.00 | 2.91 | -365.90 |
| Balorysia | 66.00 | 67.05 | 6.05 | 6.22 | -77.72 |
| Erebysia | 135.10 | 133.77 | 2.89 | 2.90 | -378.38 |
| Arawnisia | 78.30 | 77.84 | 1.09 | 1.07 | -539.25 |

Joint fit: 9/9 favor ordinary lenses by sign of Δχ²; 0 exceed the provisional Ellis flag. Published lens identifications are model-based controls, not confirmed wormhole-free physical truth; only Izanamisia is specifically the published secure isolated black hole. Reference values are from Kaczmarek et al. Table 3.

## Matched injections into real observations

For every accepted catalogue NON_VARIABLE source, each of 9 randomized placements draws timescale (30,100,300 d), angular scale (0.5,2,5 mas), and impact parameter (0.25,0.75,1.3) in rotating combinations, random trajectory orientation, sign and parallax (0.01–0.15), plus a uniform peak time over the observed time interval. A simulated ordinary and Ellis signal use *the same geometry and the same original observed flux and along-scan positions*. This adds model signal to observed measurements, retaining actual residuals and cadence; there is no resampling or removal of real noise. Errors are held fixed, including at high magnification (an approximation). Each mode independently fits both hypotheses. Injections on the same star are correlated, so counts below are descriptive, not independent trials.

| Truth/control class | Fit mode | Ellis flags / cases | Flag rate |
| --- | --- | --- | --- |
| published_lens | Photometry | 0/9 | 0.0% |
| published_lens | Astrometry | 1/9 | 11.1% |
| published_lens | Joint | 0/9 | 0.0% |
| stable | Photometry | 1/8 | 12.5% |
| stable | Astrometry | 0/8 | 0.0% |
| stable | Joint | 1/8 | 12.5% |
| variable | Photometry | 0/3 | 0.0% |
| variable | Astrometry | 0/3 | 0.0% |
| variable | Joint | 1/3 | 33.3% |
| point | Photometry | 0/72 | 0.0% |
| point | Astrometry | 0/72 | 0.0% |
| point | Joint | 0/72 | 0.0% |
| ellis | Photometry | 65/72 | 90.3% |
| ellis | Astrometry | 0/72 | 0.0% |
| ellis | Joint | 64/72 | 88.9% |

![Results](Development_Control_Results.png)

## Investigating the real control flags

The two joint flags are not established astrophysical signals. In each case only the post-peak model dip was sampled, and a single transit accounted for most of the model preference. Remove the transit with largest summed G+AL contribution to Δχ² and rerun the full-window fits. This is an exploratory rule motivated by these observed cases, not a prespecified validation criterion.

| Gaia source ID | Class | Initial Δχ² | Top-transit contribution | Refit Δχ² | Refit null improvement | Refit flag |
| --- | --- | --- | --- | --- | --- | --- |
| 3423029217687252608 | variable | 37.52 | 29.50 | 8.59 | 13.59 | False |
| 3422786019459020160 | stable | 30.56 | 28.80 | -0.69 | 16.16 | False |

![Control diagnostics](Flagged_Control_Diagnostics.png)

The same deletion-and-refit exercise on the 64 originally flagged joint Ellis injections retains 56/64 of those flags, i.e. 56/72 (77.8%) of all Ellis injections. Previously unflagged injections remain unflagged by the proposed two-stage rule. Both real control flags fail the diagnostic, but there is no independent validation of this robustness criterion.

## Recovery across the simulated grid

| Variable | Value | Recovered | Total |
| --- | --- | --- | --- |
| duration | 30 | 20 | 24 |
| duration | 100 | 23 | 24 |
| duration | 300 | 21 | 24 |
| theta | 0.5 | 21 | 24 |
| theta | 2.0 | 20 | 24 |
| theta | 5.0 | 23 | 24 |
| impact | 0.25 | 20 | 24 |
| impact | 0.75 | 24 | 24 |
| impact | 1.3 | 20 | 24 |
| both_dips_sampled | False | 16 | 19 |
| both_dips_sampled | True | 48 | 53 |

Photometry alone recovers slightly more injections than the joint fit in this pilot; astrometry alone recovers none at the chosen thresholds. Its addition has not yet demonstrated improved sensitivity or specificity.

## Limits and decision

This remains a small, development-only sample. Catalogue NON_VARIABLE does not certify a source as intrinsically constant and VARIABLE sources are not a complete dust, eclipsing, binary, or blending control set. Sources were selected from only three fields and two ADQL queries initially failed. Rates are not survey prevalence or population bounds. Sparse time sampling can miss both dimming troughs; differing best-fit durations, parallax and blending can mimic or obscure the signature. No independent held-out threshold calibration, repeated random seeds, finite-source/blended injections, or trials-factor correction beyond per-source full-window search have been completed. No candidate scanning or discovery claims are authorized by these results.

Next: enlarge control and injection sets across independent fields; add blend and finite-source models; freeze selection and decision rules; then evaluate a field-held-out validation set (at least ~299 independent no-flag null sources to bound a zero observed false-flag rate at ≤1% with a one-sided 95% exact bound). Keep observed ordinary microlensing events as challenging negatives. Report uncertainty stratified by cadence, brightness, duration and angular scale.

## References and data credit

Kaczmarek et al., 2026, *Microlensing black holes from Gaia Data Release 4*, Table 3: https://arxiv.org/html/2612.06217v1. Abe 2010: https://arxiv.org/abs/1009.6084. Toki et al. 2011: https://arxiv.org/abs/1107.5374. Gaia DR4 archive documentation: https://gea.esac.esa.int/archive/documentation/GDR4/. Data from ESA Gaia mission (https://www.cosmos.esa.int/gaia), processed by DPAC (https://www.cosmos.esa.int/web/gaia/dpac/consortium); DPAC funding provided by national institutions participating in the Gaia Multilateral Agreement.
