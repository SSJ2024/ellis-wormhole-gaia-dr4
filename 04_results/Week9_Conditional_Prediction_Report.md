# Phase 9 | Photometry-conditioned astrometric prediction and prospective search

26 December 2026. Locked experiment: 03_validation/phase9/PROTOCOL.md. Prior detector and Phase8 tiers unchanged. New tiers are complementary research rankings, not significance tests or an adopted discovery rule.

## Executive findings

Retrospective Phase8 transfer increased predictive recovery from 4/42 to 7/42, with no previous nuisance/reference real flag passing. Fresh paired injection test on 30 previously unused F3 injection cadences: 210 cases (60 Ellis, 60 ordinary, and 90 nuisance). Phase8 predictive recovered 3/60; Phase9 recovered 8/60, retaining all three prior hits and adding five. Both predictive methods flagged the same single-visit artefact (1/150 non-Ellis). The new joint tier also flagged a multi-visit confound. This is evidence of a sensitivity improvement within the test distribution, not enough to claim specificity or replace prior tiers.

## 1. Method and validation design

Keep expanded+orbit, original, and Phase8 thresholds exactly as frozen. The complementary joint-supported tier retains every Phase8 screen except requiring AL point-minus-Ellis >= -9 instead of >=5 on full and AGIS subset. G and AL improvement vs their nulls each >=9; joint classification already requires reference criteria. This accepts positional evidence of lensing when it does not separately discriminate lens geometry; large AL contradiction still disallowed. All absolute, conventional spline, CCD quality and whole-visit deletion checks retained. New conditional predictive tier fits all quality-subset G photometry and only alternating AL visits, using unchanged wide optimizer with an unequal-channel adapter. It predicts withheld AL from training-only astrometric baseline and lens shape: held-out null–Ellis >=9 and point–Ellis >=-9. Not independent of photometry, not proof of astrophysical identity; geometry and G selection can correlate with AL systematics. Phase8 predicts AL from fits excluding both channels per test visit, and requires positive point–Ellis gap.

## 2. Retrospective bridge (not independent)

| truth | reference | quality_screened | predictive_screened | joint_supported | conditional_predictive |
| --- | --- | --- | --- | --- | --- |
| aperiodic_blend | 2 | 0 | 0 | 0 | 0 |
| ellis | 15 | 7 | 4 | 11 | 7 |
| real_flag | 4 | 0 | 0 | 0 | 0 |
| visit_artifact | 2 | 0 | 0 | 0 | 0 |

Full Phase8 simulation denominators 42 Ellis + 84 non-Ellis; only the 19 reference hits are replayed because both tiers are nested. All four previously inspected real reference flags fail. No threshold tuned after the prospective test.

## 3. Fresh paired simulations

60 matched physical configurations over 30 Phase8 F3 stable-star cadences never used for injections previously, random fresh physical draws. Include all configurations (48/60 inside wide bounds). Finite-source CCD-aware AL and G signals preserve actual noise, times, scan angles and recorded masks. Simulated distances/stellar sizes/blends are illustrative assumptions, not measured source properties. The additional multi-visit nuisance has Gaussian central brightening and adjacent dips plus a smooth, fixed-direction astrometric bump offset in time, not a lens centroid model. Other nuisances as Phase8. No Gaia processing rerun; AGIS inclusion may change for genuine events.

| truth | N | Original | Reference | P8 quality | P8 predictive | P9 joint | P9 predictive |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Ellis lens | 60 | 12 | 20 | 4 | 3 | 11 | 8 |
| Ordinary lens | 60 | 1 | 0 | 0 | 0 | 0 | 0 |
| Visit artefact | 30 | 6 | 1 | 1 | 1 | 1 | 1 |
| Variable blend | 30 | 1 | 1 | 0 | 0 | 0 | 0 |
| Multi-visit confound | 30 | 12 | 12 | 0 | 0 | 1 | 0 |

| radius | N | Original | Reference | P8 quality | P8 predictive | P9 joint | P9 predictive |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 10^5–10^6 km | 30 | 9 | 14 | 2 | 1 | 7 | 5 |
| 10^6–10^7 km | 30 | 3 | 6 | 2 | 2 | 4 | 3 |

![Recovery comparison](Phase9_Recovery_Comparison.png)

F3 quality subset median 68 matched transits (range 59–79); mean selected CCD AGIS retention 99.62%, compared to 97.59% on Phase8 F5 cadences. This is a different and cleaner/higher-coverage sample, not a transfer to heavily rejected CCDs. Independent simulation cadences, not a representative real population. Source-cluster bootstrap (10,000 draws; paired conditional uncertainty):

| method | rate | lo | hi |
| --- | --- | --- | --- |
| old_final_flag | 0.2 | 0.1 | 0.3 |
| wide_after_orbit | 0.3333 | 0.2167 | 0.45 |
| quality_screened | 0.06667 | 0 | 0.15 |
| predictive_screened | 0.05 | 0 | 0.1333 |
| joint_supported | 0.1833 | 0.08333 | 0.2833 |
| conditional_predictive | 0.1333 | 0.05 | 0.2333 |
| conditional_predictive_minus_predictive_screened | 0.08333 | 0.01667 | 0.15 |

## 4. The false predictive flag and why it matters

Injected single-visit artefact on 723713671687144192, original visit 21, passed both locked predictive tiers. Two corrupted transits had an injected AL offset of about 4.79 mas with correlated G change. The locked maximum ordinary–Ellis deletion removed a different visit. Conditional prediction total AL null–Ellis gain +135.31, of which one visit contributed +550.33 (largest positive visit contribution 81.4% of sum of positive visit gains). Other fold gain -387.34 despite positive fold0 +522.65. Excluding that visit without refit changes total to -415.03. Algorithmic deletion of max predictive-gain visit is the oracle corrupted visit here; refit delta drops to 2.156 vs required 15, improvement vs null 26.278. No locked classification changed. Zero false claims are unwarranted.

![False flag influence](Phase9_False_Flag_Influence.png)

Post-hoc sensitivity: all 8 recovered Ellis cases have held-out gain >=9 even after subtracting the maximum contributor without refit; full model refit after removing that visit preserves the initial 15/25 gaps for 8/8. This motivates, but does not validate, a separate visit-level predictive influence check. It needs a new independent test before use. Both genuine and nuisance cases remain in historical score counts.

![Visit deletion stress](Phase9_Visit_Deletion_Stress.png)

## 5. Prospective Gaia observations

Two F4 catalogue cells (15 other-variable controls, 12 unclassified) terminated ABORTED. F6 returned 15 eclipsing controls and 12 unclassified sources under fixed ranked-prefix queries (exact complete TOP-N). All source IDs distinct from every earlier selection. No replacements.

| group | selected | photometry | astrometry | scored | Original | Reference | P8 quality | P8 predictive | P9 joint | P9 predictive |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| eclipsing | 15 | 15 | 15 | 15 | 0 | 0 | 0 | 0 | 0 | 0 |
| unclassified | 12 | 12 | 12 | 12 | 0 | 0 | 0 | 0 | 0 | 0 |

![Prospective search](Phase9_Prospective_Search.png)

Original control target now 178 selected; 169 scored of 360 planned. All new controls classified eclipsing; label not a proven astrophysical truth. Unclassified sample is enriched and not a blind sky census. 16 actual DataLink requests, 14 successful, 54 verified split products. Missing products and cells not negatives. The two nested new tiers can only affect reference flags.

## 6. Real flagged sources

No source passed either complete original or expanded+orbit reference rule. No candidate is supported by the locked tiers. No external counterpart investigation needed for a final flag in this checkpoint.

## 7. Reproducibility and decision

Compared 11 inherited code files byte-for-byte to Week8 ZIP. Deterministic draw/CCD injection reconstruction, 630 injected CSVs SHA256, nested gates and held-out prediction checks (exact row/fold partitions and chi-square reconciliation). Verified catalogue and product receipts. All-null class column was normalized for CSV replay without changing calculations.

Use Phase9 conditional prediction as an additional prioritization label, not a discovery decision and not sole detector. The 2.67x recovery vs old predictive on fresh tests comes with the same 1/150 false flag, not adequate survey specificity. Phase10 should predeclare a predictive-influence rule, test independent artefact/variable populations, add new classified-variable controls, and continue targeted candidate searches. No credible Ellis-wormhole detection or population abundance claim.

Data provenance: ESA Gaia DR4 epoch photometry and astrometry via public DataLink, Gaia DPAC. Archive query and acquisition manifests and all raw products retained. ESA Gaia mission: https://www.cosmos.esa.int/gaia ; DPAC https://www.cosmos.esa.int/web/gaia/dpac/consortium.
