# Phase 12 | Disjoint F13–F18 Holdout Validation & Galactic Physical Selection Function

27 December 2026. **Unreviewed scientific validation run — NO wormhole discovery or population abundance exclusion is claimed.**

## 1. Blind Pre-Registration & Provenance
- **Phase 12 lock verified:** `22` modules intact; protocol SHA-256 `9fbf9f67a08f41b9a57d593ce8fed89bc746f30f3a87079a1d87a6711e2ed7ff`.
- **Phase 12b addendum lock verified:** `24` modules intact; addendum SHA-256 `beedf02926b7a555f04a121a1022ab7668b53152c1e4bb8ad5ea96110271f2aa` (frozen prior to querying F13–F18).
- **Disjoint sky cones (2° radius, ≥15.7° from all prior Phases 1–11 cones):** F13 (45°,+20°), F14 (120°,+5°), F15 (145°,+60°), F16 (215°,−15°), F17 (302°,+30°), F18 (350°,−55°), spanning Galactic `|b| = 1.4°` to `57.6°`.
- **Holdout simulations:** `1022/1022` events across `73` new stable cadences (status `complete`). All `1022` compressed NPZ injection arrays SHA-256 verified.
- **Astrophysical priors (Ellis draws):** `distance_gspphot` posterior used for **`100.0%`** of sources (remainder Galactic density sightline prior); `radius_gspphot` for **`100.0%`**, `radius_flame` for **`0.0%`**. Zero bare inverse-parallax distances.
- **Real Gaia DR4 search:** `188/216` selected, `172` complete epoch pairs, `170` ingested, `170` scored.

## 2. Disjoint F13–F18 Holdout Results (By Family)

**Headline:** Ellis P10 → P12 → P12b = **`39 → 36 → 36 / 219`**. Non-Ellis P10 → P12 → P12b = **`1 → 1 → 0 / 803`**.

| truth | planned | N | source_clusters | old_final_flag | wide_after_orbit | predictive_screened | conditional_predictive | influence_screened | p12_screened | p12b_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ellis | 219 | 219 | 73 | 63 | 75 | 29 | 42 | 39 | 36 | 36 |
| point | 219 | 219 | 73 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| visit_artifact | 73 | 73 | 73 | 37 | 19 | 5 | 0 | 0 | 0 | 0 |
| double_visit_artifact | 73 | 73 | 73 | 21 | 14 | 0 | 0 | 0 | 0 | 0 |
| multivisit_confound | 73 | 73 | 73 | 25 | 35 | 0 | 2 | 1 | 1 | 0 |
| scan_correlated | 73 | 73 | 73 | 27 | 27 | 0 | 0 | 0 | 0 | 0 |
| scan_correlated_h3 | 73 | 73 | 73 | 22 | 19 | 0 | 0 | 0 | 0 | 0 |
| eccentric_binary | 73 | 73 | 73 | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| variable_blend_point | 73 | 73 | 73 | 3 | 5 | 0 | 0 | 0 | 0 | 0 |
| eclipse_blend | 73 | 73 | 73 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

![F13-F18 holdout recovery](Phase12_Holdout_Recovery.png)

## 3. Event-Level & Cluster-Level Precision (Descriptive)
| truth | gate | n | flags | rate | event_upper_95 | clusters | flagged_clusters | cluster_any_upper_95 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ellis | predictive_screened | 219 | 29 | 0.1324 | 0.1761 | 73 | 26 | 0.4584 |
| Ellis | conditional_predictive | 219 | 42 | 0.1918 | 0.2409 | 73 | 37 | 0.6083 |
| Ellis | influence_screened | 219 | 39 | 0.1781 | 0.2261 | 73 | 35 | 0.5817 |
| Ellis | p12_screened | 219 | 36 | 0.1644 | 0.2112 | 73 | 32 | 0.5413 |
| Ellis | p12b_screened | 219 | 36 | 0.1644 | 0.2112 | 73 | 32 | 0.5413 |
| Non-Ellis | predictive_screened | 803 | 5 | 0.006227 | 0.01305 | 73 | 5 | 0.1386 |
| Non-Ellis | conditional_predictive | 803 | 2 | 0.002491 | 0.007819 | 73 | 2 | 0.08374 |
| Non-Ellis | influence_screened | 803 | 1 | 0.001245 | 0.005894 | 73 | 1 | 0.06334 |
| Non-Ellis | p12_screened | 803 | 1 | 0.001245 | 0.005894 | 73 | 1 | 0.06334 |
| Non-Ellis | p12b_screened | 803 | 0 | 0 | 0.003724 | 73 | 0 | 0.04021 |

### Paired Source-Cluster Bootstrap (10,000 resamples)
| truth | contrast | N | source_clusters | rate_difference | lo | hi |
| --- | --- | --- | --- | --- | --- | --- |
| Ellis | p12_screened - influence_screened | 219 | 73 | -0.0137 | -0.03196 | 0 |
| Ellis | p12b_screened - influence_screened | 219 | 73 | -0.0137 | -0.03196 | 0 |
| Ellis | p12b_screened - p12_screened | 219 | 73 | 0 | 0 | 0 |
| Non-Ellis | p12_screened - influence_screened | 803 | 73 | 0 | 0 | 0 |
| Non-Ellis | p12b_screened - influence_screened | 803 | 73 | -0.001245 | -0.003736 | 0 |
| Non-Ellis | p12b_screened - p12_screened | 803 | 73 | -0.001245 | -0.003736 | 0 |

## 4. Non-Ellis Conditional Flags in Holdout (`P9` and above)
| source_id | field | trial | truth | influence_screened | p12_screened | p12b_screened | p12_status | p12_lovo_pass | p12_l2vo_pass | p12_scan_pass | p12_smooth_pass | p12b_smooth_pass | lovo_min_delta | l2vo_min_delta | p12_scan_best_bic_minus_ellis | p12_smooth_bic_minus_ellis | p12b_smooth_bic_minus_ellis |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1063070273378746368 | F15 | multivisit_confound_0 | multivisit_confound | True | True | False | evaluated | True | True | True | True | False | 276 | 237.9 | 983.6 | 39.3 | -111.9 |
| 3144108926182973568 | F14 | multivisit_confound_0 | multivisit_confound | False | False | False | not_p10_flag | False | False | False | False | False | — | — | — | — | — |

## 5. Galactic Physical Selection Function (`Ellis` Draws)
Separates physical visibility (≥2 transits ≥3σ), wide fitter-bound inclusion, fit convergence, and gate passage.

![Galactic selection function](Phase12_Selection_Function.png)

### By Throat-Radius Decade (`log10(R / km)`)
| stratum | N | visible | in_bounds | converged | wide_orbit | p9 | p10 | p12 | p12b | eps_p12 | eps_p12b | eps_p12b_given_inbounds | p12_uneval_of_p10 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 4.0 | 73 | 39 | 73 | 73 | 14 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 5.0 | 73 | 58 | 61 | 72 | 44 | 26 | 24 | 22 | 22 | 0.3014 | 0.3014 | 0.2951 | 0 |
| 6.0 | 73 | 72 | 22 | 73 | 17 | 14 | 14 | 14 | 14 | 0.1918 | 0.1918 | 0.5455 | 0 |

### By Galactic Latitude `|b|`
| stratum | N | visible | in_bounds | converged | wide_orbit | p9 | p10 | p12 | p12b | eps_p12 | eps_p12b | eps_p12b_given_inbounds | p12_uneval_of_p10 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| /b/<15° (plane) | 48 | 40 | 40 | 48 | 17 | 5 | 4 | 4 | 4 | 0.08333 | 0.08333 | 0.1 | 0 |
| 15°<=/b/<35° | 48 | 39 | 34 | 48 | 16 | 11 | 11 | 11 | 11 | 0.2292 | 0.2292 | 0.2647 | 0 |
| /b/>=35° (halo) | 123 | 90 | 82 | 122 | 42 | 26 | 24 | 21 | 21 | 0.1707 | 0.1707 | 0.2073 | 0 |

### By Gaia G Magnitude
| stratum | N | visible | in_bounds | converged | wide_orbit | p9 | p10 | p12 | p12b | eps_p12 | eps_p12b | eps_p12b_given_inbounds | p12_uneval_of_p10 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| G 15–16.5 | 42 | 32 | 27 | 42 | 17 | 11 | 11 | 10 | 10 | 0.2381 | 0.2381 | 0.3333 | 0 |
| G 16.5–18 | 75 | 64 | 55 | 75 | 31 | 19 | 17 | 17 | 17 | 0.2267 | 0.2267 | 0.2364 | 0 |
| G 18–19 | 102 | 73 | 74 | 101 | 27 | 12 | 11 | 9 | 9 | 0.08824 | 0.08824 | 0.1081 | 0 |

### By Impact Parameter `|u0|`
| stratum | N | visible | in_bounds | converged | wide_orbit | p9 | p10 | p12 | p12b | eps_p12 | eps_p12b | eps_p12b_given_inbounds | p12_uneval_of_p10 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| /u0/<=0.5 | 47 | 46 | 33 | 46 | 29 | 19 | 18 | 16 | 16 | 0.3404 | 0.3404 | 0.3939 | 0 |
| 0.5</u0/<=1.0 | 53 | 46 | 36 | 53 | 22 | 10 | 10 | 10 | 10 | 0.1887 | 0.1887 | 0.2222 | 0 |
| 1.0</u0/<=2.0 | 119 | 77 | 87 | 119 | 24 | 13 | 11 | 10 | 10 | 0.08403 | 0.08403 | 0.1034 | 0 |

### By AGIS CCD Fraction
| stratum | N | visible | in_bounds | converged | wide_orbit | p9 | p10 | p12 | p12b | eps_p12 | eps_p12b | eps_p12b_given_inbounds | p12_uneval_of_p10 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AGIS <0.98 | 123 | 93 | 83 | 122 | 35 | 19 | 18 | 16 | 16 | 0.1301 | 0.1301 | 0.1566 | 0 |
| AGIS >=0.98 | 96 | 76 | 73 | 96 | 40 | 23 | 21 | 20 | 20 | 0.2083 | 0.2083 | 0.2329 | 0 |

## 6. Prospective Real Gaia DR4 Search (`F13–F18`)
| field | group | requested | selected | pairs | ingested | scored | old_final_flag | wide_after_orbit | conditional_predictive | influence_screened | p12_screened | p12b_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| F13 | stable | 16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| F13 | unclassified | 12 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| F13 | classified | 8 | 8 | 8 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 |
| F14 | stable | 16 | 16 | 16 | 16 | 16 | 0 | 0 | 0 | 0 | 0 | 0 |
| F14 | unclassified | 12 | 12 | 10 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 |
| F14 | classified | 8 | 8 | 6 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| F15 | stable | 16 | 16 | 15 | 15 | 15 | 0 | 0 | 0 | 0 | 0 | 0 |
| F15 | unclassified | 12 | 12 | 12 | 12 | 12 | 1 | 0 | 0 | 0 | 0 | 0 |
| F15 | classified | 8 | 8 | 6 | 6 | 6 | 0 | 1 | 0 | 0 | 0 | 0 |
| F16 | stable | 16 | 16 | 11 | 11 | 11 | 0 | 0 | 0 | 0 | 0 | 0 |
| F16 | unclassified | 12 | 12 | 12 | 12 | 12 | 0 | 0 | 0 | 0 | 0 | 0 |
| F16 | classified | 8 | 8 | 8 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 |
| F17 | stable | 16 | 16 | 16 | 16 | 16 | 0 | 0 | 0 | 0 | 0 | 0 |
| F17 | unclassified | 12 | 12 | 12 | 12 | 12 | 0 | 0 | 0 | 0 | 0 | 0 |
| F17 | classified | 8 | 8 | 7 | 7 | 7 | 0 | 0 | 0 | 0 | 0 | 0 |
| F18 | stable | 16 | 16 | 15 | 15 | 15 | 2 | 0 | 0 | 0 | 0 | 0 |
| F18 | unclassified | 12 | 12 | 10 | 10 | 10 | 0 | 0 | 0 | 0 | 0 | 0 |
| F18 | classified | 8 | 8 | 8 | 8 | 8 | 1 | 0 | 0 | 0 | 0 | 0 |

### Flagged Real Sources (Tier ≥ 1)
| source_id | field | group | phot_g_mean_mag | ruwe | wide_delta | wide_ellis_chi2 | wide_ellis_tE | wide_ellis_thetaE | wide_ellis_at_bound | wide_refit_delta | orbit_chi2 | old_final_flag | wide_after_orbit | predictive_screened | conditional_predictive | influence_screened | p12_screened | p12b_screened |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1038717400789223168 | F15 | unclassified | 16.71 | 1.391 | 42.12 | 345.2 | 5 | 40 | True | 25.26 | 282.7 | True | False | False | False | False | False | False |
| 1038971903371430784 | F15 | classified | 16.23 | 1.014 | 1326 | 3461 | 119.9 | 0 | False | 1247 | 3805 | False | True | False | False | False | False | False |
| 6496371823155372416 | F18 | stable | 16.13 | 1.067 | -21.1 | 387.1 | 6.896 | 40 | True | — | 840.2 | True | False | False | False | False | False | False |
| 6499803811263938304 | F18 | classified | 15.14 | 0.9965 | 17.28 | 205 | 5 | 40 | True | 0.8705 | 290.9 | True | False | False | False | False | False | False |
| 6501299623817624960 | F18 | stable | 18.72 | 0.9894 | 5.126 | 482.8 | 6.31 | 40 | True | — | 487.6 | True | False | False | False | False | False | False |

## 7. Interpretation & Next Steps
- Unscored or missing epoch pairs never count as negative classifications.
- Even zero surviving false flags among finite non-Ellis holdout trials only bound independent Bernoulli risk via `1 − 0.05^(1/N)` (`2,995` independent trials needed for `<0.1%` at 95% confidence).
- Any real anomaly reaching P12/P12b requires independent multi-band photometry, external astrometry/spectroscopy, and binary/orbital-lens modelling before any astrophysical claim.
