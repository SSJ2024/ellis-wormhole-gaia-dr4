# Phase 36 — Physical sensitivity on archived Gaia DR4 + ZTF DR observations

**Interpretation status: `INTERPRETATION_ALLOWED`.** This is a simulation on 40 selected archived schedules; it does not change the Phase 35B real-sky result.

## Preserved real-sky result and provenance

- Phase 35B remains at **0/474** flags in the fresh completed cohort and **0/3,022** in the primary same-20-field population. The one previously reported errored real-sky job remains recorded and was not replaced.
- Phase 36 uses only the six archived batch artifacts from run [53136371237](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/53136371237), plus its final summary artifact. No new survey data were queried.
- The selected 40-star key SHA-256 is `8611c87d933d67bb4de211cb53f349697f260b38c8d3c9b90cd5d3fc8f2ca056`; selection was two hash-ranked completed stars per each of 20 fields.
- The unchanged-production parity fixture was **PASS**. Scores were locked before hidden truth was joined.
- Completed: **280/280 trials**, **6062/6062 jobs evaluated**, with **0 job errors**.

## Controlled physical scale

The test uses a hypothetical source distance of 2 kpc, lens distance of 1 kpc, and relative transverse speed of 50 km/s. From the weak-field Ellis relation in [Abe (2010), Eq. 7](https://arxiv.org/abs/1009.6084), `R_E^3 = (π/4) a² D_L (D_S−D_L)/D_S`; then `θ_E=R_E/D_L`, `t_E=R_E/v`, and `π_E=π_rel/θ_E`. These settings define controlled scenarios, not measured distances or a population prior.

| Throat radius | θE (mas) | tE (days) | πE |
|---:|---:|---:|---:|
| 10,000 km | 0.71265 | 24.679 | 0.70160 |
| 100,000 km | 3.30784 | 114.548 | 0.15116 |
| 1,000,000 km | 15.35364 | 531.683 | 0.03257 |

## Recovery and matched ordinary-lens controls

A complete Ellis trial is recovered when any passing frozen-v5 fit has `|fitted t0 − true t0| ≤ 0.5 true tE`. The secondary fixed ±60-day rule gave the same trial labels in this run. Any passing ordinary point-lens job is counted as a false flag. Intervals resample the 20 whole fields (10,000 draws); collapsed intervals are marked in the output tables.

| Throat radius | Impact stratum | Ellis recovery | 95% field-cluster CI | Ordinary point flags | 95% field-cluster CI |
|---:|---|---:|---:|---:|---:|
| 10,000 km | low_u0_0p10_0p35 | 1/20 (5.0%) | [0.0%, 15.0%] | 0/20 (0.0%) | [0.0%, 0.0%] |
| 10,000 km | high_u0_1p15_1p85 | 0/20 (0.0%) | [0.0%, 0.0%] | 0/20 (0.0%) | [0.0%, 0.0%] |
| 10,000 km | all | 1/40 (2.5%) | [0.0%, 7.5%] | 0/40 (0.0%) | [0.0%, 0.0%] |
| 100,000 km | low_u0_0p10_0p35 | 20/20 (100.0%) | [100.0%, 100.0%] | 0/20 (0.0%) | [0.0%, 0.0%] |
| 100,000 km | high_u0_1p15_1p85 | 15/20 (75.0%) | [55.0%, 90.0%] | 0/20 (0.0%) | [0.0%, 0.0%] |
| 100,000 km | all | 35/40 (87.5%) | [77.5%, 95.0%] | 0/40 (0.0%) | [0.0%, 0.0%] |
| 1,000,000 km | low_u0_0p10_0p35 | 15/20 (75.0%) | [55.0%, 90.0%] | 0/20 (0.0%) | [0.0%, 0.0%] |
| 1,000,000 km | high_u0_1p15_1p85 | 1/20 (5.0%) | [0.0%, 15.0%] | 0/20 (0.0%) | [0.0%, 0.0%] |
| 1,000,000 km | all | 16/40 (40.0%) | [27.5%, 50.0%] | 0/40 (0.0%) | [0.0%, 0.0%] |

The Phase 35A-distribution positive reference recovered **39/40 (97.5%)**. The plot is [paired_recovery.svg](paired_recovery.svg).

The review bundle includes aggregate rejection counts, radius/impact summaries, paired contrasts, and the figure. Source-keyed trial/job rows and individual truth/injection rows are omitted from the PR; the blind inputs, hidden truth, preparation audit, and ten score-shard artifacts listed in `RUN_ARTIFACTS.json` can reproduce those detailed outputs before their retention expiry.

## Paired contrasts and missed-trial diagnostics

Recovery is **non-monotonic across the three coupled physical scales**. In the paired whole-field bootstrap, 100,000 km exceeded 10,000 km by **85.0 percentage points** `[75.0, 95.0]`, while 1,000,000 km was **47.5 points lower** than 100,000 km `[-65.0, -32.5]`. The 1,000,000 km case was **37.5 points higher** than 10,000 km `[22.5, 50.0]`. These comparisons change `θE`, `tE`, and `πE` together; they do not isolate one parameter.

The 10,000 km regime recovered only **1/40**. Among its missed trials, the most common source-level dominant stages were `failed_cv_null` (14 total across impact strata), `failed_lovo` (6), `failed_joint_epoch_evidence` (9), and `failed_wing_coverage` (5). At 1,000,000 km, recovery split sharply by impact: **15/20** low-`u0` versus **1/20** high-`u0`; all five low-`u0` misses were dominated by `failed_wing_coverage`. **14/19** high-`u0` misses were dominated by `failed_joint_epoch_evidence`, with the other five dominated by `failed_point_trend_equal`. The 100,000 km high-`u0` misses were led by `failed_point_trend_equal` (3/5) and `failed_joint_point` (2/5). These are job/trial diagnostics under the frozen gates, not evidence to relax a veto.

Across the matched ordinary point-lens controls there were **0/120 flags** (0/40 at each radius). This is encouraging separation in this pilot, but 40 controls per scale cannot establish a rare false-flag rate.

## Reduction note

All ten GitHub Actions score shards completed successfully. The Action reducer initially stopped before downloading truth because a pandas boolean in its blind score summary could not be serialized to JSON. The ten preserved shard artifacts were then reduced without rescoring: the blind score lock was created and verified at **6,062/6,062 evaluated, 0 errors, 0 missing, 0 duplicate keys**, before the separately locked truth was opened. A second reduction-only issue in the paired table (duplicate `control_flag` columns after a merge) was fixed and covered by a regression test. Final tables use the same locked scores and truth; neither incident changed an injection, candidate score, threshold, or recovery rule. The original action result and its failed reducer step remain visible in the run history.

## Phase 35B dependence sensitivity

This separate null-result calculation keeps the preregistered Kish design-effect method and adds the requested beta-binomial model as a supplementary sensitivity analysis. The zero-flag data do not estimate the within-field correlation `ρ`.

| Assumed ρ | P35B fresh 474 | Primary P33+P35B 3,022 |
|---:|---:|---:|
| 0.000 | 0.6% | 0.1% |
| 0.001 | 0.6% | 0.1% |
| 0.005 | 0.7% | 0.1% |
| 0.010 | 0.7% | 0.2% |

The full Kish sensitivity grid is in `kish_dependence.csv`; the beta-binomial scenarios are in `beta_binomial_dependence.csv`. Neither calculation is a physical wormhole abundance limit.

## Interpretation and limits

**Gate result:** `INTERPRETATION_ALLOWED`. A failed or incomplete control, lock, parity, or positive-reference gate blocks interpretation; the diagnostic record remains available without any detector change.

- The positive reference uses the Phase 35A `t0`, `u0`, `φ`, and `πE` draw distributions and is a sensitivity check, not a newly searched star.
- The physical trials use shared `t0`, trajectory angle, sign, and impact parameter across each matched radius/control pair; the same exact archived job grid is scored for every trial.
- Formal errors remain fixed at their archived values. Peak photon-noise inflation, saturation/nonlinearity, finite-source effects, altered blending, and upstream catalogue selection are not modeled.
- `t0` and `u0` are trajectory parameters. With parallax, they need not be the observed peak or closest angular separation.
- Forty stars are a pilot, with 20 stars in each impact stratum. A nonzero recovery rate does not imply broad survey sensitivity, and a miss does not exclude a physical scenario.
- No physical abundance or survey-readiness claim is made.

## One recommended next action

Test a schedule with materially different time coverage using the frozen detector and independently held-out archived fields.

Phase 33, Phase 35B, Detector v5, and all older evidence remain unchanged. This PR is not merged, tagged, or released; no later phase is authorized by this result.
