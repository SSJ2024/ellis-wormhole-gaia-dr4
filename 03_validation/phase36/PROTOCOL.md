# Phase 36 — Archived physical sensitivity and ordinary-lens controls

**Status:** preregistered, authorized for one bounded GitHub Actions run. This protocol does not authorize a real-sky search, detector changes, or any later phase.

## Question

For three controlled Ellis throat-radius scenarios, which injections into actual archived Gaia DR4 and ZTF DR background schedules are recovered by the unchanged Detector v5, and which are missed? Do matched ordinary point lenses with the same angular scale, duration, parallax and trajectory trigger the detector?

The experiment estimates sensitivity on a hash-selected 40-star subset of the 474 fully completed Phase 35B schedules. It does not change the Phase 35B real-sky null result, and injections are not additional searched stars.

## Frozen historical baseline and archive provenance

- Phase 35B source run: [53136371237](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/53136371237).
- Preserve the fresh result at **0/474** completed stars. The cumulative primary same-20-field result remains **0/3,022**. The one pre-existing errored Phase 35B job is documented and not replaced.
- Use the six batch artifacts and final-results artifact from that run only. Artifact IDs, names, observed GitHub ZIP digests and expiry are recorded in `preparation_audit/archive_audit.json`. Every unpacked Stage A, Stage B, raw receipt, and final output manifest entry must pass SHA-256 verification before selection or injection.
- Keep the old 6,869 historical exclusions, all prior seals, PRs #31–#33 and Phase 35B artifacts unchanged. Do not query a sky service or substitute a source.
- Use the original Phase 35 production injection functions, production preparation path and `phase30_detector.py` Detector v5. Freeze the existing configuration and `Δχ²_min = 25`; retain all existing windows and vetoes.

The supplementary dependence analysis is separate from the physical injections. It retains the preregistered Kish design-effect approximation and adds the requested beta-binomial scenarios using the actual 20 field counts from the Phase 35B final artifact. Under assumed within-field correlation `ρ`, use `k=1/ρ−1` and solve

`Σ_fields [log B(pk, (1−p)k+n_field) − log B(pk,(1−p)k)] = log(0.05)`.

At `ρ=0`, use `1−0.05^(1/N)`. The supplied independent reference values are checked by unit tests. Since all observed field outcomes are zero, these data cannot estimate `ρ`; the beta-binomial values are assumptions, not fitted dependence estimates. Neither bound is a physical abundance limit.

## Cohort selection and locked job grid

Use only Phase 35B sources whose complete locked job set has status `evaluated`. Preserve source identifiers as text.

Within each field, rank eligible sources by ascending SHA-256 hex of ASCII `ellis-p36-geometry-v1:{field}:{gaia_source_id}`. Select the first two. Concatenate fields alphabetically, preserving rank order, and hash ASCII rows `field,gaia_source_id\n` with a final LF and no header. Expected cohort-key SHA-256:

`8611c87d933d67bb4de211cb53f349697f260b38c8d3c9b90cd5d3fc8f2ca056`

The cohort must contain exactly 40 unique stars, 20 fields, 92 full-band jobs, and 774 window-band jobs (866 base jobs). Every source and job is cross-checked against the locked Phase 35B artifacts before proceeding. Any mismatch stops preparation.

## Frozen physical trial design

For each selected star, draw one event reference epoch `t0 ~ Uniform(3050,3500)` TCB days, one trajectory angle `φ ~ Uniform(0,2π)`, and one fair sign. Within each field, use one seeded permutation to assign one source to `|u0| ~ Uniform(0.10,0.35)` and the other to `|u0| ~ Uniform(1.15,1.85)`. These values, seeds and assignments are saved in the hidden truth. Reuse the same star-level geometry across the three physical radii and their matched ordinary-lens controls. Use the project's barycentric trajectory convention. With parallax, `t0` and `u0` need not equal the observed photometric peak and closest angular separation.

Use the hypothetical geometry `D_S=2 kpc`, `D_L=1 kpc`, and relative lens-plane transverse speed `v=50 km/s`. These are controlled values, not measurements or a Galactic population prior. From the weak-field Ellis relation in [Abe (2010), Eq. 7](https://arxiv.org/abs/1009.6084),

`R_E³ = (π/4) a² D_L (D_S−D_L)/D_S`, `θ_E=R_E/D_L`, `t_E=R_E/v`, and `π_E=π_rel/θ_E`.

| Throat radius `a` | `θ_E` | `t_E` | `π_E` |
|---:|---:|---:|---:|
| 10,000 km | 0.71265 mas | 24.679 d | 0.70160 |
| 100,000 km | 3.30784 mas | 114.548 d | 0.15116 |
| 1,000,000 km | 15.35364 mas | 531.683 d | 0.03257 |

For every star, score six physical trials: one Ellis signal and one ordinary point lens at each radius, both injected into separate working copies of the same archived raw Gaia AL, Gaia G and ZTF observations. Matched controls use identical `θ_E`, `t_E`, `π_E`, `t0`, `u0`, `φ` and sign. Add one Phase 35A positive-reference trial per star, using the original bright-late benchmark distributions for `t0`, `u0`, `φ`, `π_E`, `θ_E=4 mas`, `t_E=120 d`, and `f_ground=1`.

Totals: **280 source trials** (240 physical plus 40 positive reference) and **6,062 scoring jobs** on the unchanged per-source job grid. Also run only the offline parity and unit fixtures. Freeze all random draws and separate blind inputs from truth before scoring. Scorers receive opaque trial IDs and never receive truth-derived seeds, labels, or fit bounds. The blind input lock must be recorded before scoring; the score lock must be written and verified before the reducer downloads or joins hidden truth.

The pre-score software manifest includes every Phase 36 implementation/test/workflow file, the reused frozen detector and preparation/scoring modules, pinned dependencies, detector configuration, request, and protocol. The key implementation/configuration SHA-256 values committed with this protocol are:

| File | SHA-256 |
|---|---|
| `02_code/phase36_physics.py` | `014b4a8688bfbb17543db07d3e340cd39f21124b125ed896ad63ffdaafe0866f` |
| `02_code/phase36_prepare.py` | `41867baf0820b109d2d14cea38e41fbba1832e742255c723ac51a786de9424ea` |
| `02_code/phase36_score.py` | `9f12e600bb5c718213e685e1469df516228ee546c64448862376887ea68caa81` |
| `02_code/phase36_analyze.py` | `f115a084993687900a0123ba56e1d431500e56c731639014c9593e107d6348b0` |
| `02_code/phase30_detector.py` (Detector v5) | `1146d1bc90b064e03044db7f39d4d3fad9687798a1dd282f20ef088615ea41eb` |
| `02_code/phase35_prepare.py` | `994e1f8a2668f60198cff4b20dfa39707a1c2c8d4dd7b795d6dba1690adff0ea` |
| `02_code/phase35_score.py` | `69bc43eb36befb82a8383328c3516d65958fbfc3b62ca382667e44b125fc4173` |
| `03_validation/phase22/phase22_config.json` | `90231b478a5c6ce97ff9aa8f0d8c28627b9c1276605e42f08fcc70f303546ce9` |
| `02_code/requirements.txt` | `d0066322d3ef6a963dfc3d2534ab36e16274c51b251f0aa9d5e6e4cdfab4504c` |

## Execution and compute budget

Run one bounded GitHub Actions experiment. The workflow downloads only the named run-53136371237 archived artifacts, checks their hashes, prepares and locks the paired injections, runs ten two-field shards (up to ten shards concurrently; four worker processes per shard), checkpoints each result by immutable job key, then locks scores before unblinding. It has no manual dispatch, self-dispatch, retry loop, or follow-on phase trigger. An idempotent request ID is consumed once.

Phase 35A scored 2,520 jobs in about 31.57 minutes end to end and used 27,135.2 CPU seconds. Linear scaling to 6,062 jobs forecasts about **18.1 CPU-hours** and **76 minutes** at the same ten-shard concurrency. Allow 125 minutes per shard for runner variance. If a shard errors, preserve all completed job records; never rerun completed keys as a replacement experiment. An incomplete run is reported as incomplete and blocks interpretation.

## Scoring and decision rules

- The unchanged production detector and job grid define candidate flags. No threshold, code path, error model, veto, or fit range may change.
- A complete Ellis trial is recovered if any passing fit has `|fitted t0 − true t0| ≤ 0.5 × true tE`. Report all absolute timing errors and a secondary fixed ±60-day recovery rate. A passing fit outside the primary timing tolerance is unmatched, not recovered.
- Any passing job in an ordinary point-lens trial is a control flag. Report control flags separately by radius and impact stratum.
- Report per-radius and per-impact recoveries, raw counts, 95% whole-field bootstrap intervals (10,000 resamples), paired Ellis-minus-control and Ellis-minus-positive-reference differences, completion/error/missing counts, unmatched flags and dominant rejection stages. Mark collapsed intervals. Treat the 20-star impact strata as pilot estimates.
- Interpretation is held if any input, score or truth lock fails; production parity fails; any trial/job is incomplete; any ordinary point-lens trial flags; or the positive reference recovers fewer than 32/40. Preserve every diagnostic case without retuning.
- If gates pass, report only tested regimes and observed recovery on these selected archived schedules. Do not extrapolate to a Galactic density, claim a physical exclusion, or declare survey readiness.

## Known limits

The injection pipeline preserves actual archived noise and flags and runs before production CCD clipping, transit pairing, calibration and filtering. Formal uncertainties remain fixed. Peak photon-noise inflation and its effect on error bars, saturation/nonlinearity, blending changes, finite-source effects, and upstream isolation/catalogue selection are not modeled. The three fixed geometry rows are not a population model. A 120-day search window does not guarantee recovery of the 532-day case. The sample is a 40-star pilot from the northern Gaia+ZTF cohort.

## Deliverables and scope boundary

Return one PR containing this protocol, code, tests, SHA-256 input/software/score/truth/output manifests, source-level trial outcomes, ordinary-lens controls, dependence tables, paired figure, and a short interpretation with exactly one recommended next action. Keep raw archived astronomical measurements out of the PR. Preserve the real-sky null result and old seals. Do not merge, tag, release, start another phase, or reopen any completed experiment without separate authorization.
