# Phase 37 — Paired archived time-coverage sensitivity

**Execution status: `COMPLETE`.** This is a simulation on 40 selected archived schedules from four fields; it does not alter Phase 31’s real-sky result or Phase 35B’s null result.

## Experiment

Phase 37 used only the checksum-verified Phase 30 receipt archives already in the repository. It injected the same physically consistent signal scales into separate working copies of each source’s archived Gaia DR4 AL/G and ASAS-SN V3 measurements. Each source was tested at early, middle, and late TCB peak epochs, so the comparisons are paired on the same field, star, and background. The ordinary point-lens controls matched each Ellis trial in the physical parameters. Detector v5, its configuration, filtering, error calibration, and decision thresholds were unchanged.

The primary outcome is a recovered Ellis trial if any passing full-band fit has `|fitted_t0 − true_t0| ≤ 0.5 tE`. Phase 31 window rows were not rescored. That keeps the run small and makes this a sensitivity test of the archived full-curve path.

## Ellis recovery

| Throat scale | Epoch | Recovered | Rate | 95% four-field cluster bootstrap |
|---:|:---|---:|---:|:---:|
| 10,000 km | early | 0/40 | 0.0% | [0.0%, 0.0%]
| 10,000 km | middle | 0/40 | 0.0% | [0.0%, 0.0%]
| 10,000 km | late | 0/40 | 0.0% | [0.0%, 0.0%]
| 100,000 km | early | 17/40 | 42.5% | [27.5%, 55.0%]
| 100,000 km | middle | 20/40 | 50.0% | [30.0%, 65.0%]
| 100,000 km | late | 16/40 | 40.0% | [10.0%, 70.0%]
| 1,000,000 km | early | 4/40 | 10.0% | [0.0%, 20.0%]
| 1,000,000 km | middle | 6/40 | 15.0% | [0.0%, 30.0%]
| 1,000,000 km | late | 11/40 | 27.5% | [0.0%, 55.0%]

The three throat-radius settings change `θE`, `tE`, and `πE` together under the stated 2 kpc source, 1 kpc lens, and 50 km/s transverse-speed geometry. Their recovery differences cannot be attributed to one parameter alone. Confidence intervals resample four whole fields and are coarse with only four clusters.

The secondary fixed ±60-day recovery rule is also recorded in `recovery_by_radius_epoch.csv`; half-`tE` matching is the preregistered primary outcome.

The Phase 35A-like positive-reference controls recovered as follows:

| Epoch | Recovered | Rate | 95% four-field cluster bootstrap |
|:---|---:|---:|:---:|
| early | 33/40 | 82.5% | [60.0%, 97.5%] |
| middle | 30/40 | 75.0% | [55.0%, 95.0%] |
| late | 24/40 | 60.0% | [30.0%, 90.0%] |

## Paired epoch contrasts

| Scenario | Contrast | Earlier | Later | Paired difference | 95% field-cluster CI | Nominal paired p | Holm p for early→late scale tests |
|:---|:---|---:|---:|---:|:---:|---:|---:|
| a10000_ellis | middle_minus_early | 0.0% | 0.0% | +0.0% | [+0.0%, +0.0%] | 1.0000 |  |
| a10000_ellis | late_minus_early | 0.0% | 0.0% | +0.0% | [+0.0%, +0.0%] | 1.0000 | 1.0000 |
| a10000_ellis | late_minus_middle | 0.0% | 0.0% | +0.0% | [+0.0%, +0.0%] | 1.0000 |  |
| a100000_ellis | middle_minus_early | 42.5% | 50.0% | +7.5% | [-17.5%, +25.0%] | 0.5488 |  |
| a100000_ellis | late_minus_early | 42.5% | 40.0% | -2.5% | [-30.0%, +27.5%] | 1.0000 | 1.0000 |
| a100000_ellis | late_minus_middle | 50.0% | 40.0% | -10.0% | [-32.5%, +12.5%] | 0.3438 |  |
| a1000000_ellis | middle_minus_early | 10.0% | 15.0% | +5.0% | [+0.0%, +15.0%] | 0.5000 |  |
| a1000000_ellis | late_minus_early | 10.0% | 27.5% | +17.5% | [+0.0%, +35.0%] | 0.0156 | 0.0469 |
| a1000000_ellis | late_minus_middle | 15.0% | 27.5% | +12.5% | [+0.0%, +30.0%] | 0.1250 |  |
| positive_reference | middle_minus_early | 82.5% | 75.0% | -7.5% | [-27.5%, +10.0%] | 0.5078 |  |
| positive_reference | late_minus_early | 82.5% | 60.0% | -22.5% | [-60.0%, +0.0%] | 0.0490 |  |
| positive_reference | late_minus_middle | 75.0% | 60.0% | -15.0% | [-32.5%, -2.5%] | 0.1460 |  |

The exact paired McNemar p-values assume independent sources and are shown as nominal sensitivity checks; they do not correct for within-field dependence. The field-cluster bootstrap is the primary uncertainty summary. A four-field pilot cannot estimate field correlation reliably.

## Scientific interpretation

The experiment finds a strong scale effect and substantial field dependence, but it does not establish a general early-to-late recovery improvement. At 10,000 km, no trial was recovered in any epoch (0/40 each); at 100,000 km, recovery was 17/40 early, 20/40 middle, and 16/40 late. The pooled primary late-minus-early contrast averaged over the three radii is +5.0 percentage points, with a four-field cluster-bootstrap interval of −8.3 to +19.2 points.

At 1,000,000 km, recovery rose from 4/40 early to 11/40 late. Its paired late-minus-early estimate was +17.5 points, and the nominal source-independent McNemar p-value remained 0.0469 after Holm adjustment across the three radius comparisons. The field-cluster interval was 0 to +35 points, however, and every late recovery came from the two `m14` fields (6/10 in `G010m14`, 5/10 in `G350m14`); both `p14` fields had 0/10. Treat this as a scale-specific, field-concentrated signal for follow-up, not evidence of a mission-wide time trend.

The 4 mas, 120 day positive reference recovered less often late (24/40) than early (33/40). That decline was concentrated in `G350p14` (9/10 early, 1/10 late), while the other fields were unchanged or nearly unchanged. This gives a concrete reason the four-field bootstrap is primary: repeated trials within a field do not supply independent sky schedules.

Matched ordinary point-lens controls produced 0/360 trial flags. After collapsing the nine repeated control trials per source to an any-flag outcome, the assumed-correlation beta-binomial one-sided 95% upper bound ranged from 7.2% at `rho=0` to 10.3% at `rho=0.10`. These are assumption-sensitivity bounds, not an estimated rare false-flag rate; `rho` is not estimated from four fields.

Together, these results show that the frozen detector can recover some physically coupled 100,000 km and 1,000,000 km scenarios on these archived schedules, while smaller 10,000 km cases escaped in this cohort. Recovery varied by field and epoch, so this pilot does not justify generalizing those rates to other fields or claiming a physical abundance limit.

## Ordinary point-lens controls

| Matched scale | Epoch | False flags | Rate | 95% field-cluster interval |
|:---|:---|---:|---:|:---:|
| a10000_ordinary_point | early | 0/40 | 0.0% | [0.0%, 0.0%]
| a10000_ordinary_point | middle | 0/40 | 0.0% | [0.0%, 0.0%]
| a10000_ordinary_point | late | 0/40 | 0.0% | [0.0%, 0.0%]
| a100000_ordinary_point | early | 0/40 | 0.0% | [0.0%, 0.0%]
| a100000_ordinary_point | middle | 0/40 | 0.0% | [0.0%, 0.0%]
| a100000_ordinary_point | late | 0/40 | 0.0% | [0.0%, 0.0%]
| a1000000_ordinary_point | early | 0/40 | 0.0% | [0.0%, 0.0%]
| a1000000_ordinary_point | middle | 0/40 | 0.0% | [0.0%, 0.0%]
| a1000000_ordinary_point | late | 0/40 | 0.0% | [0.0%, 0.0%]

## Evidence boundaries

- Phase 31’s archived real-sky result remains 0/115 stars, 0/180 full-band curves, and 0/718 window bands; Phase 35B remains unchanged. Injections are not newly searched stars.
- No astronomical service was queried. The raw inputs are the pre-existing, checksum-verified Phase 30 archives.
- This tests recovery on 40 selected schedules in four archived fields. It is not a population estimate, survey-readiness result, physical abundance limit, or discovery claim.
- High-radius trials have long `tE` and can span multiple epoch bins; the epoch label is the injected true `t0`, not a claim that the entire light curve falls inside that epoch.
- Only full-band curves were scored. Window-level outcomes are not inferred from this run.

## Reproducibility

- Trials: `840`; score jobs: `1281`; evaluated: `1281`; errors: `0`.
- Cohort-key SHA-256: `9fd17f9e01df43ccd318d1d43abf7fa71fb9b05c88d7bd193cb1b547c40d5265`.
- Blind-input lock SHA-256: `5f38dbd15afba1a74d1694e23ca95d99a171dca912c460973ad0fb959f196ef1`.
- Scores lock SHA-256: `23f29b98e80261ff9769849e355c4e2f75a34805a7d352c09cb7050094bb4a1a`.
- Hidden-truth lock SHA-256: `aa018acdff91e424d0a35ec178e5e503876a78546436e7e62bd522de09c72d67`.
- The blinded raw score rows and hidden truth are preserved as separate, time-limited Actions artifacts; the repository PR contains aggregate tables only.

## Recommended next action

Review the radius-by-epoch recovery table and nominate a specific physical scale and mission epoch for a separately authorized follow-up; the four-field intervals do not resolve a general time effect.
