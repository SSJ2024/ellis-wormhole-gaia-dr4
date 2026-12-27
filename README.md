# Ellis Wormhole — Gaia DR4 lensing research (phases 1–11)

**Research status (27 December 2026):** Unreviewed exploratory research. Phase 11 tests 1,641 new injections and 165 newly scored Gaia sources under the previously locked detector. No confirmed astrophysical wormhole or calibrated survey-level exclusion. Phases 12–14 remain future work.

- [Phase 11 scientific supplement (PDF)](04_results/Ellis_Wormhole_Phase11_Scientific_Supplement.pdf)
- [Phase 11 report](04_results/Week11_Large_Scale_Calibration_Report.md)
- [Phase 11 full archive manifest](PHASE11_ARCHIVE_MANIFEST.json)
- [Phase 11 prospective candidate ranking](03_validation/phase11/real/candidate_ranking.csv)
- [Phase 10 scientific supplement (PDF)](04_results/Ellis_Wormhole_Phase10_Scientific_Supplement.pdf)
- [Phase 10 report](04_results/Week10_Predictive_Influence_Validation_Report.md)
- [Phase 10 full reproducibility archive and checksums](PHASE10_ARCHIVE_MANIFEST.json)
- [Scientific manuscript (Phases 1–9 PDF)](05_manuscript/Ellis_Wormhole_Gaia_DR4_Scientific_Manuscript.pdf)
- [Editable manuscript](05_manuscript/manuscript.md)
- [Phase reports and figures](04_results/)
- [Analysis code](02_code/)
- [Complete reproducibility archive and historical checkpoints](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/releases)
- [Archive verification details](ARCHIVE_MANIFEST.json)

The repository tree provides the principal sources, reports, figures and summary tables for browsing. The v0.9.0 release preserves its original 4,858 scientific files. The versioned v0.10.0 cumulative archive additionally preserves Phase 10 raw observations, injected measurements, logs, full score tables and evidence with their original paths. Extract into a fresh directory before running full offline reproduction. The original cumulative checkpoint README is retained below.

---

# Ellis Wormhole | Phase 5 search calibration checkpoint
Date: 26 December 2026

Start with `04_results/Week5_Search_Calibration_Report.md` for the current checkpoint and `04_results/Week1_Benchmark_Report.md` for the original benchmark. Raw ESA data, exact source manifest, tidy tables, scripts, fit summaries and prediction tables are included. No discovery search was done. The primary benchmark favors a known ordinary lens and reproduces the published scales. 

## Reproduce locally
Python 3.12; from this directory:

```bash
python -m pip install -r 02_code/requirements.txt
python 02_code/retrieve.py  # preserves existing data, validates/checksums
python 02_code/lens.py
python 02_code/prepare.py
python 02_code/benchmark.py --starts 24
python 02_code/benchmark.py --starts 16 --phot-floor 0 --ast-floor 0 --tag formal
python 02_code/benchmark.py --starts 16 --phot-floor .01 --ast-floor .30 --tag high_noise
python 02_code/benchmark.py --starts 16 --photometry ccd --tag ccd
python 02_code/benchmark.py --starts 16 --tag drop_influential --drop-transit 76562683975344549
python 02_code/figures.py
```

The raw files come from the public Gaia Archive and are included for offline reproduction. The selected source and cuts are documented. The fit configuration is not frozen for the blind experiment. Development extension is described below; no survey-scale search has been performed.

## Development extension (second checkpoint)
Start with `04_results/Week2_Development_Report.md` for the new metrics and caveats. The complete development set contains 20 Gaia DR4 sources, including nine published ordinary-lens events; 144 paired synthetic signals use real observations on eight stable controls. Files in `03_validation/development/dev_scores.csv` are the final fit table; interim scores/logs are retained for provenance only. The final score table also includes the third variable control fit appended after its archive data arrived, with identical settings. The per-source final manifest is authoritative; unused redundant batch archive downloads were not needed for fits.

Offline reproduction from bundled per-source raw files (same sample IDs, no archive request):

```bash
python 02_code/dev_prepare.py
OPENBLAS_NUM_THREADS=1 python 02_code/dev_fit.py --rep 9 --workers 7 --tag dev
OPENBLAS_NUM_THREADS=1 python 02_code/dev_diagnostics.py
OPENBLAS_NUM_THREADS=1 python 02_code/dev_robustness.py
python 02_code/dev_report.py dev
```

`dev_retrieve.py` reproduces the original archive queries, but an online rerun may change the selected sample if formerly failed queries succeed. Use the packaged sample and raw data to replicate the reported experiment. The observed control leave-one-transit-out diagnostic was motivated by the observed flags; it must be frozen and independently validated before any survey use.

## Phase 3: control validation and confound stress
The historical checkpoint report is `04_results/Week3_Confound_Validation_Report.md`. This section records the status at the end of Phase 3. The originally frozen rules are in `03_validation/holdout/PROTOCOL.md`. The archive was unreliable, so the saved checkpoint contains an incomplete independent control set; missing queries and epoch requests are recorded. New model variants and the dip veto are exploratory and have not been fully independently validated. The development simulations are separate from the control experiment.

Reproduce the Phase 3 development stress studies offline:
```bash
OPENBLAS_NUM_THREADS=1 python 02_code/blend_stress.py
OPENBLAS_NUM_THREADS=1 python 02_code/blend_fit.py
OPENBLAS_NUM_THREADS=1 python 02_code/confound_stress.py
OPENBLAS_NUM_THREADS=1 python 02_code/dip_veto.py
```
Reproduce real control fits from the bundled raw per-source products (now all 88, including Phase 4; do not use the historical Phase 3 report generator for prospective counts) (remove or move existing Phase 3 ingest/scores outputs to force recomputation; the fit script otherwise resumes them):
```bash
OPENBLAS_NUM_THREADS=1 python 02_code/holdout_fit.py --workers 7 --watch 10
OPENBLAS_NUM_THREADS=1 python 02_code/holdout_dip_check.py
python 02_code/phase4_report.py
```
Historical acquisition command: `python 02_code/holdout_resume.py`. Phase 4 completed retrieval for the stored 88-source sample using `02_code/phase4_resume.py`. This uses existing source IDs only, content-keyed batches and missing products. For the failed catalogue cells the equivalent two-stage query is in `holdout_catalogue_retry.py`; maintain separate manifests to document any expanded catalogue selection. Do not rerun the first acquisition script against cached numbered batches with a changed sample order. All raw epoch data are from public Gaia DR4 DataLink.


## Phase 4: physical reach and prospective control evaluation
- Current report: `04_results/Week4_Physical_Reach_Report.md`.
- All 88 previously selected sources have matched photometry and astrometry, 5,383 matched transits, and both fits. SHA-256 verified for all 176 split source products and all 28 successful batch files; the two acquisition manifests are complementary. The 58 new source IDs and rule were locked before their scores were obtained. The prior 30 are exploratory for the final rule; the 360 planned control target is not yet met.
- `01_data/holdout/checkpoint_status.json` and CSV show current status. Phase 3 acquisition statuses are retained as `03_validation/holdout/phase3_checkpoint_status.*`. Holdout scores and observed dip comparison are cumulative; the distinct prospective scores are in `03_validation/phase4/prospective_scores.csv`. Historical Phase 3 figures/reports remain unchanged.
- Finite-source modelling is uniform disk in weak-field optics. Two sets of paired injections and a cadence diagnostic probe illustrative physical scales, not a population sensitivity or abundance bound. The same point-source fitting pipeline was used throughout.

Offline reproduction from the project directory:
```bash
export OPENBLAS_NUM_THREADS=1
python 02_code/finite_source.py > 03_validation/phase4/quadrature_checks.json
python 02_code/phase4_physics.py
python 02_code/finite_stress.py
python 02_code/phase4_cadence.py
python 02_code/physical_injections.py
python 02_code/holdout_fit.py --workers 7 --watch 10
python 02_code/holdout_dip_check.py
python 02_code/phase4_report.py
```
Existing fit tables allow incremental resumption; preserve them separately if forcing an identical fresh fit. The frozen Phase 4 cohort and injection protocols in `03_validation/phase4/` define what to count. Do not tune thresholds against these controls and subsequently reuse them as prospective validation. Further catalogue expansion and realistic independent injections are needed before any blind sky search.

## Phase 5: broader physical calibration and archive retry
Read `04_results/Week5_Search_Calibration_Report.md` and `03_validation/phase5/PROTOCOL.md`. No control expansion succeeded: all 13 missing original field/class cells returned HTTP 503 or timeouts after original plus equivalent queries; an official alternate archive test also failed. No actual new Gaia targets scored. The previous 88 sources (58 prospective after the final veto rule was locked) remain complete. Phase 4 status and historical reports remain intact; Phase 5 status and logs are separate.

Primary benchmark: 30 previously selected stable-star cadences × 4 distinct physical strata × two matched lens truths = 240 synthetic events. Offline inverse epoch-parallax sensitivity check: 16 sources × two strata × two truths = 64 events. The detector, preprocessing, and veto code are unchanged byte-for-byte from Phase 4. The injection priors are illustrative and not a representative Galactic model; the distance-anchored subset cannot substitute for catalogue GSP-Phot distance/radius measurements.

Offline reproduction from bundled data:
```bash
export OPENBLAS_NUM_THREADS=1
python 02_code/phase5_inject.py --workers 5
python 02_code/phase5_distance.py
python 02_code/phase5_report.py
```

The primary draw CSV is preserved and checked against deterministic generation. Existing primary score rows are reused for finished source IDs; move the score file before recomputing all models. The distance add-on is a separate experiment. The 608 injected time-series files are listed with SHA-256s in `03_validation/phase5/injection_file_manifest.json`. The report describes this snapshot. Archive retrieval scripts and failed manifests are included; run `phase5_expand.py`, `phase5_stellar.py` and (after the stellar manifest) `phase5_mirror_test.py` only if resuming acquisition when service is restored; an updated archive selection requires separately tracking that next prospective cohort. Do not treat unknown missing sources as controls or retune on old prospective controls while retaining the claim of independent validation.

## Phase 6: restricted real-sky discovery pilot and expanded detector
See `04_results/Week6_Discovery_Pilot_Report.md`. The frozen Phase 6 protocol selected 24 unclassified variable/possible variable and 24 stable Gaia DR4 sources in one field, RA 266.4°, Dec −29°, 1° radius. The successful ranked-prefix asynchronous queries preserve the original TOP-24 selections exactly; all selected source IDs are disjoint from previous control/development sets. Acquisition, attrition and score audit are separate from the previous 360-control plan. Preserve original ranked sample and keep missing IDs as missing; do not substitute. Use the original detector only on these real sources.

Original and expanded/blended models have equal physics-family parameterizations; the original fit is nested within each expanded fit. Development used 120 injections/nuisances on eight reused star cadences, then the locked transfer stress test used 180 simulations on 30 distinct earlier F1 cadences. The shared-period orbital competitor was developed after nuisance flags appeared, then frozen for the second experiment; it is not yet prospectively validated on real observations. Do not use transfer rates as survey false-alarm estimates.

Reproduce offline from the bundled data (preserve existing tables before forcing a fresh fit):
```bash
export OPENBLAS_NUM_THREADS=1
python 02_code/phase6_develop.py --workers 4
python 02_code/phase6_orbit.py
python 02_code/phase6_transfer.py
python 02_code/phase6_pilot_retry.py --score-only
python 02_code/phase6_report.py
```
The pilot score-only path retains completed scores; move the two final pilot tables to a backup location to force fresh scoring. Raw Gaia epoch products and per-batch hashes are included. The prefix query (`phase6_prefix_resume.py`) and first retrieval (`phase6_pilot.py --resume-prefix`) are historical acquisition operations; do not requery the fixed cohort when reproducing the score tables. The missing-product retry is `phase6_pilot_retry.py` (no flags), if resuming from the existing immutable source list; keep the new acquisition manifest and any unresolved failures. The `--preliminary` run scored completed pairs before remaining downloads finished, and is retained for history, not double counted. All simulator draw tables, time series and score tables are preserved, with generated SHA-256 manifests. No claim of a wormhole detection or calibrated abundance limit.

## Phase 7: prospective multi-field transfer and anomaly vetting
Read `04_results/Week7_Prospective_Transfer_Report.md` and the locked `03_validation/phase7/PROTOCOL.md`. Two additional fields yielded 69 of 84 planned new selected Gaia sources, with 60 matched and scored: 21 stable controls, 15 classified variable controls and 24 unclassified targets. The F2 eclipsing catalogue cell (15 planned) was unavailable; nine selected stable sources lack astrometry. The cumulative original control-plan coverage is 133 selected and 124 scored of 360 planned. Neither missing products nor unsampled cells count as empirical negatives.

The original and expanded-plus-orbit detectors were evaluated unchanged. Each flagged three of the 60 new stars (four-source union); the flagged unclassified sources have inadequate lens interpretation on the supplementary quality/ordinary-variability checks. Forty-five previously scored discovery-pilot sources were also retrospectively rescored; the sole expanded-detector survivor fails AGIS CCD quality sensitivity. Three previously missing pilot sources were recovered and separately scored, with no flags; the historical Phase 6 checkpoint remains unchanged. No credible Ellis candidate or all-sky false-alarm/abundance estimate is claimed. Supplementary CCD-flag, visit-deletion, absolute-fit and flexible-variability diagnostics are post hoc, not new locked selection gates. Independent external counterpart checks were unsuccessful.

Reproduce the report and aggregate figures from the archived measurements and score tables:
```bash
export OPENBLAS_NUM_THREADS=1
python 02_code/phase7_report.py
```
The phase7 score, bridge, vet, and conventional scripts are included alongside raw products, hashes, complete CSVs, and diagnostic figures. Preserve score tables before reruns; the acquisition and catalogue scripts document historical requests and should not be used to replace missing samples with newly queried stars. Phase 8 should independently calibrate channel-specific astrometric support, whole-visit influence, CCD quality, absolute fit and conventional-variable competitors before testing newly frozen rules on unseen sky sources.

## Phase 8: conservative candidate screens and held-out astrometric prediction
See 04_results/Week8_Quality_Aware_Detector_Report.md and 03_validation/phase8/PROTOCOL.md. The original/expanded detector source remains byte-identical to Week 7. The proposed quality and held-out prediction tiers are nested within the frozen expanded+orbit flags and should not replace the reference detector. On 126 fresh CCD-aware injections over all 21 complete Phase 7 F5 stable control cadences, 15/42 Ellis injections passed reference, 7/42 quality and 4/42 predictive. The 4 reference flags among 84 synthetic nuisance/ordinary cases fail quality. Four previous Phase 6/7 real reference flags also fail, but this is a retrospective design check. Gaia flags and observed noise are preserved, not recomputed under injected lens conditions. Zero false flags does not calibrate a population rate.

Prospective real-control transfer: all 30 new F3 stable-labelled targets selected and both products scored; F2 eclipsing 15 failed before selection. All 30 have zero reference, quality and predictive flags. No independent real variable subset this phase and no incremental specificity estimate from controls never flagged at reference. Cumulative original control plan 163 selected and 154 scored of 360 planned. Do not substitute new stars for missing cells. All 60 split products and batch hashes verified; raw data and catalogue requests retained.

Reproduce from the project directory:
```bash
export OPENBLAS_NUM_THREADS=1
python 02_code/phase8_simulate.py --workers 5
python 02_code/phase8_real.py --retro
python 02_code/phase8_report.py
```
Simulation resumes the existing per-source score table. Preserve prior outputs before forcing a fresh fit. The phase8 catalogue script is historical acquisition, not an offline reproduction step. The real scorer uses existing acquisition manifest and score table to resume; move only the real score/ingest tables before forcing new scoring from the recorded successful products. The phase8_verify.py validates injection files, rules, and reconstructed signals; it additionally expects the Week 7 ZIP in the parent directory to compare frozen code bytes. No need to rerun catalogue queries when reproducing. Draw records and all 378 injection files have SHA-256 manifests. No threshold tuned on Phase8 outcomes. Next phase: independent classified-variable controls, quality-diverse injections and more sensitive held-out ranking, while preserving the reference and conservative tiers.

## Phase 9: joint support, conditional prediction and visit-influence audit
See `04_results/Week9_Conditional_Prediction_Report.md` and the locked `03_validation/phase9/PROTOCOL.md`. Phase 8 and earlier detectors remain frozen. The additional joint-support and conditional-prediction tiers relax only the AL ordinary-vs-Ellis margin while retaining the other quality gates; predictive astrometry is conditioned on all photometry. On 210 fresh injections across 30 previous F3 control cadences, conditional predictive recovery is 8/60 Ellis versus 3/60 for Phase 8. Both predictive tiers flag the same single visit artefact among 150 non-Ellis simulations. These cadences are high quality and preselected; these rates are not population-level completeness or false-alarm estimates.

A supplementary post hoc maximum held-out-gain visit removal and refit rejects the lone false flag while retaining all eight recovered Ellis simulations. The diagnostic is recorded separately in `03_validation/phase9/POSTHOC_DIAGNOSTIC.md` and is not a prospectively validated selection rule. Freeze it before testing a new set of quality-diverse injections and real variable controls.

The prospective F6 search selected and scored 15 eclipsing controls and 12 unclassified targets; zero flags at all tiers. Both F4 catalogue cells failed before selection. Cumulative original control plan: 178 selected, 169 scored of 360. No missing cells count as negatives. No credible Ellis candidate or calibrated survey abundance limit.

Reproduce from the project directory, preserving score tables before any fresh fit:
```bash
export OPENBLAS_NUM_THREADS=1
python 02_code/phase9_simulate.py --help
python 02_code/phase9_report.py
python 02_code/phase9_verify.py
```
The simulator, retrospective bridge, real scorer, catalogue acquisition and post hoc influence scripts are included. Historical catalogue queries should not replace the fixed sample. The verifier checks all 630 injection files across 210 events and compares 11 frozen code files against the Week 8 ZIP in the parent directory.

## Scientific working manuscript (Phases 1–9, roadmap 10–14)

Read [the scientific working manuscript](05_manuscript/Ellis_Wormhole_Gaia_DR4_Scientific_Manuscript.pdf). It contains 15 numbered scientific figures, 8 numbered tables (including the appendix), the lensing equations, completed observations and synthetic experiments, and the proposed next research. This is an unreviewed research draft, not a wormhole discovery, and not a population exclusion.

- Editable manuscript: `05_manuscript/manuscript.md`.
- Synthesis charts: `05_manuscript/figures/` (PNG, PDF, chart-source CSV), generated by `05_manuscript/make_manuscript_figures.py`.
- PDF build: `05_manuscript/build_pdf.py` (ReportLab, Pillow, DejaVu fonts; Python and core requirements in `02_code/requirements.txt`; install ReportLab and Pillow if missing).
- Earlier exact ZIP checksums and file counts: `05_manuscript/checkpoint_index.json`. The cumulative Week 9 snapshot contains all archived scientific path names from earlier checkpoints, but some files have evolved. Retrieve the exact historical checkpoint ZIPs separately if performing the earlier byte-for-byte code checks.
- All raw data, derived observations, injections, scores, phase reports, figures and code remain under the original directory structure. Temporary download duplicates, bytecode caches, private transfer receipts and QA intermediates are omitted from the public-ready repository.

Recreate the new figures and manuscript from the project root:
```bash
python 05_manuscript/make_manuscript_figures.py
python 05_manuscript/build_pdf.py
```

Data credit: ESA/Gaia/DPAC. See the manuscript references and Gaia DR4 credit instructions: https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/ . Authorship, affiliations, contributor statements and source-code licensing must be confirmed by the project owner before external submission. The original manuscript describes Phases 1–9 and its original roadmap; see the independent Phase 10 supplement below. Phase 11 is documented below; Phases 12–14 remain proposals.

## Phase 10: locked independent predictive visit-influence validation

Read [the Phase 10 scientific supplement](04_results/Ellis_Wormhole_Phase10_Scientific_Supplement.pdf), [the full report](04_results/Week10_Predictive_Influence_Validation_Report.md), and the [pre-acquisition protocol](03_validation/phase10/PROTOCOL.md). All fourteen inherited detector modules match the Week 9 checkpoint byte-for-byte.

The new conditional predictive influence tier requires a held-out null-minus-Ellis gain ≥9 after subtracting the greatest signed visit contribution without refitting, and a separate full joint-model fit on the remaining visits with ≥25 matched observations, rank 5, point-minus-Ellis Δχ²≥15 and null-minus-Ellis Δχ²≥25. All prior tiers remain unchanged.

- **Archival injection transfer:** 312 events, 96 Ellis cases; Phase8/P9/P10 recover 4/96, 10/96, 10/96; non-Ellis flags P9 1/216 → P10 0/216. These cadences were previously observed, but had not been used for injections.
- **Fresh independent injection cohort:** 520 events, 160 Ellis cases; Phase8/P9/P10 recover 25/160, 35/160, 32/160; non-Ellis flags P9 1/360 → P10 0/360. The inputs are synthetic signals on real Gaia cadences, not wormhole observations.
- **Fresh observational controls:** 78/78 selected, 68 paired acquisitions, 66 scored. Original/reference/P9/P10 flags 1/0/0/0. The sole original-only flag is rejected by the broader lens comparison and a periodic orbital-motion competitor; it is not a credible wormhole candidate. This sample is additional to the original 360-target programme (178 selected, 169 scored through Phase 9). Missing data and unscored targets are not negatives.

This bounded experiment does not establish all-sky sensitivity or specificity. Phase 10 is an additional prioritization label, not a replacement for Phase 9 or a discovery claim. The scientific supplement and full Markdown report explain the marginal nuisance rejection and any sensitivity losses, and include supplementary figures, stratified counts and source-cluster bootstrap intervals.

Full offline reproduce (extract the cumulative v0.10.0 archive into a clean directory, and place the exact Week 9 ZIP in the parent directory for frozen-code checks):
```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python 02_code/phase10_tests.py
python 02_code/phase10_verify.py
python 02_code/phase10_real_diagnostic.py
python 02_code/phase10_caseplot.py
python 02_code/phase10_report.py
python 02_code/phase10_pdf.py
```
To repeat expensive fits, run `phase10_simulate.py --cohort archive_transfer --workers 6`, then `--cohort fresh`, and `phase10_real.py --workers 2`. The scripts resume existing tables; preserve recorded scores before forcing a new fit. Catalogue and DataLink retrieval code documents historical requests, not a requirement to reproduce the archived experiment. Do not silently replace missing sources. Download raw and derived data, draw records, injected arrays, full score and prediction tables, hashes and previous outputs from the full release archive. Install ReportLab and Pillow to build the PDF.

## Phase 11: large-scale nuisance calibration and prospective candidate search

See the [scientific supplement](04_results/Ellis_Wormhole_Phase11_Scientific_Supplement.pdf), [full report](04_results/Week11_Large_Scale_Calibration_Report.md), [locked protocol](03_validation/phase11/PROTOCOL.md), [audit](03_validation/phase11/verification.json), and [ranked observations](03_validation/phase11/real/candidate_ranking.csv). All Phase 10 gates remain unchanged; the Phase 11 new signals comprise eight nuisance families and matched finite-source lens events.

- **Calibration:** 1193/2048 planned simulations; Ellis recovery P8/P9/P10 = 12/163, 19/163, 17/163; non-Ellis flags P8/P9/P10 = 7/1030, 14/1030, 10/1030.
- **Transfer:** 448/448 planned simulations; Ellis recovery P8/P9/P10 = 13/112, 17/112, 16/112; non-Ellis flags P8/P9/P10 = 2/336, 2/336, 1/336.
- **Prospective selection:** 187/196 targets selected, 165 paired, 165 ingested, 165 scored. Original/reference/P9/P10 flags 2/0/0/0. Catalogue classes are noisy and unscored sources are not negatives.

**Provisional resource-limited checkpoint:** some locked events remain unscored. The source/trial processing order is not a randomized stopping sample; no unscored draw counts as a negative. Resume with the same manifests, code and thresholds.

Calibration draws on prior cadences are not independent observations. Confidence limits are conditional/descriptive, not the all-sky false-positive rate. Any surviving non-Ellis signal demonstrates a failure mode; any ranked real anomaly requires more conventional modelling and independent follow-up. No population exclusion is claimed.

Reproduction: extract the full v0.11.0 checkpoint into a clean directory, keep the verified v0.10.0 checkpoint ZIP in its parent directory, and run the Phase 11 verification, report, caseplot and PDF scripts. Source code for exact archive retrieval and costly simulations is included; existing score shards resume rather than force a refit. The archived previous phases are unchanged.
