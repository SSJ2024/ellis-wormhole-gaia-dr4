# Phase 15R archives (independent replacement validation)

All ZIPs contain a per-file manifest under `archives/v0.15.0-r/manifests/`. Verify from the repository root using:

```bash
sha256sum -c archives/v0.15.0-r/SHA256SUMS.txt
for f in archives/v0.15.0-r/*.zip; do unzip -o "$f" -d .; done
```

The eight Gaia Cadences ZIPs contain selected raw epoch photometry/astrometry and their derived CCD/transit tables. Selected sources are real Gaia backgrounds; all injected signals and all flags in Cohort B are synthetic. Raw measurements come from the previously archived Phase 13 real hunt (ESA/Gaia/DPAC). The CohortB_Block ZIPs hold 10 complete sources per block, each with 26 injections, per-source scores and applicable prediction evidence. If present, CohortB_Partial contains unmatched/incomplete block results. Summary contains the combined individual score ledger, exact draw lock, derived summaries, audit and report. Retrospective_Evidence contains prediction evidence for previous Phase 14 Ellis flags. The cutoff, source IDs and draws were fixed before new scoring.

For an exact full historical reconstruction first follow the v0.11.0 -> v0.13.0 -> v0.13.1 -> v0.14.0 archive instructions. Phase 15R can be scored from the selected raw/derived CAD files and frozen draws alone, using the parent code; full historical data are necessary to reproduce previous-cadence exclusions and the retrospective tests. Use the locked code and source lists; do not change or discard trials.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase15_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase15_blind_cohort_b.py --workers 8 --budget 3600
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase15_verify_and_report.py
```

Original Antigravity Phase 15 A and B are not part of these archives; their source lists and partial score files were inaccessible. This version is a stress replication, not an exact continuation of that experiment or a discovery claim. 
