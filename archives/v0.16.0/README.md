# Phase 16 reproducibility archive
The ZIPs are content-addressed delta packages. Each contains an internal
`archives/v0.16.0/manifests/<zip stem>.csv` with SHA-256 and byte length for
every original member. The archive index counts unique paths (some identical
files can be repeated across ZIPs). The earlier Phase 15R release is preserved
as historical evidence, not silently rewritten.

From the repository root at v0.16.0:

```bash
sha256sum -c archives/v0.16.0/SHA256SUMS.txt
for archive in archives/v0.16.0/*.zip; do unzip -o "$archive" -d .; done
sha256sum -c 03_validation/phase16/blind/LOCK.sha256
```

- Gaia_Cadences: original Gaia products, derived quality/geometry tables, and
  archived source cadence list.
- Block01–12: immutable ten-source score shards, exact injected arrays, fit
  and held-out prediction tables. Partial is used only for unfinished shards.
- Development: retrospective Phase 15R witness replay and losses.
- Diagnostics: unblinded oracle point-lens analysis and failed dense-optimizer prototype.
- BoundaryDevelopment: separate exploratory Phase 17 abstention rule, lock, tests and results (not the frozen Phase 16 detector).
- Audit: independent source-by-source byte, injection and prediction checks.
- Acquisition: fresh source selection, DataLink attempts and all received raw
  and ingested measurements (including unpaired products). Non-received sources
  are not classified.
- Fresh_R06, Fresh_R01_R05, Fresh_Summary: separate locked prospective simulation batches, arrays, scores, fit
  evidence, coverage and report; never pooled with archival transfer.
- Summary: lock, draw ledger, aggregate score ledger, numerical summaries,
  gate, figures, report and execution/verification logs.

Run `OPENBLAS_NUM_THREADS=1 python 02_code/phase16_tests.py` for detector
regressions. Reconstruct and audit the archive via
`OPENBLAS_NUM_THREADS=1 python 02_code/phase16_verify_and_report.py --full-audit`
to bypass cached source audits. Run the separate
`phase16_fresh_report.py` to reproduce the fresh ledger. The report and
protocol state all known exclusions and caveats. Data credit ESA/Gaia/DPAC.
