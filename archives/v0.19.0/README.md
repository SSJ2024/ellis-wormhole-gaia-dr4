# Phase 19 Release Archive (v0.19.0)

Multi-survey (`OGLE-IV + KMTNet 2016-2019 pySIS + ESA Gaia DR4`), hash-locked blind validation & real discovery search fixing Phase 18's zero sensitivity.

## Reproducing & Auditing from a Clean Checkout

```bash
# 1. Verify archive integrity
sha256sum -c SHA256SUMS_v0.19.0.txt

# 2. Run Phase 19 deterministic unit & regression tests
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 02_code/phase19_tests.py

# 3. Unpack Phase 18 base derived OGLE/Gaia + Phase 19 multi-survey/arrays/evidence into a work dir
WORK=/tmp/ellis_p19_repro
mkdir -p "$WORK/03_validation/phase19/blind"
for z in archives/v0.18.0/Phase18_OGLE_Raw_Derived_And_Receipts*.zip archives/v0.18.0/Phase18_Gaia_DR4_Raw_And_Derived*.zip; do
  unzip -qo "$z" -d "$WORK"
done
# Map Phase 18 derived paths to Phase 19 base layout OR re-run ingest-base:
#   python3 02_code/phase19_acquire.py --stage ingest-base --work-dir "$WORK" --p18-dir "$WORK"
for z in archives/v0.19.0/Phase19_*.zip; do
  unzip -qo "$z" -d "$WORK"
done
cp archives/v0.19.0/Phase19_LOCK.sha256 "$WORK/03_validation/phase19/blind/LOCK.sha256"
cp archives/v0.19.0/Phase19_lock_meta.json "$WORK/03_validation/phase19/blind/lock_meta.json"
cp archives/v0.19.0/phase19_draws.csv "$WORK/03_validation/phase19/blind/draws.csv"
cp archives/v0.19.0/phase19_blind_bwsb_cadences.csv "$WORK/03_validation/phase19/blind/blind_bwsb_cadences.csv"
cp archives/v0.19.0/phase19_blind_ocvs_cadences.csv "$WORK/03_validation/phase19/blind/blind_ocvs_cadences.csv"
cp archives/v0.19.0/phase19_discovery_bwsb_g18_cadences.csv "$WORK/03_validation/phase19/blind/discovery_bwsb_g18_cadences.csv"
cp archives/v0.19.0/phase19_discovery_bwsb_g185_cadences.csv "$WORK/03_validation/phase19/blind/discovery_bwsb_g185_cadences.csv"
cp archives/v0.19.0/phase19_completeness_ledger.csv "$WORK/01_data/phase19/completeness_ledger.csv"
cp archives/v0.19.0/phase19_kmtnet_ogle_xcal.csv "$WORK/03_validation/phase19/acquisition/kmtnet_ogle_xcal.csv"
cp archives/v0.19.0/Phase19_completeness_summary.json "$WORK/03_validation/phase19/acquisition/completeness_summary.json"
cp archives/v0.19.0/Phase19_moa_access_audit.json "$WORK/03_validation/phase19/acquisition/moa_access_audit.json"
cp archives/v0.19.0/Phase19_rubin_coverage_audit.json "$WORK/03_validation/phase19/acquisition/rubin_coverage_audit.json"

# 4. Run cryptographic lock + .npz reconstruction (<1e-8) + Stage-3 CV verification audit
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 02_code/phase19_blind.py --mode audit --work-dir "$WORK"
```

Check `Phase19_REPORT.md` and `Phase19_RESULTS.json` for full interpretation, sensitivity curves, and MOA/Rubin access audits.
