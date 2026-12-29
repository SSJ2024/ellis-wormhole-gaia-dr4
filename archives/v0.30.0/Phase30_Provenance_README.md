# Release v0.30.0 — Phase 30: Bright Isolated `|b|=14°` ASAS-SN V3 + Gaia DR4 Search & Detector v5

**Joint-rich coverage (`WINDOWS_14`, exact Phase 29 grid):** `120/120` Gaia DR4 `OK` + `120/120` ASAS-SN V3 `UNIQUE_DR4_MATCH`/`lc=OK` (`0` HTTP unknowns) → **`37 / 1,680` windows across `33 / 120` strictly isolated stars (`f_frac_16as ≥ 0.80`; `32 V + 5 g`; `median f16 = 0.947`).**
**Stage C hash-locked Detector v5 validation gate:** **`PASS`** (`0/176` errors, `0/76` FP, `28/32 = 87.5%` bright `θ4,10`, `14/16 = 87.5%` `θ4`, `14/16 = 87.5%` isolated `f16 ≥ 0.80`, `12/16 = 75.0%` physical `sim_ellis_dim_wing`, `4/4` ideal control; `alt_single_nonagis_glitch` median `Δχ²_AL: 4,258.3 → 3.035`).
**One-shot real-data search (`33` stars, `33` full-band curves, `37` locked windows; `87/120` remain sealed):** **EXPLICIT NULL (`0/33` stars, `0/33` curves, `0/37` windows, `0` errors; exact one-sided 95% IID UB `8.68%` vs Phase 29's `63.2%`).**
**Survey-ready:** `NO`. **Detection claim:** `FALSE`.

## Contents
- `Phase30_Raw_StageA_Gaia_Meta_Receipts.zip` — Raw Gaia DR4 UWS async parent/count/neighbor receipts across 4 `|b|=14°` cones.
- `Phase30_Raw_StageB_Gaia_Receipts.zip` — Raw Gaia DR4 `EPOCH_ASTROMETRY` + `EPOCH_PHOTOMETRY` CSV receipts (`240` files, `120/120` `OK`).
- `Phase30_Raw_StageB_ASASSN_Receipts.zip` — Raw pinned ASAS-SN Sky Patrol V3 (`serve_id 59a069d24cd114b7`, `release 85548276addd484b`) match/LC receipts (`240` files, `120/120` `OK`).
- `Phase30_Tables_And_Locks.zip` — Stage 0/A/B CSV/JSON tables (incl. `49.8 MB` `asassn_times.csv` compressed cleanly), SHA-256 lock manifests, and `offline_verification.log`.
- `Phase30_SimGate_Arrays_And_Fits.zip` — Hash-locked Stage C synthetic `.npz` injections (`176`), fit `.npz` arrays (`176`), `draws.csv`, `scores.csv`, `summary.csv`, `summary.json`, `witnesses.json`, and `SIM_LOCK.sha256`.
- `Phase30_RealSearch_Fits_And_Scores.zip` — Stage D real-search full-band fit `.npz` arrays (`33`), `real_full_band_scores.csv`, `real_window_scores.csv`, `v4_diagnostic_comparison.csv`, and `summary.json`.
- `Phase30_Code_And_Protocol.zip` — `02_code/phase30_*.py`, `tests/test_phase30.py`, `.github/workflows/phase30-checks.yml`, `PROTOCOL.md`, `REPORT.md`, `NEXT_STEPS.md`.
- `Phase30_Isolated_V5_Results.png` — 4-panel summary figure (isolation vs P29, survey overlap, Stage C gate, UB scaling & v5 artifact suppression).
- `Phase30_Stage0_Audit.json`, `Phase30_StageA_Summary.json`, `Phase30_StageB_Summary.json`, `Phase30_SimGate_Summary.json`, `Phase30_SimGate_Scores.csv`, `Phase30_RealSearch_Summary.json`, `Phase30_V4_Diagnostic_Comparison.csv`, `SHA256SUMS_v0.30.0.txt`.

## Reproduction
1. Unpack `Phase30_Raw_StageA_Gaia_Meta_Receipts.zip`, `Phase30_Raw_StageB_Gaia_Receipts.zip`, `Phase30_Raw_StageB_ASASSN_Receipts.zip`, and `asassn_times.csv` from `Phase30_Tables_And_Locks.zip` into `03_validation/phase30/results/`.
2. Install pinned dependencies: `pip install -r 02_code/requirements.txt` (verified with Python `3.12.16`, NumPy `2.3.5`, Pandas `2.2.3`, SciPy `1.17.0`, Matplotlib `3.10.8`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`).
3. Verify checksums & offline replay:
   - `(cd archives/v0.30.0 && sha256sum -c SHA256SUMS_v0.30.0.txt)`
   - `python3 tests/test_phase30.py`
   - `python3 02_code/phase30_verify.py`
   - `(cd 03_validation/phase30/results && sha256sum -c STAGE_A_LOCK.sha256 STAGE_B_LOCK.sha256 SHA256SUMS.txt)`
   - `(cd 03_validation/phase30/results/sim_gate && sha256sum -c SIM_LOCK.sha256)`
