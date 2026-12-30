# Release v0.31.0 — Phase 31: Zero-Download Full-Mission (`2015–2019`, `WINDOWS_99`) Bright Isolated `|b|=14°` Search & Binary Diagnostic

**Joint-rich coverage (`WINDOWS_99`, zero new network requests, reusing `archives/v0.30.0/`):** `688` unique joint-rich windows (`602` at `tE=120 d`, `86` at `tE=60 d`, `0` at `tE=30 d`), **`718` `(source_id, band, t0, tE)` window-bands (`334 V + 384 g`, `30` both-band)**, unlocking **`82/87` newly unsealed stars → `115/120` (`95.8%`) unique strictly isolated stars (`f_frac_16as ≥ 0.80`; `180` unique full-band curves: `114 V + 66 g`, `147` new pairs; `5/120` remain sealed)**.
**Stage C hash-locked Detector v5 `V+g` validation gate:** **`PASS`** (`0/176` errors, `0/76` FP, `27/32 = 84.4%` bright `θ4,10` [`V: 13/16`, `g: 14/16`], `12/16 = 75.0%` `θ4`, `13/16 = 81.25%` isolated `f16 ≥ 0.80`, `9/16 = 56.25%` physical `sim_ellis_dim_wing`, `4/4` ideal control; `alt_single_nonagis_glitch` median `Δχ²_AL: 4,005.388 → 4.004`).
**One-shot real-data search (`115` stars, `180` curves, `718` window-bands, `0` errors after retry-receipt resolution on `G350m14 6720406766257920640` `_gaia_g_r1.response`):** **EXPLICIT NULL (`0/115` total, `0/82` new, `0/180` curves, `0/718` window-bands; exact one-sided 95% IID UB `2.57%` combined, `3.59%` new alone).**
**Survey-ready:** `NO`. **Detection claim:** `FALSE`.

## Contents
- `Phase31_Tables_And_Locks.zip` — Stage B `WINDOWS_99` tables, locks (`STAGE_B_LOCK.sha256`, `SHA256SUMS.txt`), and `offline_verification.log`.
- `Phase31_SimGate_Arrays_And_Fits.zip` — Hash-locked Stage C synthetic `.npz` injections (`176`), fit `.npz` arrays (`176`), `draws.csv`, `scores.csv`, `summary.csv`, `summary.json`, `witnesses.json`, and `SIM_LOCK.sha256`.
- `Phase31_RealSearch_Fits_And_Scores.zip` — Stage D real-search full-band fit `.npz` arrays (`180`), `real_full_band_scores.csv`, `real_window_scores.csv`, `binary_diagnostic_flags.csv`, `v4_diagnostic_comparison.csv`, and `summary.json`.
- `Phase31_Code_And_Protocol.zip` — `02_code/phase31_*.py`, `tests/test_phase31.py`, `.github/workflows/phase31-checks.yml`, `PROTOCOL.md`, `REPORT.md`, `NEXT_STEPS.md`.
- `Phase31_Full_Mission_Results.png` — 4-panel summary figure (`WINDOWS_99` unlock, `V+g` Stage C gate, residual & binary-excess diagnostic, 95% IID UB scaling).
- Flat summaries: `Phase31_StageB_Summary.json`, `Phase31_SimGate_Summary.json`, `Phase31_SimGate_Scores.csv`, `Phase31_RealSearch_Summary.json`, `Phase31_Binary_Diagnostic_Flags.csv`, `Phase31_V4_Diagnostic_Comparison.csv`, `SHA256SUMS_v0.31.0.txt`.
- Raw HTTP receipts are **not duplicated**; they live verified in `archives/v0.30.0/` (`Phase30_Raw_StageB_Gaia_Receipts.zip`, `Phase30_Raw_StageB_ASASSN_Receipts.zip`, `Phase30_Tables_And_Locks.zip`, `SHA256SUMS_v0.30.0.txt`).

## Reproduction
1. Unpack raw receipts and `asassn_times.csv` from `archives/v0.30.0/` into `03_validation/phase30/results/`.
2. Install pinned dependencies: `pip install -r 02_code/requirements.txt` (verified with Python `3.12.16`, NumPy `2.3.5`, Pandas `2.2.3`, SciPy `1.17.0`, Matplotlib `3.10.8`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`).
3. Verify checksums, tests, and offline replay:
   - `(cd archives/v0.31.0 && sha256sum -c SHA256SUMS_v0.31.0.txt)`
   - `python3 tests/test_phase31.py`
   - `python3 02_code/phase31_verify.py`
   - `(cd 03_validation/phase31/results && sha256sum -c STAGE_B_LOCK.sha256 SHA256SUMS.txt)`
   - `(cd 03_validation/phase31/results/sim_gate && sha256sum -c SIM_LOCK.sha256)`
