# Release v0.29.0 — Phase 29: ASAS-SN Sky Patrol V3 + Gaia DR4 Overlap, P28 Gate Audit & One-Shot Search

**Joint-rich coverage gate:** `61 / 1,050` (`5.81%`, `12/75` stars; `14/1,050` isolated `f_frac_16as >= 0.50` across `3` stars).
**Stage C hash-locked validation gate:** `PASS` (`0/128` errors, `0/52` FP, `16/24` `sim_ellis_bright θ4,10`, `6/12` `θ4`, `4/4` `sim_ellis_crowded f16>=0.50`, `3/12` physical `sim_ellis_dim_wing`, `4/4` ideal control).
**One-shot real-data search (`3` crowding-qualified stars, `5` curves, `14` windows; `72/75` remain sealed):** EXPLICIT NULL (`0/3` stars, `0/5` curves, `0/14` windows, `0` errors).
**Survey-ready:** `NO`. **Detection claim:** `FALSE`.

## Contents
- `Phase29_Raw_StageA_Gaia_Crowding_Receipts.zip` — Raw Gaia DR4 `24"` neighbor TAP sync/async receipts (`36` files).
- `Phase29_Raw_StageB_ASASSN_Receipts.zip` — Raw pinned ASAS-SN Sky Patrol V3 (`serve_id 59a069d24cd114b7`, `release 85548276addd484b`) match/error/LC receipts (`192` files, incl. initial `6` HTTP `429` receipts + `_r1` retries).
- `Phase29_Tables_And_Locks.zip` — Stage 0/A/B/C/D CSV/JSON tables, SHA-256 lock manifests, and `offline_verification.log`.
- `Phase29_SimGate_Arrays_And_Fits.zip` — Hash-locked Stage C synthetic `.npz` injections (`128`), fit `.npz` arrays (`128`), `draws.csv`, `scores.csv`, `summary.csv`, `summary.json`, `witnesses.json`, and `SIM_LOCK.sha256`.
- `Phase29_RealSearch_Fits_And_Scores.zip` — Stage D real-search fit `.npz` arrays (`5` full-band + `14` locked windows), `real_full_band_scores.csv`, `real_window_scores.csv`, and `summary.json`.
- `Phase29_Code_And_Protocol.zip` — `02_code/phase29_*.py`, `tests/test_phase29.py`, `.github/workflows/phase29-checks.yml`, `PROTOCOL.md`, `REPORT.md`, `NEXT_STEPS.md`.
- `Phase29_Overlap_Crowding_Sim.png` — Summary figure (survey overlap, Gaia `16"` crowding, Stage C validation).
- `Phase29_Stage0_P28_Audit.json`, `Phase29_StageB_Summary.json`, `Phase29_SimGate_Summary.json`, `Phase29_RealSearch_Summary.json`, `Phase29_SimGate_Scores.csv`, `SHA256SUMS_v0.29.0.txt`.

## Reproduction
1. Unpack `Phase29_Raw_StageA_Gaia_Crowding_Receipts.zip` and `Phase29_Raw_StageB_ASASSN_Receipts.zip` into `03_validation/phase29/results/`.
2. Install pinned dependencies: `pip install -r 02_code/requirements.txt matplotlib` (verified with Python `3.12.16`, NumPy `2.3.5`, Pandas `2.2.3`, SciPy `1.17.0`, Matplotlib `3.10.8`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`).
3. Verify checksums & offline replay:
   - `(cd archives/v0.29.0 && sha256sum -c SHA256SUMS_v0.29.0.txt)`
   - `python3 tests/test_phase29.py`
   - `python3 02_code/phase29_verify.py`
   - `(cd 03_validation/phase29/results && sha256sum -c STAGE_A_LOCK.sha256 STAGE_B_LOCK.sha256 SHA256SUMS.txt)`
   - `(cd 03_validation/phase29/results/sim_gate && sha256sum -c SIM_LOCK.sha256)`
