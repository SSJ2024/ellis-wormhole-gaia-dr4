# Release v0.28.0 — Phase 28 (Astra Steps) & Phase 22 Discrepancy Resolution

**Real-data search:** `NOT RUN` (blocked by Stage C coverage gate: `0/1,050` joint-rich windows; `0/75` sources).
**Survey-ready:** `NO`. **Detection claim:** `FALSE`.
**Phase 22 discrepancies:** `RESOLVED` (both witness flips reproduced to 15+ decimal digits).

## Headline Results
- **Tiles & windows (locked from Phase 27):** `b310`, `b295`, `b296` (14 windows each = 42 tile-windows, Feb–Aug 2015, main cluster Jun–Aug 2015).
- **Stage A (metadata only, reconciled to Phase 27 with `max_mjd_diff=0.0`):** `5,934` Ks observations (`b310=2037`, `b295=1930`, `b296=1967`); `2,682` Gaia DR4 parent (`G 12–18`, `r=0.05°`); `33,223` VIRAC2 filtered parent; `3,614` Gaia + `61` VIRAC2 historical exclusions applied; `75` unexamined 1-to-1 sources enrolled (`25` per tile; `737` untouched reserve).
- **Stage B (VIRAC2 `Ks` cadence, `mag` excluded from SQL):** `75/75` OK (`0` unknown), **`1,022/1,050` (`97.3%`) IR-rich** (`b310=337/350` max `45`n, `b295=345/350` max `44`n, `b296=340/350` max `41`n).
- **Stage C (Gaia DR4 AL+G cadence, timing/error/scan/flags only):** `75/75` OK (`0` unknown), **`0/1,050` (`0.0%`) Gaia-rich** (max `5/6` days in `t0=2000, tE=120`) → **`0/1,050` joint-rich**. Exploratory all-DR4 diagnostic (`75 × 282 = 21,150` windows, `t0=1700..3560`): `877` Gaia-rich (2017 peak) vs `1,022` IR-rich (2015 peak) → **`0/21,150` joint-rich**.
- **Info-limit simulation (`90` hash-locked synthetic trials, `0` errors, zero real fluxes/centroids read):** `locked_2000_120`: `14/24` `sim_ellis_bright` (`θ4=6/6`, `θ10=5/6`), `0/24` `sim_ellis_dim` (inverted `1-(m-1)` dip; frozen v4 enforces `f_s >= 0`), `0/24` false positives on nulls/point/smooth/compound. `expl_gaia_peak_2760_120`: `4/6` `ellis_bright`, `0/6` `ellis_dim`, `0/6` FP.
- **Phase 22 discrepancy resolution:** All `124/1,517` lock hash mismatches came from the 124 re-ingested v0.18.0 `derived_ogle/*.csv` files. Re-ingesting both witnesses reproduced `CANONICAL_LOCK.sha256` bit-for-bit and canonical local LOVO outputs to 15+ digits (`6.295443912434699`, `9.397814385526232`). Conservative hosted CI result (`24/96` fresh benchmark, `0/891` explicit nulls, `Survey-ready: NO`, `V4 real-sky: NOT_RUN`) is retained as official clean-checkout result alongside the canonical local reproduction (`26/96`, `0/891`).

## Reproduction
1. Unpack `Phase28_Raw_StageA_Metadata_Receipts.zip`, `Phase28_Raw_StageB_IR_Receipts.zip`, and `Phase28_Raw_StageC_Gaia_Receipts.zip` under `03_validation/phase28/results/`.
2. Install pinned dependencies: `pip install -r 02_code/requirements.txt` (verified with Python 3.12.16, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0, matplotlib 3.10.8, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`).
3. Verify checksums & offline replay:
   - `sha256sum -c SHA256SUMS_v0.28.0.txt`
   - `python3 tests/test_phase28.py`
   - `PYTHONPATH=02_code python3 02_code/phase28_verify.py`
   - `(cd 03_validation/phase28/results && sha256sum -c ENROLLMENT_LOCK.sha256 IR_LOCK.sha256 JOINT_COVERAGE_LOCK.sha256 SHA256SUMS.txt)`
   - `(cd 03_validation/phase28/results/info_limit_sim && sha256sum -c SIM_LOCK.sha256)`
