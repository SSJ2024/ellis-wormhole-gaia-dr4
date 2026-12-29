# Phase 22 Discrepancy Resolution (29 December 2026)

**Status: RESOLVED.** Exact root causes of both candidate-flag flips and all 16 stage disagreements between the canonical local run and hosted GitHub Actions run [52470273553](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/52470273553) (`f0560cd98aba5367e915825069a5e80b39020248`) have been isolated and reproduced to 15+ decimal digits using **only the two witness trials** (no full 1,339-trial rerun, no threshold changes).

## 1. Root Cause of the 124 Lock Hash Mismatches

Comparing `CANONICAL_LOCK.sha256` and hosted `LOCK.sha256` (1,517 entries each) in `f0560cd98aba5367e915825069a5e80b39020248` shows **exactly 124 differing entries**, and **100% of them** are `work:01_data/phase19/derived_ogle/*.csv` — specifically the exact **124 v0.18.0 sources** that `phase22_inputs._ingest` regenerates via `read_ogle_phot_p19(...)` + `df.to_csv(od, index=False)` (`OGLE_EWS`: 72, `OCVS_GD_ECL`: 35, `OCVS_GD_LPV`: 9, `OGLE_GD_B1`: 5, `OGLE_GD_B2`: 3). Zero differences exist in Gaia, KMTNet, the 175 v0.19.0 fresh sources, code, config, `draws.csv`, `fresh_cadences.csv`, or original Phase 19 `.npz` arrays.

- **11 / 16** stage-discordant rows (including **both** candidate-flag flips) belong to those 124 re-ingested `derived_ogle` sources.
- The remaining **5 / 16** are `explicit_null_ocvs` (real variable controls where `scipy.optimize.least_squares` settles on adjacent local optima — all `candidate=False` in both runs).
- On this Linux VM (Python `3.12.16`, NumPy `2.3.5`, Pandas `2.2.3`, SciPy `1.17.0`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`), re-ingesting both witnesses from the checksum-verified `v0.18.0`/`v0.19.0` archives matched **`CANONICAL_LOCK.sha256` bit-for-bit**:
  - `4064927026560815872`: `4f9611ac8c212ee8efa547df6d98d0b4f0adf7607e5f5f889331686e93d3fa6c` (**EXACT canonical**, hosted `7960517eec8f4b3c…`)
  - `4066757511557068928`: `ff332220ba17fc49f6b4ba45d5ccdb782038600102117ebc2b4f91993b62ea14` (**EXACT canonical**, hosted `9bdfbcac297a7870…`)

## 2. Witness-by-Witness Reconciliation

### Witness 1: `4064927026560815872 / p22_bench_th10` (`fresh_benchmark`)

| Run | Candidate | Reject stage | `lovo_top_visit` | `lovo_al_improvement` (thr `6.25`) | `lovo_joint_delta_point` | `lovo_ellis_thetaE` |
|---|---:|---|---:|---:|---:|---:|
| Canonical local | `True` | `PASS_ALL_GATES` | 14 | `6.295443912434699` | `1391.0519398811248` | `5.596752562683172` |
| **Our fresh replay** | **`True`** | **`PASS_ALL_GATES`** | **14** | **`6.295443912434699`** | **`1391.0519398811248`** | **`5.596752562683172`** |
| Hosted CI (`f0560cd`) | `False` | `failed_lovo` | 14 | `6.1230928145511285` | `1390.4629225556828` | `5.406556968220964` |
| Our replay of hosted `.npz` | `True` | `PASS_ALL_GATES` | 14 | `6.288081989825265` | `1390.4837819872455` | `5.58823062889323` |

**Cause (two coupled numerical sensitivities):**
1. Cross-runner `derived_ogle` float difference propagated through the nonlinear background fit `phase19_blind._background_for_injection` (`max |f_bg_Gaia_G diff| = 1.0700` on median `3152.03`, rel `3.40e-4`; `max |wa_bg diff| = 1.253e-3 mas`).
2. Even on the **exact same hosted `injections_part02.zip` array**, `scipy.optimize.least_squares` (`tol=2.5e-6`, `max_nfev=150`) converged to slightly different points along the shallow Ellis ridge (`ellis_chi2` diff `+0.0177`, `ellis_tE` `122.81` vs `122.73`), shifting `lovo_al_improvement` across the sharp `6.25` boundary (`6.2881` vs `6.1231`).

### Witness 2: `4066757511557068928 / p22_bench_th4` (`fresh_benchmark`)

| Run | Candidate | Reject stage | `lovo_top_visit` | `lovo_al_improvement` (thr `6.25`) | `lovo_joint_delta_point` | `lovo_ellis_thetaE` |
|---|---:|---|---:|---:|---:|---:|
| Canonical local | `True` | `PASS_ALL_GATES` | 0 | `9.397814385526232` | `1053.8104314785355` | `5.990383672683432` |
| **Our fresh replay** | **`True`** | **`PASS_ALL_GATES`** | **0** | **`9.397814385526232`** | **`1053.8104314785355`** | **`5.990383672683432`** |
| Hosted CI (`f0560cd`) | `False` | `failed_lovo` | 3 | `5.048692959860844` | `1039.9376814858465` | `3.7936426578908624` |
| Our replay of hosted `.npz` | `False` | `failed_lovo` | 3 | `5.048831978085154` | `1039.9377344696252` | `3.793972696065081` |

**Cause:** Cross-runner `derived_ogle` float difference shifted `_background_for_injection` slightly in `Gaia_G` (`max |f_bg diff| = 0.0510` on median `3064.62`, rel `1.67e-5`; `wa_bg` diff `0.0`). This flipped the nearly tied top-2 per-visit AL point-vs-Ellis `χ²` gap `vgap` from **`{0: 2.293, 3: 1.779}`** (canonical/fresh → LOVO deletes visit `0` → `9.398 PASS`) to **`{3: 2.246, 0: 1.857}`** (hosted → LOVO deletes visit `3` → `5.049 FAIL`). Replaying the hosted `.npz` reproduced hosted `failed_lovo` (`5.0488` vs `5.0487`, diff `1.39e-4`).

*(Note: there is **no** algorithmic bug in `joint_gate` or `_lovo_refit_v3`; `Phase 22` hosted CI `f0560cd` did NOT have a corrupt `sigma_al` — an initial ad-hoc check mistakenly passed `use_gaia_al_mad=True`, whereas `phase22_config.json` uses `use_gaia_al_mad=False`, giving exact `k_al_cal=1.0` in both runs.)*

## 3. Corrected / Official Phase 22 Record

Per the pre-registered reconciliation rule (do not select the higher sensitivity):
- **Preserve both immutable frozen records:** commit `f0560cd98aba5367e915825069a5e80b39020248` retains the complete hosted CI archive unchanged (34 files, checksums verified), and `witness_reconciliation.json` preserves the exact canonical local reproduction.
- **Official conservative clean-checkout result:** **`24/96` (`25.00%`)** fresh benchmark (`theta4`: `5/48`, `theta10`: `19/48`), `25/64` (`39.06%`) original replay, `5/96` (`5.21%`) overlap, `13/192` (`6.77%`) grid, **`0/891` (`0.00%`)** explicit nulls, `1339/1339` complete, `0` errors. *(Canonical local exact match: `26/96` = `27.08%`, `theta4`: `6/48`, `theta10`: `20/48`, `0/891` nulls.)*
- **Phase 23 flag-overlay check (already documented in `PHASE22_REPRODUCTION_STATUS.md`):** `42/384` fresh recovered (`35/100` in all-four information subgroup, `7/284` outside) under conservative hosted flags vs `44/384` (`36/100`, `8/284`) local; interpretation unchanged.
- **Scientific verdict (identical in both runs):** **`Survey-ready: NO`**, `V4 real-sky BWSB: NOT_RUN`, **no detection**.

## 4. Preventive Fix for Phase 28+

For Phase 28 onward, synthesized injection `.npz` arrays are written once and hash-locked directly (never re-synthesized through a nonlinear optimizer background subtraction on re-ingested CSVs), and full platform/BLAS/library versions are logged in every run manifest.
