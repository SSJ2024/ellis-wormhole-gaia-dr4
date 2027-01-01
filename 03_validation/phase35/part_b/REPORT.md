# Phase 35 Part B Report — Prospective Northern Gaia DR4 + ZTF DR Completion Search

**Scientific conclusion: EXPLICIT NULL — `0` passing real astronomical candidates across `474` newly completed stars (`9,824/9,825` evaluated jobs, `1` errored job, `0` outstanding jobs).**  
**Detection claim: FALSE. Survey-ready: FALSE.**  
**All three reporting populations crossed `2,995` unique completed stars with `0` flags** (Primary same-20-cone total: **`3,022`**). Do **not** interpret `1 - 0.05^(1/N)` as a physical wormhole abundance limit or survey-readiness proof.

- **PR #33** (stacked on open [PR #32](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/pull/32) ← open [PR #31](https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/pull/31)): https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/pull/33
- **GitHub Actions run (`9/9` jobs `success`):** https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/actions/runs/53136371237
- **Frozen protocol:** [PROTOCOL.md](PROTOCOL.md) | **Detector:** unchanged `phase30_detector.screen_joint_v5`, `phase22_config.json`, `delta_chi2_min = 25.0`.

## 1. Real-Sky Outcome & Reporting Populations

> **Evidence class:** This report presents **new real-sky observations only** (`540` newly enrolled stars strictly disjoint from all `6,869` excluded historical IDs). Phase 33 (`2,900` enrolled, `2,548` complete, `348` cadence-sealed, `4` incomplete) and all older seals (`5/120` P30/31, `63/160` P32) remain closed and untouched. No simulation or Part A injection is counted as a searched star.

| Reporting Population | Complete Stars | Cones | Flags | Reached `2,995`? | One-Sided 95% UB (IID, `ρ=0`)* | Kish UB (`ρ=0.05`) | Kish UB (`ρ=0.10`) | Kish UB (`ρ=0.25`) | Kish UB (`ρ=1.0`) | Equal-Cluster `K`-Cone UB |
| --- | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Phase 35 Part B alone** | **474** | 20 | `0` | — | `0.630%` | `1.356%` | `2.077%` | `4.207%` | `14.184%` | `13.911%` |
| **Primary:** P33 + P35 Part B (same 20 cones) | **3,022** | 20 | `0` | **Yes** (`+27`) | **`0.0991%`** | `0.855%` | `1.605%` | `3.821%` | `14.175%` | `13.911%` |
| **Secondary:** all Gaia + ZTF (incl. P32†) | **3,119** | 24 | `0` | **Yes** (`+124`) | `0.0960%` | `0.810%` | `1.520%` | `3.617%` | `13.452%` | `11.735%` |
| **Descriptive:** all surveys (incl. ASAS-SN) | **3,234** | 28 | `0` | **Yes** (`+239`) | `0.0926%` | — | — | — | — | — |

\*Strictly the one-sided 95% upper bound `1 - 0.05^(1/N)` on the **selected-star flag probability** under independent, equal-probability trials (`ρ = 0`). **An all-zero bootstrap cannot estimate shared-field dependence**; the Kish design-effect columns (`DEFF(ρ) = 1 + (m_w − 1)ρ`, `N_eff = N / DEFF(ρ)`) quantify sensitivity across assumed within-field correlation `ρ` (full grid: [results/shared_field_sensitivity.csv](results/shared_field_sensitivity.csv)).  
†Phase 32 adds `97` complete stars across `4` other cones (`G040p14=37`, `G060p14=40`, `G040m14=12`, `G060m14=8`, including `20` negative-`b` stars).

![Phase 35 Part B per-field outcome and shared-field dependence sensitivity](results/part_b_summary.png)

## 2. Enrollment, Batch Execution, Coverage & Denominators

- **Stage A enrollment:** `20/20` fields `OK`, **`540/540` enrolled** (`27`/field, `0` shortfalls), `53,460` windows locked (`WINDOWS_99`). Parent dispositions: `ENROLLED=540`, `HISTORICAL_EXCLUDED=2,900` (exact Phase 33 total in these 20 cones), `CROWDING_FAIL=436`, `PM_UNKNOWN_OR_GT50=1,121`, `FLAGS_UNKNOWN=1`, `NOT_CHECKED=20,208`.
- **Historical exclusions verified:** **`6,869`** exact IDs (`3,809` pre-P32 + `160` P32 + `100` P33 commissioning + `2,800` P33 expansion), SHA-256 `223d1e0a495d3152201d130bfcd3b86bae7a05c382422088b9cf4f81277f3f08`. Zero overlap verified in Stage A and in every batch's `GATE_APPLICABILITY.json`.
- **Gate applicability (`6/6` batches):** Phase 33 commissioning archive (`commissioning_run_52697801601_1.zip`) re-verified before unsealing every batch; `applicable=True`, `supported_bands=['zg','zr','zi']`, `windows_99_exact_match=True`, frozen code/config SHA-256 unchanged.
- **Outcomes by batch:**

| Batch | Enrolled | Qualified | Complete | Cadence-Sealed | Incomplete | Jobs | Errors | Flags | Stop Triggered? |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `batch_000` | 100 | 82 | 82 | 18 | 0 | 1,652 | 0 | 0 | No |
| `batch_001` | 100 | 91 | 91 | 9 | 0 | 1,949 | 0 | 0 | No |
| `batch_002` | 100 | 87 | 87 | 13 | 0 | 1,936 | 0 | 0 | No |
| `batch_003` | 100 | 83 | 82 | 17 | 1 | 1,463 | 1 | 0 | No |
| `batch_004` | 100 | 93 | 93 | 7 | 0 | 1,957 | 0 | 0 | No |
| `batch_005` | 40 | 39 | 39 | 1 | 0 | 868 | 0 | 0 | No |
| **Total** | **540** | **475** | **474** | **65** | **1** | **9,825** | **1** | **0** | **No** |

- **Exact single errored job (not replaced, not counted as complete):** `G067p14 2093764984501311232`, `ztf_oid=1726208200001234`, `zr`, `WINDOW_3TE t0=3500 tE=120` → `loader_error:insufficient epochs in JointData` (`0` flags on its evaluated jobs).
- **Sensitivity benchmark coverage:** **`474/474`** completed Part B stars carry at least one qualifying `tE = 120 d` window centred in `TCB 3050–3500` (~May 2018 – August 2019). Per-field breakdown (Part B complete/sealed/incomplete + Phase 33 complete + Primary total): [results/by_field_summary.csv](results/by_field_summary.csv). Note that a fully scored star does **not** imply uniform sensitivity at every peak time (`t0`) or duration (`tE`) — earlier epochs (`TCB < 2500`) and short events (`tE = 30 d`) remain poorly constrained by cadence.
- **Non-gating diagnostics (no veto):** `ruwe_gt_1p4 = 13`, `ruwe_unknown = 21`, `nss_multiplicity = 20`, `phase31_binary_excess = 18` (Stage A enrolled counts: `n_ruwe_gt_1p4 = 21`, `ruwe_missing = 27`, `n_nss_multiplicity = 25`).

## 3. Rejection-Stage Breakdown (All `9,824` Evaluated Jobs)

- Initial cuts: `8,530` `failed_joint_epoch_evidence`, `945` `failed_joint_point`.
- Downstream anti-confound gates (`349` jobs passed both initial cuts): `120` `failed_point_trend_equal`, `82` `failed_in_event_chi2`, `43` `failed_wing_coverage`, `37` `failed_ground_single_night`, `22` `failed_competitor_smooth_bump_dip_tied`, `16` `failed_point_trend_bic`, `13` `failed_cv_null`, `9` `failed_channel_noncontradiction`, `5` `failed_competitor_spline_null`, `1` `failed_cv_point`, `1` `failed_lovo`.
- Highest-`dchi2_joint_point` evaluated jobs (`G055p14 4536992383923803392 zr FULL`: `+635.88`; `G055p14 4536994376788775808 zr FULL`: `+522.45`; `G057p14 4538700475238718848 zr FULL`: `+456.54`) were all rejected cleanly at `failed_in_event_chi2`.

## 4. Provenance, Compute, Checksums & Durable Artifacts

- **Exact GH Actions wall/runner timing (`run 53136371237`):** `gate` `40 s`, `stage_a` `18.47 min`, `batch_000` `44.30 min`, `batch_001` `70.80 min`, `batch_002` `61.63 min`, `batch_003` `38.00 min`, `batch_004` `42.18 min`, `batch_005` `15.48 min`, `reduce` `1.18 min`. **Total runner-minutes:** `292.72 min` (`4.88` runner-hr); **end-to-end wall:** `293.08 min` (`12:09:16Z`–`17:02:21Z`).
- **SHA-256 digests (all verified `OK`):**
  - `STAGE_A_LOCK.sha256`: `0815feb2ab9ecb6f43e9a1a827be4cc8df1accdd9e9eacc1895e19eb2fc5e294`
  - `OUTPUT_MANIFEST.sha256` (`119` files verified): `51ee8400cc88a92d64ce2689371975349f3c0ccdda90a2949c20607b4b35d9ab`
  - `RESULTS_SHA256SUMS.txt`: `5f6c54dbea7f5f52692d63ad9a5d04ec9423ce04353a625f3fb26047cdfac308`
  - [SHA256SUMS_PRE_RUN.txt](SHA256SUMS_PRE_RUN.txt) unchanged (`OK`).
- **Durable 90-day GitHub Actions artifacts (full raw Gaia/ZTF receipts, `.npz` fits, records, logs):**
  - `phase35b-stage-a-53136371237` (`18400014898`, `6.4 MB`)
  - `phase35b-batch_000-53136371237` (`18403795273`, `46.6 MB`)
  - `phase35b-batch_001-53136371237` (`18405284329`, `50.3 MB`)
  - `phase35b-batch_002-53136371237` (`18409660602`, `47.3 MB`)
  - `phase35b-batch_003-53136371237` (`18410957102`, `40.5 MB`)
  - `phase35b-batch_004-53136371237` (`18413920008`, `47.2 MB`)
  - `phase35b-batch_005-53136371237` (`18412999091`, `19.1 MB`)
  - `phase35b-final-results-53136371237` (`18413348081`, `15.3 MB`)

## 5. Scientific Caveats & Next Step

- **Explicit limitations:** `3,022` complete stars in `20` clustered northern cones (`b = +14°`, `l = 41°–79°`) do **not** establish a physical wormhole abundance limit, rare-event specificity, or survey readiness. Under worst-case complete within-field correlation (`ρ = 1.0`), the 95% upper bound relaxes from `0.0991%` to **`14.17%`** (equal-cluster `K = 20`: `13.91%`). Sensitivity applies primarily to bright unblended late-mission events (`tE ~ 120 d`, `TCB 3050–3500`, ~May 2018–August 2019).
- **Recommended next action:** Review and sequentially merge PR #31 → PR #32 → PR #33 to archive this verified `3,022`-star primary northern null cleanly (`3,119` Gaia+ZTF, `3,234` all-survey). Do **not** expand further in the same 20 northern cones — any future science phase should instead diversify into **new independent sky cones** (reducing shared-field dependence `N_eff`) and/or **earlier-epoch optical coverage** (`TCB < 2500`) under a separately preregistered and approved protocol.
