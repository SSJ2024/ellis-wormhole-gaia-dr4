# Phase 33 Closure Reconciliation (Preserving Original Evidence)

This note reconciles Phase 33 headline counts against the verified commissioning archive and the 29 expansion batch summaries before freezing Phase 34. No Phase 33 document or lock file was modified.

- **Base commit:** `88ba15e017fa8f63365b9d33ca567db7449013ab` (merged PR #30, `v0.34.0`).
- **Commissioning batch verified once** from `03_validation/phase33/checkpoint/CURRENT_COMMISSIONING.json` (`commissioning_run_52697801601_1.zip`, run `52697801601` attempt `1`, SHA-256 verified against `checkpoint/SHA256SUMS.txt`).

## Exact Totals

| Subset | Enrolled | Qualified | Complete | Cadence-sealed | Incomplete | Full-curve jobs (eval / err) | Window-band jobs (eval / err) | Flags |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Commissioning (`52697801601`) | 100 | 79 | 79 | 21 | 0 | 173 (173 / 0) | 1,456 (1,456 / 0) | 0 |
| 29 expansion batches | 2,800 | 2,473 | 2,469 | 327 | 4 | 5,528 (5,528 / 0) | 46,010 (46,006 / 4) | 0 |
| **Phase 33 combined** | **2,900** | **2,552** | **2,548** | **348** | **4** | **5,701 (5,701 / 0)** | **47,466 (47,462 / 4)** | **0** |

## Discrepancy Reconciliation

1. **`03_validation/phase33/NEXT_STEPS.md` line 11 (`48,922` / `48,918` window jobs):**
   `46,010 + 2 × 1,456 = 48,922` (and `46,006 + 2 × 1,456 = 48,918`). This adds the commissioning batch's `1,456` window-band jobs twice. `03_validation/phase33/REPORT.md` records the reconciled values: `47,466` total, `47,462` evaluated, `4` fit errors.
2. **`AGENTS.md` (`1,023 / 1,160` fully scored):**
   An interim snapshot prior to completing Waves 2–4. Final Phase 33 counts are `2,900` enrolled, `2,548` complete, `348` cadence-sealed, and `4` incomplete qualified stars.
3. **Prior baselines & preserved seals:**
   - Phase 30/31 (Gaia + ASAS-SN V3): `115` complete, `0` candidates, `5/120` sealed (preserved).
   - Phase 32 (Gaia + ZTF DR): `97` complete, `0` candidates, `63/160` sealed (preserved).
   - Combined completed sample: `2,548 + 115 + 97 = 2,760` mixed-survey (`2,548 + 97 = 2,645` Gaia + ZTF), `0` candidates.
   - Phase 33 seals (`348` cadence-sealed) and incomplete stars (`4`) remain separate and untouched.
4. **Expansion window distribution (2,469 complete expansion stars):**
   - `22,544` distinct qualifying windows: `21,859` at `tE = 120 d`, `685` at `tE = 60 d`, `0` at `tE = 30 d`.
   - All window centres fall in `[3050, 3500]` TCB days (`3050, 3100, ..., 3500`).
5. **Commissioning Stage C scope limitation:**
   - Stage C recovered `117/144` non-ideal Ellis-like injections (`0/112` false alarms, `4/4` ideal controls, `0/260` errors) on **12 selected observing schedules** favouring 120-day windows and peaks near their centres (`±8 d`). That recovery fraction cannot be assigned to every searched star.
