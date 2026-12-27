# Phase 13b: prospective pilot and new-injection transfer
28 December 2026 | Unreviewed. Companion to [corrective audit](Phase13b_Corrective_Audit.md).

## Acquisition and coverage
F33–F36 selection: **32/32** planned targets, 10 paired epoch products, 10 ingestion-ok cadences, 10 simulation cadences. The identical aborted catalogue queries were retried once, without source or field replacement. Missing products are not negatives. Selection and injection namespace fixed in [FRESH_LOCK.md](../03_validation/phase13b/FRESH_LOCK.md).
The first five new cadences returned 7/15 corrected Ellis recoveries versus 5/15 P12b, with 0/55 non-Ellis flags (70 events). First-batch draw and score evidence retained separately before any extension.

## Results
| Cohort | Cadences | Events | P12b Ellis | P13b Ellis | P13b non-Ellis | Errors / unevaluable |
|---|---:|---:|---:|---:|---:|---:|
| F33–F36 new fields | 10 | 140 | 9/30 | 13/30 | 0/110 | 0 / 0 |
| F25–F32 new injections on archived cadences | 16 | 224 | 4/48 | 5/48 | 0/176 | 0 / 0 |

Strict complete-ablation recovery was 13/30 and 5/48, respectively. 10 actual new sources scored, 0 flags; they are unlabeled, not true negatives.
Paired source-cluster bootstrap: new fields +13.33 percentage points (95% CI +3.33 to +23.33); archived cadence transfer +2.08 pp (95% CI +0.00 to +6.25).

![Transfer recovery](phase13b/Phase13b_Prospective_Recovery.png)

## Scope and decision
The F25–F32 archived-cadence transfer used 16 previously real-scored but previously unsimulated cadences, fixed two lowest random_index per field and fresh locked injection seeds. AP XP absent in the archived hunt catalogue, so the original Galactic and stellar-radius fallback prior was used; it is not directly the same sample as the F13–F24 validation. It does not constitute new sky observations.
**NO-GO for scale-up.** Positive point estimates and zero false flags are encouraging, but the small source-cluster sample, missing acquisition, and/or confidence interval including zero prevent a survey-scale decision. The combined or per-event zero flag counts do not establish an unbiased Gaia population false-positive rate. No wormhole discovery is claimed.

## Reproduction
Use v0.13.0 prerequisite archives, Phase 13b code and the new transfer/fresh evidence ZIPs. The archives retain Gaia DataLink catalogue, raw epoch products, derived tables, injection draws and NPZ arrays, per-transit predictions, optimizer results, score shards and acquisitions/logs. Verify SHA-256 manifests before extraction. Run phase13b_verify_new.py to reconstruct completed injections and check held-out prediction arithmetic. Use phase13b_fresh_real.py for unlabeled real scoring; remaining requests can be resumed using phase13b_acquire.py and phase13b_extend_fresh.py without replacing existing draws.

Data credit: ESA/Gaia/DPAC.
