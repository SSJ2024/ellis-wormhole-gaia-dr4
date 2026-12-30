# Phase 33 continuation — DO NOT restart Phase 32 or change the gate
Current branch: phase33-northern-bulk. Base v0.32.0; Phase33 is NOT COMPLETE. Read PROTOCOL.md, TRANSPORT_ADDENDUM*.md, REPORT.md and checkpoint/partial_transport_summary.json. All older seals remain unchanged. No candidate discovery. Combined searched N=212, zero survivors. The N=1000 and N=2995 milestones require respectively 788 and 2783 additional unique *fully evaluated* isolated stars, not mere enrollment.

1. Inspect the open Phase33 PR and Actions run "Phase 33 sealed commissioning acquisition and validation". Do not push a new PR commit while its commissioning job is still running; synchronize triggers the workflow again. If it produced an artifact, download it, verify CHECKPOINT_SHA256.txt, verify roots and exact cohort, ingest the newest artifact rather than replaying already completed receipt or fit jobs. A workflow run is neither a result nor a release. A failed/timeout run yields an artifact when possible; recover that before retry. If an artifact expires, restore the checked-in checkpoint below.
2. Clean checkout the Phase33 branch. Restore the exact checkpoint from repo root:

       cd 03_validation/phase33/checkpoint
       sha256sum -c SHA256SUMS.txt
       cat commissioning_checkpoint.zip.part-* > /tmp/commissioning_checkpoint.zip
       (cd /tmp && sha256sum -c "$OLDPWD/commissioning_zip_sha256.txt")
       mkdir -p ../commissioning
       unzip -q /tmp/commissioning_checkpoint.zip -d ../commissioning
       cd ../commissioning
       sha256sum -c CHECKPOINT_SHA256.txt STAGE_A_LOCK.sha256
       cd ../../..

3. Resume without re-enrolling. Set threads to one, unique round label per new attempt. Two-ID Gaia bulk validated; IRSA single-cone rows+count works but repeated-ID endpoint still times out in this environment; use public archived/HATS/parquet access if required, recording any transport-only changes and preserving all exact IDs and light-curve completeness. Do not convert timeout to NO_MATCH. Never select targets on signal values.

       export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
       OUT=03_validation/phase33/commissioning
       python -u 02_code/phase33_resume_transport.py --out "$OUT" --round resume_01 --workers 4
       python -u 02_code/phase33_stage_b.py --out "$OUT" --receipts-only --offline
       python -u 02_code/phase33_sim_gate.py --out "$OUT" --workers 8
       # Check summary.json: PASS only. Script also re-verifies hashes and gate.
       python -u 02_code/phase33_real_search.py --out "$OUT" --gate-root "$OUT" --workers 8

   If gate is blocked/FAIL do not run real search. If access unknowns remain before Stage B lock, preserve them and retry in a fresh round; a partial pilot (--limit) cannot form that lock. Never overwrite a Stage B/SIM/real lock after scoring. Stage D resumes cached jobs only; report errors, flags including incomplete sources, and all three separate diagnostics. Any survivor is unexplained only and needs independent follow-up.
4. Only after Stage C PASS and commissioning real jobs evaluated, extend wave 0 to 145 per field in exact prior hash prefixes, then waves 1–4. Run Stage A with --extension --wave N --out <wave_dir> --commissioning-lock "$OUT/cohort_lock.csv" (required for wave 0); freeze all wave and chunk cohort/window locks before epoch access. Use python 02_code/phase33_batches.py split --wave <wave_dir> --dest <batch_root> to split wave rows in locked order into <=100-ID chunks, retaining parent lock hash and exact subset. Run transport, cadence, and conditional Stage D with the commissioning gate-root. No sealed prior sources, no replacement based on outcomes. Stop and investigate candidate flags; count distinct fully evaluated sources across disjoint chunks only (python 02_code/phase33_batches.py aggregate <commissioning_root> <chunk_roots...> --output aggregate.json). Report actual yield and accepted/unknown/failed denominators. If 2900 additional enrolled cannot yield combined 2995 complete searched, report shortage and propose preregistered additional fields rather than changing these fields/rules.
5. Preserve raw/provenance, per-injection/per-source scores, fit/light-curve arrays, figures, environment/configs and logs in checksummed archives. Update README, CHANGELOG, AGENTS; run 56 regression tests and clean-checkout archive replay. Complete release only once scope is addressed and CI passes, merge PR, tag merge commit, let existing release-assets.yml attach and verify assets. Do NOT tag a partial result as v0.33.0.
