# Phase 33 continuation — preserve Stage B v1 and keep the gate frozen

Current branch: `phase33-northern-bulk`; base `v0.32.0`. Phase 33 is NOT COMPLETE. Read `PROTOCOL.md`, `REPORT.md`, `TRANSPORT_ADDENDUM_4.md`, and `TRANSPORT_ADDENDUM_5.md`. Survey-ready NO; no discovery claim. Prior explicit real null remains 0/212. All Phase 30/31/32 sealed stars remain sealed.

## Current recovery checkpoint

See `TRANSPORT_ADDENDUM_6.md` for the terminal run 52677164728 and the independent HATS correction. Both artifacts were verified; the remote archive push failed. The local two-source pilot passed (6/6 and 2/2 light curves, 2,529 and 1,854 epochs); the hosted workflow repeats this pilot before bulk recovery. No Stage C trials or Phase 33 real-sky scores have been produced. Do not interpret successful transport alone as a scientific gate pass.

## Workflow correction before retry

Hosted recovery run `52675511319` failed in checkpoint restore before installing or calling HATS. The YAML-embedded nested shell here-doc markers were indented incorrectly; the always-run archive step had the same shell syntax failure. It generated no new transport, Stage B, simulated, or real-sky measurements. The checked-in fix moves restore/archive logic into `02_code/phase33_checkpoint.py`. Its local round-trip verifies the full prior manifest, Stage A lock, v1 preservation, recovery-copy cleanup, archive ZIPs, pointer, and SHA256 manifest. On the next branch update, confirm checkpoint restore and `phase33-checks` pass before interpreting any ZTF recovery results. If HATS still returns no zi witnesses, retain `BLOCKED_INSUFFICIENT_WITNESSES`; do not score simulations or search real stars.

## Verified hosted Stage B v1 checkpoint

Run `52661730119` finished. Its full artifact was downloaded and verified; artifact ID, size, and outer SHA256 are recorded in `checkpoint/commissioning_run_52661730119.json`. All 1,552 payload files pass `CHECKPOINT_SHA256.txt`. Stage B v1 reproduced offline byte-identically. The HATS-enabled workflow downloads this artifact by run ID, repackages the immutable v1 output, then creates a separate recovery workspace; it commits both archive ZIPs and their SHA256 manifest to the PR branch. Exact results are in `REPORT.md`: Gaia AL+G 100/100, ZTF `48/100` clean source statuses, `51/100` transport errors, `30/100` cadence-qualified stars, `599` band-windows (`298 zg`, `301 zr`, `0 zi`); Stage C blocked at `zi 0/4`. No trial was scored and Stage D did not run.

## Transport-only recovery

1. Do not modify the archived Stage B v1 outputs or lock. The next hosted run extracts its artifact to a working copy, verifies `CHECKPOINT_SHA256.txt` and `STAGE_A_LOCK.sha256`, preserves its raw parents, and removes only Stage B derived files/locks from the working copy.
2. Resume all 100 original locked IDs with a unique run label. Existing valid Gaia/ZTF receipts are reused. Every incomplete ZTF source is retried by exact TAP object IDs plus independently reconciled COUNT, then repeated-OID CGI and indexed IRSA DR24 HATS (`lsdb==0.10.4`) as registered in addenda 4 and 5. The fallback must reject foreign/duplicate IDs and retain raw parents, HMJD conversion provenance, child views, and hashes. Do not use measured values or cadence outcomes to choose sources.
3. Recompute Stage B under a fresh lock with the original thresholds. Stage C requires 12 distinct timing witnesses, four each for `zg`, `zr`, and `zi`; if unavailable, stop before arrays/trials. If eligible, verify all synthetic arrays and draws are locked before scoring. Report found/missed/false alarms for every subset only if they were actually scored. Run Stage D once only after full preregistered Stage C PASS.
4. If Stage C passes and Stage D completes, follow `PROTOCOL.md` to extend the immutable northern enrollment in chunks toward 1,000 fully searched stars, then 2,995. Do not count enrolled or cadence-only stars as searched; preserve each chunk lock and report accepted, unknown, failed, and fully evaluated denominators. Keep all three multiplicity diagnostics separate. No south-b=-14 fields, no sealed legacy stars, no replacements after outcomes.
5. Preserve every run artifact, raw response, score, array, fit, figure, config, log and checksum. Update README/CHANGELOG/AGENTS. Run the full repository regression suite and clean-checkout reproduction. Merge/tag/release only after the full scientific scope and CI pass; otherwise leave an honest resumable checkpoint and no `v0.33.0` tag.

