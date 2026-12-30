# Phase 33 — commissioning checkpoint (NOT COMPLETE)
**Survey-ready NO. Detection claim FALSE. No Phase 33 real-sky search performed.** Previous explicit real-sky null remains 0/212 isolated stars (115 ASAS-SN/Gaia, 97 ZTF/Gaia); exact 95% one-sided IID bound 1.4031% on the selected search domain. This is not a wormhole abundance bound.

## Verified ancestry
Main f1941000c9ae5240fc7c82dfcd21ffd9ce8c5794 (PR #26; v0.32.0 tag on merge), PR #25 (v0.31.0). Release listing: v0.32.0 18 assets and v0.31.0 14 assets; local archive manifests verified. Release-asset workflow retained. Phase 31 real 0/115, frozen bright simulated 27/32, 0/76 false alarms. Phase 32 frozen bright simulated 31/32, 0/76 false alarms, real 0/97 stars, 0/233 curves, 0/1375 window-bands. Phase 33 protocol committed at 623a544 before new data; cohort lock at 72ea64e.

## Stage A complete (commissioning subset only)
100/100 enrolled across G041p14, G051p14, G061p14, G071p14 (25 each); parent counts 1420, 1269, 1217, 1155 = 5061. Historical exclusions 3969, including ALL 160 Phase 32 stars and all 120 Phase 30/31 stars, hence 63 and 5 remain sealed. 9900 fixed source-windows. RUWE>1.4: 4/100; RUWE missing: 4/100; NSS multiplicity: 5/100. Astrometric-excess classifier NOT RUN (requires evaluated real fits). No diagnostic is substituted for another or used as a selection veto. Stage A offline replay byte-identical for all lock outputs. All metadata response bytes and hashes retained.

## Stage B v1 complete — useful cadence, but the required three-band sample is absent
The completed GitHub commissioning run (`52661730119`, head `4591bc5`) restored the exact Stage A lock and archived its complete output. Verified Stage B v1 counts:
- Gaia DR4 AL and G epoch receipts: **100/100 each**, with **100/100** paired.
- ZTF clean-source status: **48/100 OK**, **1/100 NO_CLEAN_ZTF_OID**, and **51/100 HTTP/transport errors**.
- Cadence: **305** unique joint-rich windows and **599** qualifying window-band rows: **zg 298/9,900, zr 301/9,900, zi 0/9,900**. **30/100** sources have at least one qualifying band, all in zg/zr.
- Twenty-three sources had a selected zi object and **345** clean zi epochs total (15 each), but none passed the frozen per-window cadence criteria. The preregistered Stage C needs four distinct zi witnesses; it had **0/4**.

Stage C stopped before synthetic arrays were generated or any trials were scored: `BLOCKED_INSUFFICIENT_WITNESSES` (`insufficient distinct zi witnesses: 0/4`). Found/missed/false-alarm rates are **not measured**, not zero. Stage D was skipped: **0 Phase 33 real stars searched; candidate survivors not evaluated**. All 100 remain sealed. The prior real-sky null remains 0/212.

## Recovered immutable acquisition artifact
The complete-or-partial artifact for run `52661730119` was downloaded and verified (37,319,640 bytes; outer SHA256 `db886bbca50e88a5e6b458a590559909783bed4425a62b72c14b79f81ac5bf5a`). Its internal `CHECKPOINT_SHA256.txt` verified **1,552 payload files**. The exact artifact ID, digest and size are recorded in `checkpoint/commissioning_run_52661730119.json`. Stage B v1 reproduced offline: both its summary and `STAGE_B_LOCK.sha256` were byte-identical. The next commissioning run will repackage this verified v1 artifact and the fresh recovery output into repository checkpoint ZIPs.

The existing HATS indexed fallback was developed as a transport recovery for repeated CGI timeouts. The next run preserves Stage B v1 in this archive, follows [transport recovery addendum 5](TRANSPORT_ADDENDUM_5.md), reuses the exact locked Stage A cohort and prior raw receipts in a separate output, retries every incomplete exact OID through HATS, and writes a fresh Stage B lock. No source is selected using its cadence or signal outcome; the detector and every threshold remain frozen. Stage C still requires 4 distinct witnesses in each zg/zr/zi band. Stage D runs only after a complete Stage C PASS.

## Engineering checkpoint
Detector v5 and the prospective 260-trial, 112-negative-control gate are unchanged. Tests: **64/64 total passed locally** (49 prior + 15 Phase 33); clean-checkout Stage A and receipt replay pass. The regression suite explicitly checks that a missing zi band blocks the gate, that successful repeated-OID responses use the correct saved header, and that the recovery checkpoint restore/archive round-trip preserves Stage B v1. HATS is pinned to the API-verified `lsdb==0.10.4`; live HATS access remains unverified until the corrected hosted rerun. The geocentric HMJD inversion round-trips 3 dates within 0.05 seconds. No Stage C score arrays or Phase 33 real fits exist to archive yet. Do not merge or tag until Phase 33 scope and clean reproduction are complete.

The first post-v1 hosted recovery retry (`52675511319`) stopped before HATS because nested here-doc markers in the workflow were parsed incorrectly by Bash; the final archive step had the same defect. The run did not resume ZTF transport or produce new Stage B, Stage C, or Stage D measurements. `phase33_checkpoint.py` now owns verified artifact restore and checksummed archive creation, with automated regression coverage and local round-trip verification. The retry must be rerun from the same locked Stage A cohort after CI confirms the correction.

Checkpoint ZIP split files are exact consecutive pieces; reassemble with cat, verify whole ZIP and every inner file. These are repository checkpoints, not release assets. No arrays/scores/figures from nonexistent Phase33 simulation or real fits are claimed. Keep the existing release-assets workflow unchanged.
