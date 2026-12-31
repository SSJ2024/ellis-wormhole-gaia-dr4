# Phase 33 — closure and handover

Phase 33 is complete within the frozen protocol. No further batch can reach the 2,995 combined-sample goal under the existing cap without changing preregistered scope after outcomes.

## Final ledger

- Domain: northern b=+14°, l=41°–79°, parent 40°≤l≤80°, 13.6°≤b≤14.4°, declination >+10°; ZTF DR zg/zr/zi plus Gaia DR4.
- Enrolled 1,160; Gaia AL/G 1,160/1,160; ZTF exact-object clean 1,153/1,160, seven no-match, zero transport errors.
- 9,480 unique joint-rich windows; 18,942 band-window jobs (zg 9,131; zr 8,686; zi 1,125).
- 1,023/1,023 cadence-qualified stars fully scored; 2,235/2,235 full-curve jobs and 18,942/18,942 windows completed; zero errors or flags.
- 137/1,160 sealed; no detector scores were opened for those sources.
- Stage C: 117/144 non-ideal Ellis-like cases found, 27 missed; 0/112 negative-control false alarms; 4/4 ideal Ellis controls; 0/260 errors. Gate passed before Stage D.
- Real result: 0/1,023 Phase 33; 0/1,235 combined with the 0/212 Phase 31/32 baseline.
- Cap ceiling: 2,900 enrollments minus 137 sealed = 2,763 maximum complete Phase 33 stars; with 212 baseline, 2,975 maximum combined, below 2,995.
- Phase 32 sealed 63/160 and Phase 30/31 sealed 5/120 remain sealed. RUWE, NSS multiplicity, and astrometric-excess remain distinct and non-gating.

## Acquisition repair

Direct ZTF CGI initially yielded only 48/100 clean sources, 51/100 transport errors, and 0 qualifying zi windows. A separate retry stopped on shell parsing before transport ran. The workflow logic was moved into a tested Python checkpoint helper. Normal ZTF acquisition then used indexed IRSA HATS/parquet with bounded exact-object recovery; Gaia AL/G epochs were batched. Commissioning recovered to 99/100 clean ZTF sources with zero HTTP errors and passed the unchanged blind gate. Expansion reached 1,153/1,160 clean matches. Seven no-matches and cadence insufficiency account for sealing; thresholds did not change.

## Published evidence

The Phase 33 tree holds protocol, run locks, raw receipt inventories, checksums, scores, arrays, logs, diagnostics, and progress. Each of 12 successful runs has non-empty result and sealed artifacts; the release workflow packages them as run-specific archives, plus tracked results/provenance, source/workflows, report, progress, summary SVG, artifact inventory, and verified SHA256 manifest. The commissioning archive contains synthetic arrays and scores.

Any attempt to exceed the 2,975 combined cap must begin with a new preregistered phase that fixes its domain, sample size, analysis plan, and thresholds before acquiring or scoring real data. Do not reopen sealed stars or tune Detector v5 based on this search.

See [REPORT.md](REPORT.md), [PROTOCOL.md](PROTOCOL.md), and [PROGRESS_SUMMARY.json](expansion/PROGRESS_SUMMARY.json).
