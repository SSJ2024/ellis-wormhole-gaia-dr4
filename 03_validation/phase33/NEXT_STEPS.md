# Phase 33 — closure and handover

Phase 33 is closed at the frozen 2,900-enrolment cap. The existing protocol cannot reach the 2,995 target without changing the cohort after outcomes.

## Final ledger

- Domain: 20 northern cones at b=+14°, l=41°–79°; parent l=40°–80°, b=13.6°–14.4°, declination >+10°; ZTF DR zg/zr/zi plus Gaia DR4.
- Enrolled: 2,900. Final Gaia AL receipts 2,899/2,900, G 2,895/2,900, both 2,894/2,900. ZTF clean exact-object data 2,860/2,900; 40 no-match; 0 transport errors during successful bulk acquisition.
- Locked: 23,295 unique joint-rich windows and 47,466 window-band jobs (zg 22,540; zr 21,718; zi 3,208).
- Qualified: 2,552. Fully scored: 2,548. Cadence-sealed: 348. Four qualified stars were incomplete after window-fit errors; keep these separate from cadence-sealed stars.
- Scoring jobs: 5,701/5,701 full-curve jobs evaluated without errors; 48,922 window jobs, 48,918 evaluated and four with fit errors. No detector flags among completed jobs.
- Blind Stage C passed before real scoring: 117/144 non-ideal Ellis-like injections found, 27 missed; 0/112 negative-control false alarms; 4/4 ideal controls found; 0/260 errors.
- Real result: 0/2,548 fully scored Phase 33 stars and 0/2,760 combined with the Phase 30/31/32 baseline of 212.
- The enrollment cap is exhausted; the completed combined sample is 235 below 2,995. Survey-ready: NO. No candidate or discovery claim.
- Phase 32 sealed 63/160 and Phase 30/31 sealed 5/120 remain sealed. RUWE, NSS multiplicity, and astrometric-excess remain distinct and non-gating; all_source_flags and nss_multiplicity queries stay split.

## Acquisition repair

The initial per-object ZTF CGI route returned 48/100 clean sources with 51 transport errors and one no-match. A separate shell heredoc parse failure stopped one retry before acquisition. Routine ZTF acquisition moved to indexed IRSA HATS/parquet with bounded exact-object recovery. Gaia AL/G epochs use batched DataLink. Successful commissioning recovered 99/100 clean ZTF objects with 0 HTTP errors, 723 joint-rich windows, and 79 qualified stars. Expansion reached 2,860/2,900 clean ZTF matches. No cadence or detector thresholds changed.

## Publication

The source tree holds batch locks, receipt inventories, raw scores, arrays, diagnostics, logs, and SHA-256 manifests. Release packaging covers the tracked Phase 33 tree, source/workflows, report, progress ledger, figure, checksums, and all 30 successful workflow runs. Each run has at least two live, non-empty evidence artifacts; the release workflow checks uploaded asset sizes through GitHub API.

A future attempt to reach N=2,995 must use a new prospective protocol. Freeze the domain, enrollment cap, analysis plan, and thresholds before acquisition. Do not reopen sealed stars or tune Detector v5 based on this search.

See [REPORT.md](REPORT.md), [PROTOCOL.md](PROTOCOL.md), and [PROGRESS_SUMMARY.json](expansion/PROGRESS_SUMMARY.json).
