# Phase 24 — independent archival follow-up (real sky; exploratory)

**Result: no independently corroborated unexplained anomaly. Survey-ready NO.** This is not a new detector validation or real-sky v4 deployment. The real historical queue is fixed from Phase 23. The Phase 21 real-sky result remains 0/613 primary and 0/884 extended; Phase 22 v4 real BWSB was NOT RUN. No detection claimed.

## Before looking at new observations

- [Protocol](PROTOCOL.md) was committed at `3e36613987aa29dbdcd52aee2f5d39bf9526d150` before new searches. [VIRAC2 and metadata-pilot addendum](VIRAC2_AND_PILOT_ADDENDUM.md) was committed at `d127f6e4de40360848d60e8e3c53950e856ce2d9` after examining public table schema, before examining target rows. No detector threshold or ranking changed.
- All 20 historical rejects, including the 15 primary-cohort members, were kept in the original order. Identifiers are strings. Every target got ZTF and accepted-catalogue VIRAC2 1-arcsec and 2-arcsec queries. Proper-motion metadata was obtained from Gaia DR4 for all 20. Coordinates and independent-instrument identity are provisional in crowded fields.
- A fitted t0 ± tE is not a confirmed event; the conservative inner window excludes a day at both edges. The coverage rule requires 12 distinct clean in-window nights, 3 on either side of the center (one-day separation), 10 outside nights, one band, unique positional match. No anomaly statistic or fit was computed.

## Real-sky archival findings, not sensitivity

| Result | Sources (of 20) |
|---|---:|
| Published conventional model with independent Spitzer data | 2 |
| No such published conventional model verified by bounded search | 18 |
| ZTF: positional match but insufficient coverage | 3 |
| ZTF: ambiguous match | 1 |
| ZTF: no match reported | 16 |
| VIRAC2: unique positional match, independent NIR epoch arrays retrieved, insufficient coverage | 8 |
| VIRAC2: ambiguous identity | 8 |
| VIRAC2: no match reported | 3 |
| VIRAC2: one of the two cone requests failed (HTTP 503) | 1 |
| Meets frozen ZTF/VIRAC2 independent photometry coverage rule | **0** |

ZTF queries succeeded for 20/20; both ESO cone queries succeeded for 19/20. These categories overlap across instruments, so do not sum the instrument rows together. No eligible coverage, even provisionally, under the frozen rule. No-match means query returned no catalogue object, not absence of observations at the position. Insufficient coverage is not an astrophysical ruling-out. Figure zero bars include sources for which a unique usable counterpart did not exist; see the per-source statuses to distinguish missing results from genuine zeros.

Rank 13 (OGLE-2016-BLG-0167, Gaia 4055650824915047424) had the strongest VIRAC2 coverage: Ks 9 clean in-window distinct nights, 6 before and 3 after center, 80 outside. This is still below 12; no fit was opened and no threshold changed. Rank 15 failed the 2-arcsec ESO request. The eight unique VIRAC2 sources have all returned photometric *and astrometric* LC columns preserved (40 bands); the latter must not be interpreted as evidence of an astrometric wobble without systematic calibration and identity checking.

![Independent coverage](results/coverage_nights.png)

### Actual independent published evidence

- Rank 5, **OGLE-2015-BLG-0196**: Han et al., ApJ 834:82 (2017), [DOI](https://doi.org/10.3847/1538-4357/834/1/82). Conventional binary M-dwarf lens with ground parallax independently corroborated by Spitzer. Exact event alias and published coordinates match the queue. The OSU [2015 campaign archive](https://www.astronomy.ohio-state.edu/Spitzer2015/) delivered three public reductions successfully: 66 rows per reduction, 36 distinct approximate nights, all after the old fitted center and inside its full window. They are reductions of the same observations, not 198 independent measurements; time labels differ by at most ~0.001333 day. The data describe a previously published conventional lens, **not our detection**. No new fit.
- Rank 10, **OGLE-2017-BLG-0329** (KMT-2017-BLG-1105): Han et al., ApJ 859:82 (2018), [DOI](https://doi.org/10.3847/1538-4357/aabd87). A published binary lens with parallax constrained by Spitzer; matching exact event and coordinates. A guessed OSU 2017 index returned HTTP 404; no new arrays acquired for this event. Published independent data evidence only.
- Rank 16, GD1342.05.1150: Mróz et al., ApJS 249:16 (2020), [DOI](https://doi.org/10.3847/1538-4365/ab9366), Table B2 lists a possible event (same OGLE survey; no fitted parameters for this source). Not independent confirmation or a published conventional fit.
- For 17 other rows no exact event-specific analysis with independently supported conventional fit was identified in the bounded searches. The search receipts include returned URLs; similar names do not prove identity (e.g. KMT-2016-BLG-1425 is not OGLE-2016-BLG-1425).

![Published conventional binary lens: raw Spitzer reduction](results/spitzer_binary_example.png)

**Working disposition**: 2 published conventional explanations; 18 unresolved/not independently confirmable from the evidence acquired here. This does not exclude all possible exotic models; it is a reason not to promote either published binary as a new anomaly. The other 18 are not candidates under a detector gate.

## Archive access and prospective dimming-inclusive cohort

- ZTF: public [IRSA API](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html), all public bands. The data obtained for 3 unique counterparts are insufficient under the fixed coverage criterion.
- VVV/VIRAC2: actual public [ESO catalogue service](https://archive.eso.org/tap_cat/sync); verified table names `safcat.VVVX_VIRAC_V2_SOURCES`, `safcat.VVVX_VIRAC_V2_LC`, and `safcat.VVVX_VIRAC_V2_OBS`. 2010–2019 NIR and 2-coordinate astrometry are genuinely promising for independent follow-up of *new* populations; positional crowding and sparse event-window cadence are limitations here. Rejected-source catalogue not searched.
- ASAS-SN: [Sky Patrol Python client](https://asas-sn.github.io/skypatrol/) and [public original service](https://www.astronomy.ohio-state.edu/asassn/public/) investigated from public documentation; client not installed and docs include account/token instructions, so no new catalogue requests or source arrays acquired. The 8-arcsec pixels and ~15-arcsec PSF make crowded bulge source assignment especially unreliable. NOT_TESTED at source level; not a verified access failure.
- MOA: inherited Phase 19 multiple failed bulk endpoint audit; no new MOA bulk attempt made in Phase 24. Rubin: inherited data-rights/temporal-coverage restrictions; no new request. Public Gaia DR4 microlensing collaboration event-data site was investigated as a lead but did not yield verifiable target-specific data. Do not infer independent photometry from aliases. These remain open acquisition leads.
- Gaia DR4 TAP actually served all 20 source proper motions and an `all_source_flags` schema row with epoch flags. The *prospective* pre-fixed two-field metadata witness, with 50 rows per field requested (RA/Dec 270,-29 and 270,-15, G 12–18, both epoch availability flags), returned HTTP 503 for **both queries**. No new cohort is enrolled; no epoch data downloaded or inspected. Do not infer lack of Gaia coverage from service errors. No new detector threshold or new blind injections.

## Reproduction and packaging

Raw public responses including returned epoch photometry/astrometry/Spitzer arrays, all failed/empty responses, exact URL/time/status/SHA256 receipts, metadata witnesses, search receipts, source and per-band coverage CSVs, figures, logs and this report are committed. The raw ZIP has 96 HTTP receipts; exploratory metadata witnesses are included in the ZIP but do not have individual timestamp receipts. `SHA256SUMS.txt` covers all published result files (except itself). There are no new fit arrays because no new fit was made.

From a clean checkout: `python tests/test_phase24_independent.py`; `(cd 03_validation/phase24/results && sha256sum -c SHA256SUMS.txt)`; `python 02_code/phase24_verify.py`. The last command fully regenerates both coverage CSVs from archived raw responses without network (byte-identical locally, 96 response hashes verified). For Spitzer coverage and plots, extract raw ZIP into results and run `python 02_code/phase24_spitzer_summary.py`, `python 02_code/phase24_figures.py` (figures need numpy and matplotlib). The raw acquisition script caches existing responses and does not overwrite failures; a fresh retry requires an explicit new output directory and dated protocol, not deleting the evidence.

Next: see [handover](NEXT_STEPS.md). Do not merge the stacked branches until the Phase 22 discrepancy is resolved by the focused witness review; do not rerun Phase 22 or alter real-survey thresholds.
