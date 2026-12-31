# Transport-only addendum 4 — ZTF DR24 HATS indexed fallback
The repeated-OID CGI route timed out twice. IRSA's official API documentation recommends the DR24 HATS catalog for large light-curve queries; its official notebook demonstrates ID-index searches by objectid against public S3. Use this only after the existing per-source TAP object/COUNT reconciliation has produced exact OIDs and the bounded repeated-OID CGI attempt is incomplete. HATS fallback does not select targets or evaluate magnitudes.

Sources:
- IRSA ZTF light-curve API: https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html
- Official DR24 HATS ID-search notebook: https://caltech-ipac.github.io/irsa-tutorials/ztf-lightcurves/
- IRSA DR24 HATS public S3 prefix: s3://ipac-irsa-ztf/ztf/enhanced/dr24/lc/hats

Use the documented objectid index, fetch exact requested IDs in batches of at most 25, reject foreign and duplicate IDs, and retain the queried IDs plus nested returned rows and package versions as raw JSON receipt bytes. Materialize source-specific parser views only when all exact matched OIDs have returned rows. Keep mag and magerr in the raw/derived data for Stage D but do not inspect them in Stage B. Keep catflags exactly; the frozen Stage B parser still applies its original clean-epoch rule. HATS hmjd is heliocentric MJD, not the CGI mjd; invert HJD with Astropy's heliocentric light-time correction at the geocentre using each returned object coordinate, then serialize the derived UTC MJD and original HMJD-equivalent HJD. Record the conversion version/provenance, archive original HMJD values, and retain both raw parent and child hashes. Do not relax or move cadence/window/gate thresholds. If conversion or response schema is unverified, retain unknown and use the existing CGI fallback.

Added synthetic unit checks validate only ID rejection, raw provenance shape, and timestamp-field conversion plumbing; they do not establish live S3 access. Commissioning pins locally API-verified `lsdb==0.10.4` for reproducible indexed lookup. Live HATS receipts require clean-checkout hash verification and identical Stage B cadence replay before the gate.
