# Phase 17 (`v0.17.0`) Reproducibility Archive

Because `uploads.github.com` returns `HTTP 401` on the remote publishing proxy
(while `github.com` and `api.github.com` succeed, matching `v0.13.0`–`v0.16.0`),
all 15 artefacts plus `ARTEFACT_MANIFEST_v0.17.0.json` and
`SHA256SUMS_v0.17.0.txt` (`40 MB` total, max file `18 MB`) are committed
verbatim under `archives/v0.17.0/` at tag `v0.17.0` and automatically included
in the `v0.17.0` release source archive.

## Verify & Reconstruct

From the repository root at `v0.17.0`:

```bash
(cd archives/v0.17.0 && sha256sum -c SHA256SUMS_v0.17.0.txt)
mkdir -p work_p17
for z in archives/v0.17.0/Phase17_*.zip; do unzip -q -o "$z" -d work_p17; done
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase17_verify_and_report.py \
  --work-dir work_p17 --out-dir /tmp/p17_check
```

Data credit: ESA/Gaia/DPAC — https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/
