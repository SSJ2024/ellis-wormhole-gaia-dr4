# Fresh-Checkout Reproduction Guide

This guide documents how to reproduce the deterministic unit tests, Phase 16
archived audits, and the Phase 17 end-to-end pipeline from a clean clone of
`SSJ2024/ellis-wormhole-gaia-dr4`.

## 1. Environment Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r 02_code/requirements.txt pytest reportlab
```

## 2. Deterministic Unit & Non-Leakage Smoke Tests

Without downloading any external release archives, run the full syntax check and
all deterministic test suites (extracting only the single archived Phase 15R
witness required by `phase16_tests.py` and `phase17_tests.py`, matching
[`.github/workflows/smoke-tests.yml`](../.github/workflows/smoke-tests.yml)):

```bash
python -m compileall -q 02_code 05_manuscript
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase10_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase12_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase13_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase15_tests.py
python - <<'PY'
from pathlib import Path
from zipfile import ZipFile
sid = '6870643897628482560'
pairs = [
    ('Phase15R_Gaia_Cadences_03.zip', [f'01_data/phase13_hunt/derived/{sid}/{n}' for n in ('astrometry_ccd.csv', 'astrometry_transit.csv', 'photometry_transit.csv')]),
    ('Phase15R_CohortB_Block01_01.zip', [f'03_validation/phase15/injections/{sid}_multivisit_replica.npz']),
]
for zipname, paths in pairs:
    with ZipFile(Path('archives/v0.15.0-r') / zipname) as z:
        for path in paths:
            dest = Path(path)
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(z.read(path))
PY
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase16_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase17_boundary_tests.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase17_tests.py
```

## 3. Verify Historical Phase 16 Archives (`v0.16.0`)

```bash
mkdir -p work_p16
sha256sum -c archives/v0.16.0/SHA256SUMS.txt
for z in archives/v0.16.0/*.zip; do unzip -q -o "$z" -d work_p16; done
```

## 4. Verify & Unpack Phase 17 (`v0.17.0`) Artefacts

Because `uploads.github.com` returns `HTTP 401` on the remote publishing proxy
(matching `v0.13.0`–`v0.16.0`), all 15 artefacts plus `ARTEFACT_MANIFEST_v0.17.0.json`
and `SHA256SUMS_v0.17.0.txt` are stored verbatim under `archives/v0.17.0/` at tag
`v0.17.0` (and downloadable directly via `https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/raw/v0.17.0/archives/v0.17.0/<filename>`):

```bash
mkdir -p work_p17
(cd archives/v0.17.0 && sha256sum -c SHA256SUMS_v0.17.0.txt)
for z in archives/v0.17.0/Phase17_*.zip; do unzip -q -o "$z" -d work_p17; done
unzip -q -o archives/v0.17.0/Phase16_Fresh_R03_R04_Addendum_Raw_And_Derived.zip -d work_p16
```

## 5. Rerun Phase 17 Verification & Blind Validation

Verify the pre-scoring lock, independently reconstruct every `.npz` injection
array (`rtol=1e-8, atol=1e-8`), and independently verify every P13b/P15R/P16/P17
fold prediction and squared-pull gap:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase17_verify_and_report.py \
  --work-dir work_p17 --out-dir 03_validation/phase17
```

To re-run the locked blind scoring from scratch (into a clean copy of the
extracted raw data + lock files):

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase17_blind.py \
  --work-dir work_p17 --workers 4 --budget 7200
```

To re-run the retrospective Phase 17 replay across Phase 14/15R/16 witnesses,
all 4,720 Phase 16 records, and the 90 uninjected `phase16_fresh` (+ completed
`R03/R04` addendum) real Gaia DR4 sources:

```bash
mkdir -p work_hist
for z in archives/v0.15.0-r/*.zip archives/v0.14.0/*.zip; do unzip -q -o "$z" -d work_hist; done
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase17_replay.py \
  --p16-root work_p16 --hist-root work_hist --out-dir work_p17/03_validation/phase17/replay --workers 4
```

To re-fetch the sky-disjoint `Q01–Q06` cohort directly from ESA Gaia DR4
(async UWS TAP + DataLink):

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase17_acquire.py \
  --work-dir work_p17_fresh --workers 3 --budget 1800
```

## 6. Data Credit

ESA/Gaia/DPAC — <https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/>
