#!/usr/bin/env bash
# Run from a reconstructed baseline root containing the Phase 13b overlay.
# Do not call acquisition automatically: use the existing frozen field list and
# schedule any missing requests responsibly after checking Gaia archive health.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python 02_code/phase13b_ingest_from_manifest.py
python 02_code/phase13b_extend_fresh.py
python 02_code/phase13b_fresh_sim.py --data-root "$ROOT" --repo-root "$ROOT" --workers "${WORKERS:-7}" --budget "${BUDGET:-1800}"
python 02_code/phase13b_fresh_real.py --workers "${WORKERS:-7}"
python 02_code/phase13b_verify_new.py
python 02_code/phase13b_report.py
python 02_code/phase13b_prospective_report.py
