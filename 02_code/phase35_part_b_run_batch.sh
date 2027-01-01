#!/usr/bin/env bash
set -euo pipefail

BATCH="$1"
STAGE_A_DIR="$2"
WORK_DIR="$3"
GATE_DIR="$4"
ROUND_TAG="$5"
WORKERS="${6:-2}"
SCORE_WORKERS="${7:-4}"
GITHUB_OUT="${8:-/dev/null}"

BATCH_LOCK_DIR="$STAGE_A_DIR/batches/$BATCH"
if [ ! -d "$BATCH_LOCK_DIR" ]; then
  echo "[P35B] Batch $BATCH absent (enrolled_total < start index); skipping cleanly."
  echo "stop=false" >> "$GITHUB_OUT"
  echo "ran=false" >> "$GITHUB_OUT"
  exit 0
fi

(cd "$BATCH_LOCK_DIR" && sha256sum -c STAGE_A_LOCK.sha256)
rm -rf "$WORK_DIR"
mkdir -p "$WORK_DIR"
cp -f "$BATCH_LOCK_DIR/cohort_lock.csv" "$BATCH_LOCK_DIR/cohort_windows_lock.csv" \
      "$BATCH_LOCK_DIR/PARENT_LOCK.json" "$BATCH_LOCK_DIR/STAGE_A_LOCK.sha256" "$WORK_DIR/"
(cd "$WORK_DIR" && sha256sum -c STAGE_A_LOCK.sha256)

echo "[P35B $BATCH] Restoring and verifying immutable Phase 33 commissioning Stage C gate..."
(cd 03_validation/phase33/checkpoint && sha256sum -c SHA256SUMS.txt >/dev/null)
ARCHIVE=$(python -c "import json; print(json.load(open('03_validation/phase33/checkpoint/CURRENT_COMMISSIONING.json'))['archive_path'])")
rm -rf "$GATE_DIR"
mkdir -p "$GATE_DIR"
unzip -q "$ARCHIVE" -d "$GATE_DIR"
(cd "$GATE_DIR" && sha256sum -c CHECKPOINT_SHA256.txt >/dev/null)
(cd "$GATE_DIR" && sha256sum -c STAGE_A_LOCK.sha256 STAGE_B_LOCK.sha256)
(cd "$GATE_DIR/sim_gate" && sha256sum -c SIM_LOCK.sha256 SIM_SCORES_LOCK.sha256 >/dev/null)
python - <<PY
import pathlib, sys
sys.path.insert(0, '02_code')
import phase33_real_search as R33
gate = pathlib.Path("$GATE_DIR")
print('VERIFIED COMMISSIONING GATE:', R33.authorize(gate, gate))
PY

echo "[P35B $BATCH] Stage B: Gaia DR4 bulk DataLink + IRSA DR24 HATS/parquet ZTF..."
python -u 02_code/phase33_resume_transport.py \
  --out "$WORK_DIR" \
  --round "$ROUND_TAG" \
  --workers "$WORKERS" \
  --hats-first 2>&1 | tee "$WORK_DIR/resume_transport.log"
python -u 02_code/phase33_stage_b.py \
  --out "$WORK_DIR" --receipts-only --offline 2>&1 | tee "$WORK_DIR/stage_b.log"
(cd "$WORK_DIR" && sha256sum -c STAGE_B_LOCK.sha256)

python 02_code/phase33_receipts.py --out "$WORK_DIR" >"$WORK_DIR/receipt_inventory.log" || true

echo "[P35B $BATCH] Stage D: Frozen Detector v5 real-sky scoring (stop on first candidate)..."
python -u 02_code/phase35_part_b_real_search.py \
  --out "$WORK_DIR" \
  --gate-root "$GATE_DIR" \
  --workers "$SCORE_WORKERS" 2>&1 | tee "$WORK_DIR/stage_d.log"

(cd "$WORK_DIR" && find . -type f ! -name CHECKPOINT_SHA256.txt -print0 | sort -z | xargs -0 sha256sum > CHECKPOINT_SHA256.txt)

STOP_FLAG=$(python - <<PY
import json, pathlib
wd = pathlib.Path("$WORK_DIR")
cs = wd / 'real_search' / 'CANDIDATE_STOP.json'
sm = wd / 'real_search' / 'summary.json'
stop = cs.is_file() or (sm.is_file() and json.loads(sm.read_text()).get('candidate_stars', 0) > 0)
print('true' if stop else 'false')
PY
)
echo "stop=$STOP_FLAG" >> "$GITHUB_OUT"
echo "ran=true" >> "$GITHUB_OUT"
echo "[P35B $BATCH] Done (stop=$STOP_FLAG)."
