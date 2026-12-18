#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"

# ── Paths ─────────────────────────────────────────────────────────────────────
DATA_DIR="${DATA_DIR:-$REPO_ROOT/data/dragon_stand}"
PREPARED_DIR="${PREPARED_DIR:-$SCRIPT_DIR/prepared}"
RESULTS_DIR="${RESULTS_DIR:-$SCRIPT_DIR/results}"
CONFIG="${CONFIG:-$SCRIPT_DIR/dragon_stand.ini}"
SEQ_RIGID3D="${SEQ_RIGID3D:-$REPO_ROOT/C++/build/seq_rigid3d}"

# ── Step 1: prepare point clouds and GT poses ─────────────────────────────────
echo "=== Step 1: prepare_data ==="
python3 "$SCRIPT_DIR/prepare_data.py" \
    --data_dir   "$DATA_DIR" \
    --output_dir "$PREPARED_DIR"

# ── Step 2: pairwise registration for each step size (circular topology) ──────
# Dragon has 15 views in a ring, 24° apart; run step sizes 1-4 (24/48/72/96°,
# the rows of the paper's Table 2) in both directions.
# step=N and step=15-N cover the two directed orientations of the same pairs.
echo ""
echo "=== Step 2: seq_rigid3d ==="
for STEP in 1 2 3 4 11 12 13 14; do
    echo ""
    echo "--- step=$STEP ---"
    "$SEQ_RIGID3D" \
        --pcloud_dir "$PREPARED_DIR/pclouds" \
        --output_dir "$RESULTS_DIR/step_$STEP" \
        --config     "$CONFIG" \
        --gt_dir     "$PREPARED_DIR/gt_poses" \
        --start      1 \
        --end        15 \
        --step       $STEP \
        --circular   1 \
        --max_pairs  -1
    cat "$RESULTS_DIR/step_$STEP/results.json"
done

# ── Step 3: summary ────────────────────────────────────────────────────────────
echo ""
echo "=== Step 3: summary ==="
python3 "$SCRIPT_DIR/summarize.py" --results_dir "$RESULTS_DIR"
