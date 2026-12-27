#!/bin/bash
# Dedicated 6-system proof-of-concept gate on 1 A100 GPU (none, bridge, dual).

#SBATCH --account=pi-trsosnic
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=32G
#SBATCH --time=06:00:00

set -euo pipefail

CKPT="$1"
EVO_PT="$2"
OUT_DIR="$3"
REPO_DIR="/beagle3/trsosnic/yinhan/upside4-md"

source /software/modules/init/bash
module load gcc/12.2.0 python/3.11.9
source /beagle3/trsosnic/yinhan/boltz_hdx/.venv/bin/activate
export CXX="$(which g++)"
export CC="$(which gcc)"
export PYTHONPATH="$REPO_DIR"
export PYTORCH_CUDA_ALLOC_CONF="expandable_segments:True"

mkdir -p "$OUT_DIR"
nvidia-smi

for MODE in none bridge dual; do
    EXTRA=()
    if [ "$MODE" != "none" ]; then
        EXTRA=(--evo-pt "$EVO_PT")
    fi
    echo "=== Running 6-system gate: evo_mode=$MODE ==="
    python -m upside4.run_gate \
        --ckpt "$CKPT" \
        --inputs-dir "$REPO_DIR/upside4/gate_inputs" \
        "${EXTRA[@]}" \
        --evo-mode "$MODE" \
        --out-json "$OUT_DIR/gate_${MODE}.json" \
        --device cuda --compile --adapt-ladder --sigma-power 2.0 --dt-fs 3.0 --gamma-inv-fs 0.005 \
        --n-steps 6000 --save-every 30 --n-rungs 16
done
