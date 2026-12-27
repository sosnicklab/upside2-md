#!/bin/bash
# Upside 4 A100 GPU training + head-to-head ff3.0 evaluation (44-domain panel + 6-system gate).
#
# Cluster submission rules (see ~/.claude/midway3.md):
# - ALWAYS pass --partition and --qos on the sbatch command line (midway3's profile sets
#   SBATCH_PARTITION=caslake, which overrides #SBATCH directives).
# - NEVER submit a CPU-only job to beagle3/gpu.
# - Verify `scontrol show job <id> | grep gres/gpu` right after every submission.
# - Reuse existing read-only CUDA PyTorch venv (/beagle3/trsosnic/yinhan/boltz_hdx/.venv)
#   to avoid adding venv inodes to /beagle3 or /project.
# - All data/embeddings are single-file .pt bundles (1 inode each, zero h5py dependency).
#
# Example submission:
#   sbatch --account=pi-trsosnic --partition=beagle3 --qos=beagle3 --constraint=a100 \
#          --gres=gpu:1 --cpus-per-task=8 --mem=48G --time=12:00:00 \
#          --job-name=u4_train500 --output=/beagle3/trsosnic/yinhan/upside4-md/logs/u4_train_%j.out \
#          upside4/cluster/train_a100.sbatch DATA_PT EVO_PT OUT_DIR

#SBATCH --account=pi-trsosnic
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00

set -euo pipefail

DATA_PT="$1"
EVO_PT="$2"
OUT_DIR="$3"
REPO_DIR="/beagle3/trsosnic/yinhan/upside4-md"
PANEL44_DIR="/project/trsosnic/yinhan/ff3_selection/domains"
PANEL89_DIR="/project/trsosnic/yinhan/ff3_selection/domains_mdcath"

source /software/modules/init/bash
module load gcc/12.2.0 python/3.11.9
source /beagle3/trsosnic/yinhan/boltz_hdx/.venv/bin/activate
export CXX="$(which g++)"
export CC="$(which gcc)"
PY="python"

export PYTHONPATH="$REPO_DIR"
export PYTORCH_CUDA_ALLOC_CONF="expandable_segments:True"

mkdir -p "$OUT_DIR"
nvidia-smi

EVO_ARGS=()
if [ "$EVO_PT" != "NONE" ] && [ -f "$EVO_PT" ]; then
    EVO_ARGS=(--evo-pt "$EVO_PT")
fi

"$PY" -m upside4.run_train \
    --data-h5 "$DATA_PT" \
    "${EVO_ARGS[@]}" \
    --out-dir "$OUT_DIR" \
    --use-af23 --use-evo \
    --device cuda \
    --batch-size 8 \
    --lr 4e-4 \
    --stage1-steps 6000 \
    --stage2-steps 1500 \
    --fm-prob 0.45 \
    --idp-prob 0.15 \
    --p-evo-drop 0.34 \
    --replay-md-steps 25 \
    --log-every 100 \
    --eval-every 500

CKPT="$OUT_DIR/best.pt"
if [ ! -f "$CKPT" ]; then
    CKPT="$OUT_DIR/latest.pt"
fi

# 1. Head-to-head vs ff3.0 on the 44-domain CATH panel (compiled CUDA MD, dt=3 fs, gamma=0.005)
"$PY" -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL44_DIR" \
    --out-json "$OUT_DIR/panel44_none.json" \
    --evo-mode none \
    --device cuda --compile --dt-fs 3.0 --gamma-inv-fs 0.005 \
    --n-seeds 4 --n-steps 10000 --save-every 100

if [ "${#EVO_ARGS[@]}" -gt 0 ]; then
    "$PY" -m upside4.eval_panel44 \
        --ckpt "$CKPT" \
        --domains-dir "$PANEL44_DIR" \
        "${EVO_ARGS[@]}" \
        --evo-mode dual \
        --out-json "$OUT_DIR/panel44_dual.json" \
        --device cuda --compile --dt-fs 3.0 --gamma-inv-fs 0.005 \
        --n-seeds 4 --n-steps 10000 --save-every 100
fi

# 2. 6-system proof-of-concept gate (compiled CUDA MD + adaptive nonlinear sigma-HREX ladder)
"$PY" -m upside4.run_gate \
    --ckpt "$CKPT" \
    --inputs-dir "$REPO_DIR/upside4/gate_inputs" \
    --out-json "$OUT_DIR/gate_none.json" \
    --evo-mode none \
    --device cuda --compile --adapt-ladder --sigma-power 2.0 --dt-fs 3.0 --gamma-inv-fs 0.005 \
    --n-steps 6000 --save-every 30 --n-rungs 16

if [ "${#EVO_ARGS[@]}" -gt 0 ]; then
    "$PY" -m upside4.run_gate \
        --ckpt "$CKPT" \
        --inputs-dir "$REPO_DIR/upside4/gate_inputs" \
        "${EVO_ARGS[@]}" \
        --evo-mode bridge \
        --out-json "$OUT_DIR/gate_bridge.json" \
        --device cuda --compile --adapt-ladder --sigma-power 2.0 --dt-fs 3.0 --gamma-inv-fs 0.005 \
        --n-steps 6000 --save-every 30 --n-rungs 16

    "$PY" -m upside4.run_gate \
        --ckpt "$CKPT" \
        --inputs-dir "$REPO_DIR/upside4/gate_inputs" \
        "${EVO_ARGS[@]}" \
        --evo-mode dual \
        --out-json "$OUT_DIR/gate_dual.json" \
        --device cuda --compile --adapt-ladder --sigma-power 2.0 --dt-fs 3.0 --gamma-inv-fs 0.005 \
        --n-steps 6000 --save-every 30 --n-rungs 16
fi

# 3. 89-domain mdCATH native panel vs ff3.0
"$PY" -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL89_DIR" \
    --out-json "$OUT_DIR/panel89_none.json" \
    --evo-mode none \
    --device cuda --compile --dt-fs 3.0 --gamma-inv-fs 0.005 \
    --max-domains 89 --n-seeds 4 --n-steps 5000 --save-every 50

if [ "${#EVO_ARGS[@]}" -gt 0 ]; then
    "$PY" -m upside4.eval_panel44 \
        --ckpt "$CKPT" \
        --domains-dir "$PANEL89_DIR" \
        "${EVO_ARGS[@]}" \
        --evo-mode dual \
        --out-json "$OUT_DIR/panel89_dual.json" \
        --device cuda --compile --dt-fs 3.0 --gamma-inv-fs 0.005 \
        --max-domains 89 --n-seeds 4 --n-steps 5000 --save-every 50
fi
