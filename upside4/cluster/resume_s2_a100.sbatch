#!/bin/bash
# Resume Stage 2 replay-buffer contrastive training from stage1_final.pt + run full ff3.0 benchmarks.
# Uses per-term backward in train.py (halves peak VRAM) + expandable_segments:True.

#SBATCH --account=pi-trsosnic
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=08:00:00

set -euo pipefail

DATA_PT="$1"
EVO_PT="$2"
OUT_DIR="$3"
RESUME_CKPT="$4"
REPO_DIR="/beagle3/trsosnic/yinhan/upside4-md"
PANEL44_DIR="/project/trsosnic/yinhan/ff3_selection/domains"
PANEL89_DIR="/project/trsosnic/yinhan/ff3_selection/domains_mdcath"

source /software/modules/init/bash
module load python/3.11.9
source /beagle3/trsosnic/yinhan/boltz_hdx/.venv/bin/activate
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
    --resume "$RESUME_CKPT" \
    --use-af23 --use-evo \
    --device cuda \
    --batch-size 8 \
    --lr 6e-5 \
    --stage1-steps 0 \
    --stage2-steps 1500 \
    --fm-prob 0.5 \
    --p-evo-drop 0.5 \
    --replay-md-steps 25 \
    --log-every 50 \
    --eval-every 300

CKPT="$OUT_DIR/best.pt"
if [ ! -f "$CKPT" ]; then
    CKPT="$OUT_DIR/latest.pt"
fi

# 1. Head-to-head vs ff3.0 on the 44-domain CATH panel
"$PY" -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL44_DIR" \
    --out-json "$OUT_DIR/panel44_none.json" \
    --evo-mode none \
    --device cuda \
    --n-seeds 4 --n-steps 5000 --save-every 50

if [ "${#EVO_ARGS[@]}" -gt 0 ]; then
    "$PY" -m upside4.eval_panel44 \
        --ckpt "$CKPT" \
        --domains-dir "$PANEL44_DIR" \
        "${EVO_ARGS[@]}" \
        --evo-mode dual \
        --out-json "$OUT_DIR/panel44_dual.json" \
        --device cuda \
        --n-seeds 4 --n-steps 5000 --save-every 50
fi

# 2. 6-system proof-of-concept gate (none, bridge [exact unbiased sigma=0], and dual)
"$PY" -m upside4.run_gate \
    --ckpt "$CKPT" \
    --inputs-dir "$REPO_DIR/upside4/gate_inputs" \
    --out-json "$OUT_DIR/gate_none.json" \
    --evo-mode none \
    --device cuda \
    --n-steps 6000 --save-every 30 --n-rungs 10

if [ "${#EVO_ARGS[@]}" -gt 0 ]; then
    "$PY" -m upside4.run_gate \
        --ckpt "$CKPT" \
        --inputs-dir "$REPO_DIR/upside4/gate_inputs" \
        "${EVO_ARGS[@]}" \
        --evo-mode bridge \
        --out-json "$OUT_DIR/gate_bridge.json" \
        --device cuda \
        --n-steps 6000 --save-every 30 --n-rungs 10

    "$PY" -m upside4.run_gate \
        --ckpt "$CKPT" \
        --inputs-dir "$REPO_DIR/upside4/gate_inputs" \
        "${EVO_ARGS[@]}" \
        --evo-mode dual \
        --out-json "$OUT_DIR/gate_dual.json" \
        --device cuda \
        --n-steps 6000 --save-every 30 --n-rungs 10
fi

# 3. 89-domain mdCATH native panel vs ff3.0
"$PY" -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL89_DIR" \
    --out-json "$OUT_DIR/panel89_none.json" \
    --evo-mode none \
    --device cuda \
    --max-domains 89 --n-seeds 4 --n-steps 5000 --save-every 50

if [ "${#EVO_ARGS[@]}" -gt 0 ]; then
    "$PY" -m upside4.eval_panel44 \
        --ckpt "$CKPT" \
        --domains-dir "$PANEL89_DIR" \
        "${EVO_ARGS[@]}" \
        --evo-mode dual \
        --out-json "$OUT_DIR/panel89_dual.json" \
        --device cuda \
        --max-domains 89 --n-seeds 4 --n-steps 5000 --save-every 50
fi
