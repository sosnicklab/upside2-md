#!/bin/bash
# Eval-only A100 job: compiled CUDA MD on 44-domain CATH panel and 89-domain mdCATH panel vs ff3.0.

#SBATCH --account=pi-trsosnic
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=32G
#SBATCH --time=08:00:00

set -euo pipefail

CKPT="$1"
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
export PYTHONPATH="$REPO_DIR"
export PYTORCH_CUDA_ALLOC_CONF="expandable_segments:True"

mkdir -p "$OUT_DIR"
nvidia-smi

# 1. 44-domain CATH native panel vs ff3.0 (10,000 steps = 30 ps x 4 seeds, compiled CUDA MD)
python -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL44_DIR" \
    --out-json "$OUT_DIR/panel44_none.json" \
    --evo-mode none \
    --device cuda --compile --dt-fs 3.0 --gamma-inv-fs 0.005 \
    --n-seeds 4 --n-steps 10000 --save-every 100

python -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL44_DIR" \
    --evo-pt "$EVO_PT" \
    --evo-mode dual \
    --out-json "$OUT_DIR/panel44_dual.json" \
    --device cuda --compile --dt-fs 3.0 --gamma-inv-fs 0.005 \
    --n-seeds 4 --n-steps 10000 --save-every 100

# 2. 89-domain mdCATH native panel vs ff3.0
python -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL89_DIR" \
    --out-json "$OUT_DIR/panel89_none.json" \
    --evo-mode none \
    --device cuda --compile --dt-fs 3.0 --gamma-inv-fs 0.005 \
    --max-domains 89 --n-seeds 4 --n-steps 5000 --save-every 50

python -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL89_DIR" \
    --evo-pt "$EVO_PT" \
    --evo-mode dual \
    --out-json "$OUT_DIR/panel89_dual.json" \
    --device cuda --compile --dt-fs 3.0 --gamma-inv-fs 0.005 \
    --max-domains 89 --n-seeds 4 --n-steps 5000 --save-every 50
