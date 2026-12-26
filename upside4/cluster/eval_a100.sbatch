#!/bin/bash
# Eval-only A100 job: run full head-to-head ff3.0 benchmarks on trained Upside 4 checkpoint.
# Evaluates 44-domain CATH panel (none, dual), 6-system gate (none, bridge, dual), and 89-domain mdCATH panel (none, dual).

#SBATCH --account=pi-trsosnic
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=32G
#SBATCH --time=04:00:00

set -euo pipefail

CKPT="$1"
EVO_PT="$2"
OUT_DIR="$3"
REPO_DIR="/beagle3/trsosnic/yinhan/upside4-md"
PANEL44_DIR="/project/trsosnic/yinhan/ff3_selection/domains"
PANEL89_DIR="/project/trsosnic/yinhan/ff3_selection/domains_mdcath"

source /software/modules/init/bash
module load python/3.11.9
source /beagle3/trsosnic/yinhan/boltz_hdx/.venv/bin/activate
export PYTHONPATH="$REPO_DIR"
export PYTORCH_CUDA_ALLOC_CONF="expandable_segments:True"

mkdir -p "$OUT_DIR"
nvidia-smi

# 1. 44-domain CATH native panel vs ff3.0 (mean TM 0.704, TM>0.5 0.940, trimmed RMSD 1.89 / 2.02 A)
python -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL44_DIR" \
    --out-json "$OUT_DIR/panel44_none.json" \
    --evo-mode none \
    --device cuda \
    --n-seeds 4 --n-steps 5000 --save-every 50

python -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL44_DIR" \
    --evo-pt "$EVO_PT" \
    --evo-mode dual \
    --out-json "$OUT_DIR/panel44_dual.json" \
    --device cuda \
    --n-seeds 4 --n-steps 5000 --save-every 50

# 2. 6-system proof-of-concept gate (none, bridge [exact zero evo bias at sigma=0], and dual)
python -m upside4.run_gate \
    --ckpt "$CKPT" \
    --inputs-dir "$REPO_DIR/upside4/gate_inputs" \
    --out-json "$OUT_DIR/gate_none.json" \
    --evo-mode none \
    --device cuda \
    --n-steps 6000 --save-every 30 --n-rungs 10

python -m upside4.run_gate \
    --ckpt "$CKPT" \
    --inputs-dir "$REPO_DIR/upside4/gate_inputs" \
    --evo-pt "$EVO_PT" \
    --evo-mode bridge \
    --out-json "$OUT_DIR/gate_bridge.json" \
    --device cuda \
    --n-steps 6000 --save-every 30 --n-rungs 10

python -m upside4.run_gate \
    --ckpt "$CKPT" \
    --inputs-dir "$REPO_DIR/upside4/gate_inputs" \
    --evo-pt "$EVO_PT" \
    --evo-mode dual \
    --out-json "$OUT_DIR/gate_dual.json" \
    --device cuda \
    --n-steps 6000 --save-every 30 --n-rungs 10

# 3. 89-domain mdCATH native panel vs ff3.0 (mean TM 0.760, TM>0.5 0.982, trimmed RMSD 2.71 / 2.83 A)
python -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL89_DIR" \
    --out-json "$OUT_DIR/panel89_none.json" \
    --evo-mode none \
    --device cuda \
    --max-domains 89 --n-seeds 4 --n-steps 5000 --save-every 50

python -m upside4.eval_panel44 \
    --ckpt "$CKPT" \
    --domains-dir "$PANEL89_DIR" \
    --evo-pt "$EVO_PT" \
    --evo-mode dual \
    --out-json "$OUT_DIR/panel89_dual.json" \
    --device cuda \
    --max-domains 89 --n-seeds 4 --n-steps 5000 --save-every 50
