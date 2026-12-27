#!/bin/bash
# Upside 4 v3 A100 GPU training-only job (6,000 S1 + 1,500 S2 steps) + post-train smoothness check.
# Pair with --dependency=afterok:<id> on gate_a100.sbatch and eval_a100.sbatch for parallel evaluation.

#SBATCH --account=pi-trsosnic
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=05:00:00

set -euo pipefail

DATA_PT="$1"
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

EVO_ARGS=()
if [ "$EVO_PT" != "NONE" ] && [ -f "$EVO_PT" ]; then
    EVO_ARGS=(--evo-pt "$EVO_PT")
fi

python -m upside4.run_train \
    --data-h5 "$DATA_PT" \
    "${EVO_ARGS[@]}" \
    --out-dir "$OUT_DIR" \
    --use-af23 --use-evo \
    --device cuda \
    --batch-size 8 \
    --lr 4e-4 \
    --stage1-steps 6000 \
    --stage2-steps 1500 \
    --cd-margin 0.35 \
    --dsm-sigma-min 0.05 \
    --dsm-energy-reg 1e-3 \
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

# Quick 5s smoothness check on EHEE and 2RN2 across sigma in [0, 1] and T in [300, 460] K
python - "$CKPT" "$REPO_DIR/upside4/gate_inputs" <<'PY'
import os, sys, torch
from upside4.constants import seq_to_indices
from upside4.data import load_pdb_backbone
from upside4.integrator import nonlinear_sigma_ladder
from upside4.run_gate import load_checkpoint, make_random_coils

ckpt_path, inp_dir = sys.argv[1], sys.argv[2]
ff = load_checkpoint(ckpt_path, "cuda")
sigs = nonlinear_sigma_ladder(16, power=2.0, dtype=torch.float32, device="cuda")
temps = torch.linspace(300.0, 460.0, 9, dtype=torch.float32, device="cuda")

for name, pdb in [("EHEE", "EHEE_rd2_0005.pdb"), ("2RN2", "2RN2.pdb")]:
    seq_s, ref = load_pdb_backbone(os.path.join(inp_dir, pdb))
    L = len(seq_s)
    seq_t = torch.tensor(seq_to_indices(seq_s), dtype=torch.long, device="cuda")
    ref = ref.to("cuda")
    coil = make_random_coils(1, L, "cuda", seed=42, seq_t=seq_t, phys=ff.phys)
    with torch.no_grad():
        en = [ff.ebm(ref, seq_t, sigma=float(s), temp=300.0).item() for s in sigs]
        ec = [ff.ebm(coil, seq_t, sigma=float(s), temp=300.0).item() for s in sigs]
        et = [ff.ebm(ref, seq_t, sigma=0.0, temp=float(tv)).item() for tv in temps]
    print(f"[smoothness] {name} (L={L}):")
    for k in [0, 1, 2, 4, 8, 12, 15]:
        print(f"  k={k:2d} sig={sigs[k]:.4f}: nat={en[k]:7.1f} ({en[k]/L:5.2f}/r) coil={ec[k]:7.1f} ({ec[k]/L:5.2f}/r) diff={en[k]-ec[k]:7.1f}")
    print(f"  E_ebm(nat, sig=0, T=300..460): {[round(v, 1) for v in et]}")
PY
