#!/bin/bash
# Extract Boltz-2 PairFormer evolutionary features (s: Lx384, z: LxLx128) on 1 A100 GPU.
#
# Uses frozen boltz2_conf.ckpt with skip_run_structure=True (zero diffusion steps) from
# the existing read-only venv /beagle3/trsosnic/yinhan/boltz_hdx/.venv.
# Temporary YAML/MSA files live in node-local /tmp, so Lustre gets only 1 output .pt file.
#
# Submit from midway3 (always pass --partition and --qos on CLI):
#   sbatch --account=pi-trsosnic --partition=beagle3 --qos=beagle3 --constraint=a100 \
#          --gres=gpu:1 --cpus-per-task=6 --mem=48G --time=02:00:00 \
#          --job-name=u4_evo --output=/beagle3/trsosnic/yinhan/upside4-md/logs/u4_evo_%j.out \
#          upside4/cluster/extract_evo_a100.sbatch MSA_GZ OUT_PT

#SBATCH --account=pi-trsosnic
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=48G
#SBATCH --time=02:00:00

set -euo pipefail

MSA_GZ="$1"
OUT_PT="$2"
REPO_DIR="/beagle3/trsosnic/yinhan/upside4-md"

source /software/modules/init/bash
module load python/3.11.9
source /beagle3/trsosnic/yinhan/boltz_hdx/.venv/bin/activate
export PYTHONPATH="$REPO_DIR"
export BOLTZ_CACHE="/beagle3/trsosnic/yinhan/boltz_hdx/cache"

nvidia-smi
python -m upside4.extract_evo \
    --msa-gz "$MSA_GZ" \
    --out-pt "$OUT_PT" \
    --boltz-cache "$BOLTZ_CACHE" \
    --recycling-steps 3 \
    --chunk-size 32 \
    --device cuda
