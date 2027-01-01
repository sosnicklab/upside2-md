#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m3b_p44_gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=28G
#SBATCH --gres=gpu:1
#SBATCH --time=06:00:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m3b_build/logs/%x_%j.out
# Run held-out panel44 (4 seeds x 10,000 tu) on beagle3 GPU using trained Stage A configs.
# Submit from midway3 with:
#   sbatch --account=pi-trsosnic --partition=beagle3 --qos=beagle3 --gres=gpu:1 \
#          m3b_eval_panel44_gpu.sbatch <cfg_dir> <out_run_dir> <temp>
set -euo pipefail

CFG_DIR=$1
OUT_RUN=$2
TEMP=$3

B=/project/trsosnic/yinhan/upside4/m3b_build
source /project/trsosnic/yinhan/upside4/env_upside4.sh
export UPSIDE_HOME=$B
export PATH=$B/obj:$PATH
export PYTHONPATH=$B/py:$B
export LD_LIBRARY_PATH=$B/obj:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

hostname
nvidia-smi -L
md5sum "$B/obj/upside" "$B/obj/libupside.so"
mkdir -p "$OUT_RUN"

cd "$B"
for seed in 1 2 3 4; do
    echo "=== seed $seed at T=$TEMP ==="
    python3 -W ignore upside4/m2b_panel.py run "$CFG_DIR" "$OUT_RUN" \
        --seed "$seed" --duration 10000 --frame-interval 50 --time-step 0.015 \
        --temperature "$TEMP" --gpu
done
echo "M3B_PANEL44_DONE"
