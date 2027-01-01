#!/bin/bash
# M2b step 2 (GPU): the end-to-end check of the panel runner before either panel is spent on it, and the
# throughput the production jobs are sized from.
#
# Two panel44 domains at the ends of the size range run the whole chain at short length, and then each
# panel's full batch runs 200 tu so the steps per second of a 44-system and an 89-system process are
# measured rather than guessed.  Scoring is CPU work and happens afterwards, off this node (AGENTS.md).
#
#   sbatch --partition=beagle3 --qos=beagle3 --account=pi-trsosnic --gres=gpu:1 m2b_smoke.sbatch
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m2b_smoke
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --output=/project/trsosnic/yinhan/upside4/m2b/logs/%x_%j.out
set -euo pipefail

source /project/trsosnic/yinhan/upside4/env_upside4.sh
cd /project/trsosnic/yinhan/upside4
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

M2B=/project/trsosnic/yinhan/upside4/m2b

echo "== host and device =="
hostname
nvidia-smi -L
md5sum obj/upside obj/libupside.so
python3 -c "import upside_engine as ue; print(ue.device_description())"

echo
echo "== two domains, two seeds, 2,000 tu each =="
for seed in 1 2; do
    python3 upside4/m2b_panel.py run $M2B/configs/smoke $M2B/runs/smoke --seed $seed \
        --duration 2000 --device gpu
done

echo
echo "== throughput at production settings, 200 tu per batch =="
for panel in panel44 mdcath89; do
    rm -rf $M2B/runs/probe_$panel
    python3 upside4/m2b_panel.py run $M2B/configs/$panel $M2B/runs/probe_$panel --seed 9 \
        --duration 200 --device gpu
    nvidia-smi --query-gpu=memory.used,memory.total --format=csv,noheader
    rm -rf $M2B/runs/probe_$panel
done
echo DONE
