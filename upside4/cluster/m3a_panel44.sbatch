#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m3a_panel44
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=28G
#SBATCH --time=08:00:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m3a/logs/%x_%j.out
# M3a step 3 (GPU, beagle3): isolated zero-correction panel44 evaluation of CG-DM + BB-SC
# (10,000 tu matching ff3.0's panel window, 4 seeds) at a given temperature.
#
#   sbatch --partition=beagle3 --qos=beagle3 --account=pi-trsosnic --gres=gpu:1 \
#       --job-name=m3a_p44_t0942 upside4/cluster/m3a_panel44.sbatch panel44_bbsc 0.9420 t0942
set -euo pipefail

CFG_NAME=$1
TEMP=$2
TAG=$3
DURATION=10000

source /project/trsosnic/yinhan/upside4/env_upside4.sh
cd /project/trsosnic/yinhan/upside4
M3A=/project/trsosnic/yinhan/upside4/m3a
CFG_DIR="$M3A/configs/$CFG_NAME"
OUT_DIR="$M3A/runs/${CFG_NAME}_${TAG}"

hostname
nvidia-smi -L
md5sum obj/upside obj/libupside.so

N_GPU=$(nvidia-smi -L | wc -l)
export OMP_NUM_THREADS=$(( SLURM_CPUS_PER_TASK / N_GPU ))

echo "=== $CFG_NAME T=$TEMP ($TAG, 4 seeds x $DURATION tu, $N_GPU GPU, $OMP_NUM_THREADS threads) ==="
wave=0
for seed in 1 2 3 4; do
    CUDA_VISIBLE_DEVICES=$(( wave % N_GPU )) \
        python3 upside4/m2b_panel.py run "$CFG_DIR" "$OUT_DIR" \
            --seed $seed --duration $DURATION --temperature "$TEMP" &
    wave=$(( wave + 1 ))
    if [ $(( wave % N_GPU )) -eq 0 ]; then wait; fi
done
wait
echo DONE
