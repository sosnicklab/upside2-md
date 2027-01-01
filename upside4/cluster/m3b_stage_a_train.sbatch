#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m3b_stage_a
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m3b_build/logs/%x_%j.out
# M3b Stage A ConDiv + L4 + N2 training on beagle3 GPU (zero-initialized radial pair corrections +
# burial/D2b + D1 + D2 + D3 splines under L2 prior toward zero, keeping E_CG_ref /table immutable).
#
#   sbatch --partition=beagle3 --qos=beagle3 --account=pi-trsosnic --gres=gpu:1 \
#       /project/trsosnic/yinhan/upside4/m3b_build/upside4/cluster/m3b_stage_a_train.sbatch \
#       <domain_dir> <meta_csv> <out_dir> <steps> <sim_time> [domains...]
set -euo pipefail

DOM_DIR=$1
META_CSV=$2
OUT_DIR=$3
STEPS=$4
SIM_TIME=$5
shift 5

source /project/trsosnic/yinhan/upside4/env_upside4.sh
B=/project/trsosnic/yinhan/upside4/m3b_build
export UPSIDE_HOME="$B"
export PATH="$B/obj:$PATH"
export PYTHONPATH="$B/py:$B"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
cd "$B"

hostname
nvidia-smi -L
md5sum obj/upside obj/libupside.so

python3 upside4/train_stage_a.py \
    --domain-dir "$DOM_DIR" \
    --meta "$META_CSV" \
    --out-dir "$OUT_DIR" \
    --steps "$STEPS" \
    --sim-time "$SIM_TIME" \
    --frame-interval 20 \
    --n-free 4 \
    --w-l4 0.25 \
    --device gpu \
    --domains "$@"
echo DONE
