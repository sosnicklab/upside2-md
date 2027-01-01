#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m3a_gpu_parity
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m3a/logs/%x_%j.out
# M3a step 2 (GPU, beagle3): CPU vs CUDA parity on 3-atom and 4-atom integrated-O CG-DM + BB-SC configs,
# plus one legacy panel44 config without BB-SC.
#
#   sbatch --partition=beagle3 --qos=beagle3 --account=pi-trsosnic --gres=gpu:1 m3a_gpu_parity.sbatch
set -euo pipefail

source /project/trsosnic/yinhan/upside4/env_upside4.sh
cd /project/trsosnic/yinhan/upside4
M3A=/project/trsosnic/yinhan/upside4/m3a

hostname
nvidia-smi -L
md5sum obj/upside obj/libupside.so

python3 tests/device_v1.py \
    "$M3A/parity/chig_bbsc.up" \
    "$M3A/parity/chig_bbsc_intgo.up" \
    "$M3A/parity/ubq_bbsc.up" \
    "$M3A/parity/ubq_bbsc_intgo.up" \
    /project/trsosnic/yinhan/upside4/m2b/configs/panel44/1b43A02.up
echo DONE
