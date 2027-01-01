#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m2b_control
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=06:00:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m2b/logs/%x_%j.out
# M2b, the temperature control (GPU): CG-DM on one panel at ff3.0's own panel temperature and length,
# T = 0.8 T_up and 10,000 tu.
#
# The evaluation proper runs at dry MARTINI's 0.9420 T_up, which is the only temperature its tables are
# free energies at, and that leaves the comparison against ff3.0's published 0.704 and 1.89 A confounded
# with a temperature difference.  This arm removes the confound: same protocol, same temperature, same
# length as the panel that produced those numbers.  It is a control and not the result, because at 0.8
# the CG-DM tables are not potentials of mean force.
#
#   sbatch --partition=beagle3 --qos=beagle3 --account=pi-trsosnic --gres=gpu:1 m2b_control.sbatch \
#       <panel44|mdcath89>
set -euo pipefail

PANEL=$1

source /project/trsosnic/yinhan/upside4/env_upside4.sh
cd /project/trsosnic/yinhan/upside4
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
M2B=/project/trsosnic/yinhan/upside4/m2b

echo "== host and device =="
hostname
nvidia-smi -L
md5sum obj/upside obj/libupside.so

for seed in 1 2 3 4; do
    python3 upside4/m2b_panel.py run "$M2B/configs/$PANEL" "$M2B/runs/${PANEL}_T080" \
        --seed $seed --duration 10000 --temperature 0.8
done
echo DONE
