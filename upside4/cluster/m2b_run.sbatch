#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m2b_run
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=100G
#SBATCH --time=24:00:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m2b/logs/%x_%j.out
# M2b step 3 (GPU): one panel of the zero-correction CG-DM evaluation, 20,000 tu at dry MARTINI's own
# temperature, four seeds.
#
# One upside process per seed, each integrating every domain of the panel at once on one GPU, so the four
# seeds run side by side on the node's four devices and the panel finishes in one seed's wall time.  Only
# two of the twelve beagle3 job slots are free, which is why each panel is one job rather than an array.
#
#   sbatch --partition=beagle3 --qos=beagle3 --account=pi-trsosnic --gres=gpu:4 m2b_run.sbatch <panel>
set -euo pipefail

PANEL=$1
DURATION=20000

source /project/trsosnic/yinhan/upside4/env_upside4.sh
cd /project/trsosnic/yinhan/upside4
M2B=/project/trsosnic/yinhan/upside4/m2b

echo "== host and device =="
hostname
nvidia-smi -L
md5sum obj/upside obj/libupside.so

N_GPU=$(nvidia-smi -L | wc -l)
export OMP_NUM_THREADS=$(( SLURM_CPUS_PER_TASK / N_GPU ))
echo "$PANEL: $(ls $M2B/configs/$PANEL/*.up | wc -l) domains, $DURATION tu, $N_GPU devices, \
$OMP_NUM_THREADS host threads each"

wave=0
for seed in 1 2 3 4; do
    CUDA_VISIBLE_DEVICES=$(( wave % N_GPU )) \
        python3 upside4/m2b_panel.py run "$M2B/configs/$PANEL" "$M2B/runs/$PANEL" \
            --seed $seed --duration $DURATION &
    wave=$(( wave + 1 ))
    if [ $(( wave % N_GPU )) -eq 0 ]; then wait; fi
done
wait
echo DONE
