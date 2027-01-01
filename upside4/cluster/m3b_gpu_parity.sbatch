#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m3b_gpu_parity
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m3b_build/logs/%x_%j.out
# M3b GPU parity (beagle3): CPU vs CUDA parity on nonzero Stage A configs (D1 bb_burial_pairing_spline,
# D2 cg_residue_density + cg_density_pair, DeviceNonlinearCoupling D2b, D3 per-type hbond_energy)
# on both 3-atom and 4-atom integrated-O, plus a 1-step GPU ConDiv + L4 smoke test.
#
#   sbatch --partition=beagle3 --qos=beagle3 --account=pi-trsosnic --gres=gpu:1 \
#       /project/trsosnic/yinhan/upside4/m3b_build/upside4/cluster/m3b_gpu_parity.sbatch
set -euo pipefail

source /project/trsosnic/yinhan/upside4/env_upside4.sh
B=/project/trsosnic/yinhan/upside4/m3b_build
export UPSIDE_HOME="$B"
export PATH="$B/obj:$PATH"
export PYTHONPATH="$B/py:$B"
cd "$B"

hostname
nvidia-smi -L
md5sum obj/upside obj/libupside.so

python3 tests/device_v1.py \
    "$B/parity/chig_sa_nz_3.up" \
    "$B/parity/chig_sa_nz_4.up" \
    "$B/parity/ubq_sa_nz_3.up" \
    "$B/parity/ubq_sa_nz_4.up"

echo "=== 1-step GPU Stage A ConDiv + L4 smoke test ==="
SMOKE=/project/trsosnic/yinhan/upside4/runs/m2_smoke_66520901
rm -rf "$B/gpu_smoke"
python3 upside4/train_stage_a.py \
    --domain-dir "$SMOKE" --domains chig ubq \
    --out-dir "$B/gpu_smoke" \
    --steps 2 --sim-time 100 --frame-interval 10 \
    --n-free 2 --w-l4 0.25 --device gpu
echo DONE
