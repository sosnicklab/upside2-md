#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m3a_configs
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=14
#SBATCH --mem=28G
#SBATCH --time=00:30:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m3a/logs/%x_%j.out
# M3a step 1 (CPU, broadwl): build GPU parity configs (chig & ubq, 3-atom and 4-atom integrated-O)
# and the 44 panel44 CG-DM + BB-SC configs (3-atom isolated test + 4-atom integrated-O).
#
#   sbatch $(cat /project/trsosnic/yinhan/slurm/midway2.args) m3a_configs.sbatch
set -euo pipefail

source /project/trsosnic/yinhan/upside4/env_upside4.sh
cd /project/trsosnic/yinhan/upside4

SEL=/project/trsosnic/yinhan/ff3_selection
M3A=/project/trsosnic/yinhan/upside4/m3a
SMOKE=/project/trsosnic/yinhan/upside4/runs/m2_smoke_66520901
BBSC=parameters/cg_dm/bb_sc.h5

mkdir -p "$M3A/logs" "$M3A/parity" "$M3A/configs/panel44_bbsc" "$M3A/configs/panel44_bbsc_intgo"

# 1. GPU parity test configs (3-atom and 4-atom integrated-O with BB-SC)
for prot in chig ubq; do
    python3 -c "
from upside4.cg_dm_config import cg_dm_config
cg_dm_config('$SMOKE/${prot}.fasta', '$M3A/parity/${prot}_bbsc.up',
             initial_structure='$SMOKE/${prot}.initial.npy', bb_sc_table='$BBSC', integrated_o=False)
cg_dm_config('$SMOKE/${prot}.fasta', '$M3A/parity/${prot}_bbsc_intgo.up',
             initial_structure='$SMOKE/${prot}.initial.npy', bb_sc_table='$BBSC', integrated_o=True)
"
done
echo "parity configs: $(ls $M3A/parity/*.up | wc -l)"

# 2. panel44 configs (isolated 3-atom BB-SC and 4-atom integrated-O BB-SC)
DOM=$SEL/domains
ls "$DOM"/*.native.npz | xargs -n 1 basename | sed 's/\.native\.npz$//' | sort > "$M3A/panel44.domains"
echo "panel44: $(wc -l < "$M3A/panel44.domains") domains"

xargs -a "$M3A/panel44.domains" -n 1 -P "$SLURM_CPUS_PER_TASK" -I{} \
    python3 upside4/m2b_panel.py configs "$DOM" "$M3A/configs/panel44_bbsc" \
        --bb-sc-table "$BBSC" --domains {}
echo "panel44_bbsc: $(ls $M3A/configs/panel44_bbsc/*.up | wc -l) configs"

xargs -a "$M3A/panel44.domains" -n 1 -P "$SLURM_CPUS_PER_TASK" -I{} \
    python3 upside4/m2b_panel.py configs "$DOM" "$M3A/configs/panel44_bbsc_intgo" \
        --bb-sc-table "$BBSC" --integrated-o --domains {}
echo "panel44_bbsc_intgo: $(ls $M3A/configs/panel44_bbsc_intgo/*.up | wc -l) configs"
echo DONE
