#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m2b_diagnose
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=28
#SBATCH --mem=56G
#SBATCH --time=04:00:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m2b/logs/%x_%j.out
# M2b step 5 (CPU): the three fingerprints of what the zero correction leaves out, on one panel's CG-DM
# runs, each against the domain's own native structure.  CPU work, never on a GPU node (AGENTS.md).
#
#   sbatch $(cat /project/trsosnic/yinhan/slurm/midway2.args) m2b_diagnose.sbatch \
#       <panel44|mdcath89> <run directory> <tag>
set -euo pipefail

PANEL=$1
RUNS=$2
TAG=$3
source /project/trsosnic/yinhan/upside4/env_upside4.sh
cd /project/trsosnic/yinhan/upside4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

SEL=/project/trsosnic/yinhan/ff3_selection
M2B=/project/trsosnic/yinhan/upside4/m2b
case $PANEL in
    panel44)  DOM=$SEL/domains ;;
    mdcath89) DOM=$SEL/domains_mdcath ;;
    *) echo "unknown panel $PANEL" >&2; exit 1 ;;
esac

python3 -W ignore upside4/m2b_diagnose.py "$DOM" "$RUNS" \
    "$M2B/score/${PANEL}_${TAG}_diagnose.json" --stride 100 --processes "$SLURM_CPUS_PER_TASK"
echo DONE
