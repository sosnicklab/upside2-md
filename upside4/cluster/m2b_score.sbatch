#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m2b_score
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=28
#SBATCH --mem=56G
#SBATCH --time=08:00:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m2b/logs/%x_%j.out
# M2b step 4 (CPU): the TM-score, CA-RMSD, radius of gyration and health of one set of panel runs.
#
# It scores the CG-DM runs and the released force field's own runs with the same code, in the same
# windows, so the comparison rests on one scorer rather than on two.  ff3.0's runs are 10,000 tu and are
# read in their whole window; CG-DM's are 20,000 and are read both in ff3.0's window and whole.  Scoring
# is CPU work and never runs on a GPU node (AGENTS.md).
#
#   sbatch $(cat /project/trsosnic/yinhan/slurm/midway2.args) m2b_score.sbatch \
#       <panel44|mdcath89> <run directory> <tag> <window> [<window> ...]
set -euo pipefail

PANEL=$1
RUNS=$2
TAG=$3
shift 3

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

for window in "$@"; do
    python3 -W ignore upside4/m2b_panel.py score "$DOM" "$RUNS" \
        "$M2B/score/${PANEL}_${TAG}_to${window}.json" --t-max "$window" \
        --processes "$SLURM_CPUS_PER_TASK"
done

echo
for window in "$@"; do
    python3 -W ignore upside4/m2b_panel.py report "$M2B/score/${PANEL}_${TAG}_to${window}.json" \
        --meta "$M2B/${PANEL}_meta.csv"
done
echo DONE
