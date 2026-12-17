#!/bin/bash
#SBATCH --job-name=memb-val
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2000M
#SBATCH --time=10:00:00
#SBATCH --output=%x_%A_%a.out

# One held-out protein per array task (validate.py run, README.md), its 4 copies one core each.
#
#   sbatch $(cat <val_dir>/slurm.args) --array=1-<n> <val_dir>/validate.sbatch <val_dir> <model>
#
# runs the force field <val_dir>/models/<model> on line (task + 1) of <val_dir>/val_list and writes
# <val_dir>/out/<model>/<code>.metrics.npz beside the trajectories.

set -euo pipefail
VAL_DIR="$(cd "${1:?usage: validate.sbatch <val_dir> <model>}" && pwd)"
MODEL="${2:?usage: validate.sbatch <val_dir> <model>}"
CODE=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$VAL_DIR/val_list")

set +u; source "$VAL_DIR/env.sh"; set -u
echo "$CODE on $(hostname), model $MODEL, upside $(md5sum "$UPSIDE_HOME/obj/upside" | cut -c1-8)"
python3 "$VAL_DIR/validate.py" run "$VAL_DIR/models/$MODEL" "$VAL_DIR/upside_input" "$CODE" "$VAL_DIR/out/$MODEL"
