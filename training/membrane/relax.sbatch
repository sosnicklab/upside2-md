#!/bin/bash
#SBATCH --job-name=memb-relax
#SBATCH --ntasks=15
#SBATCH --cpus-per-task=13
#SBATCH --mem-per-cpu=2000M
#SBATCH --time=12:00:00
#SBATCH --no-requeue
#SBATCH --output=%x_%j.out

# The relaxation visit (ConDivMembrane.py relax): every minibatch's workers once with the start's tables, nothing
# updated, into run_output/relax_minibatch_MM, so that epoch 0's free chains continue from relaxed frames. Three visits,
# the last of the largest proteins. A rerun keeps the minibatches already relaxed.
#
#   sbatch $(cat <run_dir>/slurm.args) <run_dir>/relax.sbatch <run_dir>
#
# --ntasks is the minibatch size (ConDivMembrane.py minibatch_size, 15) and --cpus-per-task the systems per protein
# (13: restrained native and 12 free replicas); each task is one protein worker dispatched by srun.

set -eo pipefail
RUN_DIR="$(cd "${1:?usage: sbatch relax.sbatch <run_dir>}" && pwd)"
cd "$RUN_DIR"
source "$RUN_DIR/env.sh"
python3 "$RUN_DIR/run_output/ConDivMembrane.py" relax run_output/initial_checkpoint.pkl
