#!/bin/bash
#SBATCH --job-name=relax
#SBATCH --ntasks=57
#SBATCH --cpus-per-task=14
#SBATCH --mem-per-cpu=2000M
#SBATCH --time=10:00:00
#SBATCH --no-requeue
#SBATCH --output=%x_%j.out

# The relaxation visit (ConDiv.py relax): every minibatch's workers once with the start's parameters, nothing updated,
# into run_output/relax_minibatch_MM, so that epoch 0's free chains continue from relaxed frames; set_priors.py then
# reads it for the prior widths. For the 456-protein set, eight visits of about 36 min. A rerun keeps the minibatches
# already relaxed.
#
#   sbatch $(cat <run_dir>/slurm.args) <run_dir>/relax.sbatch <run_dir>
#
# The tasks as train_chain.sbatch: on the CPU one per protein, 14 systems each (the #SBATCH lines); on GPUs one a GPU,
# from slurm.args. <run_dir>/engine names the engine.

set -eo pipefail
RUN_DIR="$(cd "${1:?usage: sbatch relax.sbatch <run_dir>}" && pwd)"
cd "$RUN_DIR"
export CONDIV_ENGINE=$(cat "$RUN_DIR/engine")
source "$RUN_DIR/env.sh"
python3 "$RUN_DIR/run_output/ConDiv.py" relax run_output/initial_checkpoint.pkl
