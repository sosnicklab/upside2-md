#!/bin/bash
#SBATCH --job-name=condiv
#SBATCH --ntasks=57
#SBATCH --cpus-per-task=14
#SBATCH --mem-per-cpu=2000M
#SBATCH --time=36:00:00
#SBATCH --no-requeue
#SBATCH --output=%x_%j.out

# Self-chaining FF2 dual-target ConDiv training (ConDiv.py, README.md). Its first link runs after relax.sbatch (the
# relaxation visit) succeeds and set_priors.py has set the prior widths; its successor is this copy.
#
#   sbatch $(cat <run_dir>/slurm.args) <run_dir>/train_chain.sbatch <run_dir> <target_steps>
#
# <run_dir>/slurm.args holds the cluster's flags: account, partition and any excluded nodes, e.g.
#   --account=<account> --partition=<partition> --exclude=<nodes>
# They are given on the command line of every submission, first link and successor alike, because a site's submit
# filter can remap #SBATCH partition directives.
#
# <run_dir>/engine is `cpu` or `gpu` (ConDiv.py Resources). On the CPU --ntasks must equal the minibatch size (a line
# of the run's minibatches, 57 for upside456) and --cpus-per-task the systems per protein (14: restrained native, 12
# free replicas, SARW), the #SBATCH lines here; each task is one protein worker dispatched by srun. On GPUs slurm.args
# also gives the tasks, one a GPU, e.g. --ntasks=16 --gpus-per-task=1 --cpus-per-task=8 --mem-per-cpu=4000M; each
# task is one worker for a group of the minibatch's proteins. Where a job may hold only a few GPUs (beagle3: 4) the
# tasks can span several components of one heterogeneous job, their flags joined by ' : ' in slurm.args, all of one
# GPU type (README.md); the components start together and end together.
#
# A link runs the steps that remain and stops on time: the driver starts no step unless 1.5 times its longest step
# still fits before the job's end, less ten minutes (CONDIV_DEADLINE), so steps of any length fit the wall.
#
# The successor is queued BEFORE training starts, as insurance: a wall kill is SIGKILL and cannot submit anything, so
# a link that dies would otherwise end the chain silently. The link that reaches the target cancels that successor
# and submits <run_dir>/after_training.sbatch, if the run has one. It is submitted from here rather than from a
# successor because a successor asks for this job's whole allocation and can wait hours in the queue to run one
# sbatch.
#
# The driver is the run directory's own copy of ConDiv.py, written at initialisation, so a run is never continued by
# later code.

set -eo pipefail
RUN_DIR="$(cd "${1:?usage: sbatch train_chain.sbatch <run_dir> <target_steps>}" && pwd)"
TARGET="${2:?usage: sbatch train_chain.sbatch <run_dir> <target_steps>}"
TRAIN_DIR="$(cd "$RUN_DIR/.." && pwd)"     # run dirs live directly under training/
SLURM_ARGS=$(cat "$RUN_DIR/slurm.args")

MB_PER_EPOCH=$(grep -c . "$RUN_DIR/minibatches")     # the set's minibatches, one a line (build_run.sh)
ENGINE=$(cat "$RUN_DIR/engine")

# The newest checkpoint and the step it resumes at
newest_checkpoint() {
    CKPT=$(find run_output -name checkpoint.pkl -path "*/epoch_*/checkpoint.pkl" 2>/dev/null | sort | tail -1)
    if [ -z "$CKPT" ]; then
        CKPT=run_output/initial_checkpoint.pkl
        STEP=0
    else
        NAME=$(basename "$(dirname "$CKPT")")
        [[ "$NAME" =~ ^epoch_([0-9]+)_minibatch_([0-9]+)$ ]] || { echo "unexpected checkpoint name $NAME" >&2; exit 1; }
        STEP=$(( 10#${BASH_REMATCH[1]} * MB_PER_EPOCH + 10#${BASH_REMATCH[2]} + 1 ))
    fi
}

cd "$RUN_DIR"
newest_checkpoint

echo "step $STEP of $TARGET, resuming from $CKPT"
if [ "$STEP" -ge "$TARGET" ]; then
    echo "target already met, nothing to do"
    exit 0
fi

# A link that finishes no step leaves its successor the same resume point. That is right after a
# node failure, but a failure that repeats would resubmit this allocation without end, so three
# links in a row that start from the same step stop the chain. Delete .chain_starts to retry.
touch .chain_starts
if [ "$(tail -3 .chain_starts | grep -cx "$STEP")" -eq 3 ]; then
    echo "STOPPED: the last three links all started from step $STEP and finished none" >&2
    exit 1
fi
echo "$STEP" >> .chain_starts

REMAINING=$(( TARGET - STEP ))
END=$(squeue -h -j "$SLURM_JOB_ID" -o %e | sort | sed -n 1p)     # one line a component of a heterogeneous job
export CONDIV_ENGINE=$ENGINE
export CONDIV_DEADLINE=$(( $(date -d "$END" +%s) - 600 ))
echo "this link runs up to $REMAINING steps on the $ENGINE engine, until $(date -d @$CONDIV_DEADLINE)"

SUCCESSOR=$(sbatch --parsable --dependency=afterany:$SLURM_JOB_ID $SLURM_ARGS \
                   "$RUN_DIR/train_chain.sbatch" "$RUN_DIR" "$TARGET") \
    || echo "WARNING: successor was not queued, the chain stops after this link"

source "$RUN_DIR/env.sh"
python3 "$RUN_DIR/run_output/ConDiv.py" restart "$CKPT" "$REMAINING"

newest_checkpoint
if [ "$STEP" -ge "$TARGET" ]; then
    echo "target $TARGET reached"
    [ -n "$SUCCESSOR" ] && scancel "$SUCCESSOR"
    if [ -f "$RUN_DIR/after_training.sbatch" ]; then
        sbatch $SLURM_ARGS "$RUN_DIR/after_training.sbatch" \
            || echo "WARNING: after_training.sbatch was NOT submitted; submit it by hand"
    fi
fi
