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
# --ntasks must equal the minibatch size (ConDiv.py minibatch_size, 57) and --cpus-per-task the systems per protein
# (14: restrained native, 12 free replicas, SARW); each task is one protein worker dispatched by srun.
#
# The successor is queued BEFORE training starts, as insurance: a wall kill is SIGKILL and cannot submit anything, so
# a link that dies would otherwise end the chain silently. The link that reaches the target cancels that successor
# and submits <run_dir>/after_training.sbatch, if the run has one. It is submitted from here rather than from a
# successor because a successor asks for this job's 798 CPUs and can wait hours in the queue to run one sbatch.
#
# The driver is the run directory's own copy of ConDiv.py, written at initialisation, so a run is never continued by
# later code.

set -eo pipefail
RUN_DIR="$(cd "${1:?usage: sbatch train_chain.sbatch <run_dir> <target_steps>}" && pwd)"
TARGET="${2:?usage: sbatch train_chain.sbatch <run_dir> <target_steps>}"
TRAIN_DIR="$(cd "$RUN_DIR/.." && pwd)"     # run dirs live directly under training/
SLURM_ARGS=$(cat "$RUN_DIR/slurm.args")

MB_PER_EPOCH=8             # the 456-protein set at 57 a step
STEPS_PER_LINK=38          # a step is its slowest protein, up to ~54 min (1rlw, the start probe), so <= ~34 h in the 36 h wall

cd "$RUN_DIR"
CKPT=$(find run_output -name checkpoint.pkl -path "*/epoch_*/checkpoint.pkl" 2>/dev/null | sort | tail -1)
if [ -z "$CKPT" ]; then
    CKPT=run_output/initial_checkpoint.pkl
    STEP=0
else
    NAME=$(basename "$(dirname "$CKPT")")
    [[ "$NAME" =~ ^epoch_([0-9]+)_minibatch_([0-9]+)$ ]] || { echo "unexpected checkpoint name $NAME" >&2; exit 1; }
    STEP=$(( 10#${BASH_REMATCH[1]} * MB_PER_EPOCH + 10#${BASH_REMATCH[2]} + 1 ))
fi

echo "step $STEP of $TARGET, resuming from $CKPT"
if [ "$STEP" -ge "$TARGET" ]; then
    echo "target already met, nothing to do"
    exit 0
fi

# A link that finishes no step leaves its successor the same resume point. That is right after a
# node failure, but a failure that repeats would resubmit these 798 CPUs without end, so three
# links in a row that start from the same step stop the chain. Delete .chain_starts to retry.
touch .chain_starts
if [ "$(tail -3 .chain_starts | grep -cx "$STEP")" -eq 3 ]; then
    echo "STOPPED: the last three links all started from step $STEP and finished none" >&2
    exit 1
fi
echo "$STEP" >> .chain_starts

# The last link runs only the steps that remain.
REMAINING=$(( TARGET - STEP ))
if [ "$REMAINING" -lt "$STEPS_PER_LINK" ]; then
    STEPS_PER_LINK=$REMAINING
fi
echo "this link runs $STEPS_PER_LINK steps"

SUCCESSOR=$(sbatch --parsable $SLURM_ARGS --dependency=afterany:$SLURM_JOB_ID \
                   "$RUN_DIR/train_chain.sbatch" "$RUN_DIR" "$TARGET") \
    || echo "WARNING: successor was not queued, the chain stops after this link"

source "$RUN_DIR/env.sh"
python3 "$RUN_DIR/run_output/ConDiv.py" restart "$CKPT" "$STEPS_PER_LINK"

if [ "$STEPS_PER_LINK" -eq "$REMAINING" ]; then
    echo "target $TARGET reached"
    [ -n "$SUCCESSOR" ] && scancel "$SUCCESSOR"
    if [ -f "$RUN_DIR/after_training.sbatch" ]; then
        sbatch $SLURM_ARGS "$RUN_DIR/after_training.sbatch" \
            || echo "WARNING: after_training.sbatch was NOT submitted; submit it by hand"
    fi
fi
