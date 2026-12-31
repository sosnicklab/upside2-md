#!/bin/bash
# A block of the CG-DM side-chain pair force field: one Slurm job, many single-threaded workers.
#
# Each line of the task list is one fit group: a residue-type pair, the form the PMF gate chose for it
# (upside4/plan.md), and which rotamer state of residue A to build. The largest group is 6 fits.
# tasks.txt is the whole force field, 843 lines over 3,570 fits. repair_tasks.txt is the 17 type pairs the
# gate sent back, 93 lines over 336 fits: the 9 it promoted from F0b to F4b and the 8 homotypic pairs that
# gain from the paired-product form (upside4/findings.md 4.18).
#
# Why the work is packed rather than submitted as 843 array tasks: broadwl's QOS allows MaxSubmitPU=500
# and MaxJobsPU=100 (MaxTRESPU=cpu=2800,node=100), measured 2026-12-30, so `sbatch --array=0-842` is
# refused with QOSMaxSubmitJobPerUserLimit, and even inside the submit limit a 1-core-per-task array would
# run only 100 cores at once. One job per node running WORKERS workers over a BLOCK of lines keeps the job
# count near 36, runs about 860 cores at once, gives each worker about 2.3 GB, and writes 843 files
# instead of 1,686.
#
# Each worker is independent: its fits are drawn from streams keyed to the pair and the states, not to any
# list position, so the result does not depend on how the work was split or on which worker ran it.
#
#   source .venv/bin/activate && bash upside4/cluster/sync.sh
#   # pilot: one group, one worker, to measure Broadwell minutes per fit and MaxRSS
#   sbatch $(cat /project/trsosnic/yinhan/slurm/midway2.args) \
#       --export=ALL,BLOCK=1,WORKERS=1 --cpus-per-task=1 --mem=4G --array=0 cg_pair_shard.sbatch
#   # repair: 4 jobs of 24 groups, one task per worker
#   sbatch $(cat /project/trsosnic/yinhan/slurm/midway2.args) \
#       --export=ALL,TASKS=repair_tasks.txt,OUT=out_repair --time=04:00:00 --array=0-3 cg_pair_shard.sbatch
#   # full build: 36 jobs of 24 groups
#   sbatch $(cat /project/trsosnic/yinhan/slurm/midway2.args) --array=0-35 cg_pair_shard.sbatch
#
# The partition and the node exclusions come from midway2.args on the command line, which is the one place
# a midway2 node list is written (AGENTS.md). Never put --partition or --exclude in here.
#
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=cgdm_pair
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=28
#SBATCH --mem=56G
#SBATCH --output=/beagle3/trsosnic/yinhan/upside4-md/build/logs/cgdm_pair_%A_%a.out
set -euo pipefail

TREE=/beagle3/trsosnic/yinhan/upside4-md/build

# Overridable so the pilot can run one group on one core through this same script, which is the point of
# a pilot: it must measure what the full build will do, and so a repair runs the piloted path over its own
# task list and into its own output directory rather than through a script of its own.
BLOCK=${BLOCK:-24}
WORKERS=${WORKERS:-24}
TASKS=${TASKS:-tasks.txt}
OUT=${OUT:-out}

# The shared deployment's venv is used read-only, as a python 3.9.18 that carries torch 2.6.0+cpu,
# h5py 3.14.0, numpy 1.23.5 and scipy 1.13.1 (verified 2026-12-30). Nothing in this job touches the
# Upside 2 tree or its binary; PYTHONPATH is overridden to this branch's py/ so only Upside 4 code runs.
source /beagle3/trsosnic/yinhan/upside2-md/env_shared.sh
export PYTHONPATH="$TREE/tree/py"
export UPSIDE_SKIP_SOURCE_SH=1

# One core per worker. torch would otherwise take 28 threads each and the node would thrash.
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

# No bytecode into the shipped tree: every worker imports the same modules, so hundreds of them would
# write the same __pycache__ files on GPFS at once, for metadata churn and no gain.
export PYTHONDONTWRITEBYTECODE=1

mkdir -p "$TREE/$OUT"
total=$(wc -l < "$TREE/$TASKS")
first=$(( SLURM_ARRAY_TASK_ID * BLOCK ))
last=$(( first + BLOCK - 1 ))
[ "$last" -ge "$total" ] && last=$(( total - 1 ))
[ "$first" -lt "$total" ] || { echo "array index $SLURM_ARRAY_TASK_ID starts past $TASKS" >&2; exit 1; }
echo "job $SLURM_ARRAY_JOB_ID task $SLURM_ARRAY_TASK_ID: lines $first-$last of $TASKS ($total), \
$WORKERS workers on $(hostname), started $(date)"

export TREE TASKS OUT
build_one() {
    read -r pair form state <<<"$(sed -n "$(( $1 + 1 ))p" "$TREE/$TASKS")"
    out="$TREE/$OUT/shard_${pair}_${form}_s${state}.h5"
    log="$TREE/logs/fit_${pair}_${form}_s${state}.log"
    echo "  line $1: $pair $form state_a=$state -> $(basename "$out")"
    python3 -u "$TREE/tree/py/cg_pair_build.py" \
        --force-field ff_3.0 --upside-home "$TREE/tree" \
        --form "$form" --pairs "$pair" --state-a "$state" \
        --threads 1 --device cpu --out "$out" > "$log" 2>&1
}
export -f build_one

status=0
seq "$first" "$last" | xargs -P "$WORKERS" -I{} bash -c 'build_one {}' || status=$?

made=0
for line in $(seq "$first" "$last"); do
    read -r pair form state <<<"$(sed -n "$(( line + 1 ))p" "$TREE/$TASKS")"
    [ -f "$TREE/$OUT/shard_${pair}_${form}_s${state}.h5" ] && made=$(( made + 1 )) \
        || echo "  MISSING: $pair $form state_a=$state (see logs/fit_${pair}_${form}_s${state}.log)" >&2
done
echo "job $SLURM_ARRAY_JOB_ID task $SLURM_ARRAY_TASK_ID: $made of $(( last - first + 1 )) built, \
xargs status $status, finished $(date)"
exit "$status"
