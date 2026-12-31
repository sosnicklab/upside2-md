#!/bin/bash
# Merge the finished build's shards on the cluster and bring back the one merged file.
#
# The merge is assembly, not fitting: it reads each shard's datasets and writes them into one file,
# seconds of work on the small files a build leaves, so it runs on the login node rather than as a job. It
# refuses a force field with a pair missing, which is the check that the build finished whole.
#
#   bash upside4/cluster/fetch.sh runs/cg_dm_v2/all_v2.h5
#   TASKS=repair_tasks.txt OUT=out_repair BASE=1 bash upside4/cluster/fetch.sh runs/cg_dm_v3/all_v3.h5
#
# A repair names only the pairs it rebuilt, so BASE=1 puts the force field sync.sh shipped as base.h5 ahead
# of the shards and the repair replaces those pairs in it. Without a base the task list must cover every
# pair or the completeness check refuses the merge.
set -euo pipefail

REPO=/Users/yinhan/Documents/upside4-md
TREE=/beagle3/trsosnic/yinhan/upside4-md/build
SOCK=$HOME/.ssh/cm-mdw2.sock
HOST=yinhanw@midway2.rcc.uchicago.edu
RSH="ssh -o BatchMode=yes -S $SOCK"
OUT_FILE=${1:?usage: fetch.sh <local destination .h5>}
TASKS=${TASKS:-tasks.txt}
OUT=${OUT:-out}
BASE=${BASE:-}

$RSH $HOST -O check >/dev/null 2>&1 || {
    echo "midway2 control socket is down; open it with scratchpad/mdw2_master.exp (one Duo push)" >&2
    exit 1
}

# Every expected name is checked on its own. Counting files instead would both miss a task whose output
# is absent while a stale file sits beside it, and refuse a correct force field after a form repair,
# which deliberately leaves a pair with a file under each form.
echo "--- shards present ---"
missing=$($RSH $HOST "cd $TREE && while read -r pair form state; do \
    [ -f $OUT/shard_\${pair}_\${form}_s\${state}.h5 ] || echo \"\$pair \$form state_a=\$state\"; \
    done < $TASKS")
if [ -n "$missing" ]; then
    echo "the build has not finished; missing:" >&2
    echo "$missing" | sed 's/^/  /' >&2
    exit 1
fi
echo "all $($RSH $HOST "wc -l < $TREE/$TASKS") expected shards are present"

# Base first, then F0b shards, then F4b. `merge_tables` lets a later shard replace an earlier one pair by
# pair and move a pair between the two forms, so this order is what applies the gate's verdict: the pairs
# it promoted arrive from the repair shards as F4b and leave the base's `short/f0b`. Within one build each
# pair has a single form, so the F0b-before-F4b order is a no-op there.
# nullglob so a build with no pair under one of the two forms expands to nothing rather than to a literal
# pattern that h5py would then fail to open.
echo "--- merging ---"
$RSH $HOST "source /beagle3/trsosnic/yinhan/upside2-md/env_shared.sh >/dev/null 2>&1; \
            export PYTHONPATH=$TREE/tree/py PYTHONDONTWRITEBYTECODE=1; \
            shopt -s nullglob; \
            python3 -u $TREE/tree/py/cg_pair_build.py --force-field ff_3.0 \
                --upside-home $TREE/tree --out $TREE/sidechain_pair.h5 \
                --merge ${BASE:+$TREE/base.h5} \
                    $TREE/$OUT/shard_*_F0b_s*.h5 $TREE/$OUT/shard_*_F4b_s*.h5"

rsync -e "$RSH" -a "$HOST:$TREE/sidechain_pair.h5" "$OUT_FILE"
echo "--- $OUT_FILE ---"
ls -la "$OUT_FILE"
