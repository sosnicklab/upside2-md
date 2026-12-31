#!/bin/bash
# Push the CG pair-table builder and the inputs it reads to the cluster tree, then show what landed.
#
# Code and inputs only. A build's output stays on the cluster under its own output directory and comes back
# with fetch.sh once the array has finished, so a re-sync never races a running job. A repair's merge base
# is an input by the same rule: the force field it repairs is read, never written, so it is named as the
# optional argument and lands as $TREE/base.h5.
#
#   bash upside4/cluster/sync.sh                            # code and inputs
#   bash upside4/cluster/sync.sh runs/cg_dm_v2/all_v2.h5    # and the force field a repair merges onto
#
# The builder is pure Python: it reads sidechain.h5 and the dry MARTINI itp, writes an h5 of spline
# tables, and never calls the Upside binary. parameters/ff_3.0 ships as the two files it actually
# reads rather than whole, both so the release cannot be confused with a writable copy and so the
# tree stays at a handful of inodes (/beagle3 has a 1.39 M group cap).
set -euo pipefail

REPO=/Users/yinhan/Documents/upside4-md
TREE=/beagle3/trsosnic/yinhan/upside4-md/build
SOCK=$HOME/.ssh/cm-mdw2.sock
HOST=yinhanw@midway2.rcc.uchicago.edu
RSH="ssh -o BatchMode=yes -S $SOCK"

$RSH $HOST -O check >/dev/null 2>&1 || {
    echo "midway2 control socket is down; open it with scratchpad/mdw2_master.exp (one Duo push)" >&2
    exit 1
}

$RSH $HOST "mkdir -p $TREE/tree/py $TREE/tree/parameters/ff_3.0 \
                     $TREE/tree/example/16.MARTINI/dryMARTINI_itp $TREE/logs $TREE/out"

# --delete-excluded as well as --delete, so bytecode a run left in the tree goes away instead of being
# kept out of the transfer and left behind.
rsync -e "$RSH" -a --delete --delete-excluded --exclude '__pycache__' \
    "$REPO/py/" "$HOST:$TREE/tree/py/"
rsync -e "$RSH" -a "$REPO/parameters/ff_3.0/sidechain.h5" "$REPO/parameters/ff_3.0/T_ref_K.dat" \
    "$HOST:$TREE/tree/parameters/ff_3.0/"
rsync -e "$RSH" -a "$REPO/example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp" \
    "$HOST:$TREE/tree/example/16.MARTINI/dryMARTINI_itp/"
rsync -e "$RSH" -a "$REPO/upside4/cluster/pairs.txt" "$REPO/upside4/cluster/tasks.txt" \
    "$REPO/upside4/cluster/repair_tasks.txt" "$REPO/upside4/cluster/cg_pair_shard.sbatch" "$HOST:$TREE/"

if [ $# -gt 0 ]; then
    rsync -e "$RSH" -a "$1" "$HOST:$TREE/base.h5"
fi

echo "--- $TREE ---"
$RSH $HOST "ls -la $TREE; echo; \
            echo \"\$(wc -l < $TREE/pairs.txt) pairs, \$(wc -l < $TREE/tasks.txt) tasks\"; \
            echo \"full build:  --array=0-\$(( (\$(wc -l < $TREE/tasks.txt) + 23) / 24 - 1 )) at BLOCK=24\"; \
            echo \"repair:      --array=0-\$(( (\$(wc -l < $TREE/repair_tasks.txt) + 23) / 24 - 1 )) at BLOCK=24, \
\$(wc -l < $TREE/repair_tasks.txt) tasks\"; \
            find $TREE/tree -type f | wc -l; echo 'files in tree'"
