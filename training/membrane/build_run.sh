#!/bin/bash
# Build a membrane ConDiv run directory (README.md):
#
#     bash build_run.sh RUN_DIR CORE_FF_DIR START_MEMBRANE UPSIDE_INPUT_DIR PDB_LIST
#
# CORE_FF_DIR       the fixed core force field: environment.h5 bb_env.dat sidechain.h5 hbond.h5 sheet rama.dat
# START_MEMBRANE    the membrane.h5 whose cb_energy and hb_energy training starts from
# UPSIDE_INPUT_DIR  build_inputs.py's output; hard-linked (cp -al), so it must be on RUN_DIR's filesystem, and no file
#                   in it is ever edited in place
# PDB_LIST          the training set, first line 'prot'
#
# The run gets this folder's trainer and job scripts, the core trainer's ConDiv.py and rama_basin.py, and training/env.sh.
# It also needs RUN_DIR/slurm.args (on midway2 a link to the partition and node law) and, on a cluster, the engine's
# module loads at the top of RUN_DIR/env.sh. RUN_DIR must lie inside an Upside tree, whose py/ and obj/ the run uses.
# Runs on a login node: initialize reads the inputs and writes the checkpoint, nothing is simulated.
set -euo pipefail
[ $# -eq 5 ] || { sed -n '2,15p' "$0" >&2; exit 1; }
R=$(realpath -m "$1")
FF=$(realpath "$2")
MEMB=$(realpath "$3")
IN=$(realpath "$4")
LIST=$(realpath "$5")
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

[ ! -e "$R" ] || { echo "$R exists" >&2; exit 1; }
mkdir -p "$R/trainer" "$R/init_param"
cp -p "$HERE/ConDivMembrane.py" "$HERE/../ConDiv.py" "$HERE/../rama_basin.py" "$R/trainer/"
cp -p "$HERE/train_chain.sbatch" "$HERE/relax.sbatch" "$HERE/../env.sh" "$R/"
cp -p "$LIST" "$R/pdb_list"
cp -al "$IN" "$R/upside_input"
for f in bb_env.dat environment.h5 hbond.h5 sheet sidechain.h5 rama.dat; do
    cp -p "$FF/$f" "$R/init_param/$f"
done
cp -p "$MEMB" "$R/init_param/membrane_start.h5"
echo "== sources"
md5sum "$R"/trainer/* "$R/pdb_list" "$R"/init_param/*
echo "upside_input files: $(ls "$R/upside_input" | wc -l)"

cd "$R"
set +u; source "$R/env.sh"; set -u
echo "== engine: UPSIDE_HOME $UPSIDE_HOME, upside $(md5sum "$UPSIDE_HOME/obj/upside" | cut -c1-8), libupside.so $(md5sum "$UPSIDE_HOME/obj/libupside.so" | cut -c1-8)"
echo "== initialize"
python3 "$R/trainer/ConDivMembrane.py" initialize "$R/init_param" "$R/init_param/membrane_start.h5" \
    "$R/upside_input" "$R/pdb_list" "$R/run_output" > "$R/initialize.log" 2>&1
tail -8 "$R/initialize.log"
md5sum "$R"/run_output/*.py
echo BUILD DONE
