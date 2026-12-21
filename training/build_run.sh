#!/bin/bash
# Build and seed a ConDiv run directory from this folder (README.md):
#
#     bash build_run.sh RUN_DIR START_FF_DIR START_MAP UPSIDE_INPUT_DIR SET_DIR ENGINE
#
# START_FF_DIR  the start's five files: environment.h5 bb_env.dat sidechain.h5 hbond.h5 sheet
# START_MAP     the start's Ramachandran library; UPSIDE_INPUT_DIR/rama.dat must equal it, since initialize reads the
#               inputs' copy as the depths' base
# UPSIDE_INPUT_DIR  per protein <code>.fasta, <code>.initial.pkl, <code>.chi, plus rama.dat; hard-linked (cp -al), so
#               it must be on RUN_DIR's filesystem, and no file in it is ever edited in place
# SET_DIR       the training set: pdb_list (with any crops) and minibatches, its deal (sets/<name>/), both copied into
#               RUN_DIR
# ENGINE        cpu or gpu, the visits' sampler (RUN_DIR/engine); either trains the same force field
#
# The run gets this folder's trainer and job scripts; it also needs RUN_DIR/slurm.args (the cluster's sbatch flags,
# with the GPU tasks for a gpu run, train_chain.sbatch) and, on a cluster, the engine's module loads at the top of
# RUN_DIR/env.sh. Runs on a login node: initialize and the seed read the inputs and write the checkpoint, nothing is
# simulated.
set -euo pipefail
[ $# -eq 6 ] || { sed -n '2,17p' "$0" >&2; exit 1; }
R=$(realpath -m "$1")
FF=$(realpath "$2")
FF_MAP=$(realpath "$3")
IN=$(realpath "$4")
SET=$(realpath "$5")
ENGINE=$6
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

[ ! -e "$R" ] || { echo "$R exists" >&2; exit 1; }
[ "$ENGINE" = cpu ] || [ "$ENGINE" = gpu ] || { echo "ENGINE is $ENGINE, not cpu or gpu" >&2; exit 1; }
cmp -s "$FF_MAP" "$IN/rama.dat" || { echo "$IN/rama.dat is not $FF_MAP" >&2; exit 1; }
mkdir -p "$R/trainer" "$R/init_param"
cp -p "$HERE/ConDiv.py" "$HERE/rama_basin.py" "$R/trainer/"
cp -p "$HERE/train_chain.sbatch" "$HERE/relax.sbatch" "$HERE/env.sh" "$R/"
cp -p "$SET/pdb_list" "$SET/minibatches" "$R/"
echo "$ENGINE" > "$R/engine"
cp -al "$IN" "$R/upside_input"
for f in bb_env.dat environment.h5 hbond.h5 sheet sidechain.h5; do
    cp -p "$FF/$f" "$R/init_param/$f"
done
echo "== sources"
md5sum "$R/trainer/ConDiv.py" "$R/trainer/rama_basin.py" "$R/pdb_list" "$R/minibatches" "$FF_MAP" \
       "$R/upside_input/rama.dat" "$R"/init_param/*
echo "upside_input files: $(ls "$R/upside_input" | wc -l)"

cd "$R"
set +u; source "$R/env.sh"; set -u
echo "== engine: UPSIDE_HOME $UPSIDE_HOME, upside $(md5sum "$UPSIDE_HOME/obj/upside" | cut -c1-8), libupside.so $(md5sum "$UPSIDE_HOME/obj/libupside.so" | cut -c1-8)"
echo "== initialize"
python3 "$R/trainer/ConDiv.py" initialize "$R/init_param" "$R/upside_input" "$R/pdb_list" "$R/minibatches" \
    "$R/run_output" > "$R/initialize.log" 2>&1
tail -5 "$R/initialize.log"
echo "== seed"
python3 -I "$HERE/seed.py" "$R" "$FF" "$FF_MAP"
md5sum "$R/run_output/ConDiv.py" "$R/run_output/rama_basin.py" "$R/run_output/rama_round_00.dat"
echo BUILD DONE
