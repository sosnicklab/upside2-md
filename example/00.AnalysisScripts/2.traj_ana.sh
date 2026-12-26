#!/bin/bash

source ../../source.sh

# checkme: defaults when run alone; analysis.sh passes its own settings
pdb_id=${pdb_id:-glpG-RKRK-79HIS}
sim_id=${sim_id:-memb_test}
n_rep=${n_rep:-48}

work_dir=./
input_dir=$work_dir/inputs
output_dir=$work_dir/outputs
run_dir=$output_dir/$sim_id

ref=$input_dir/$pdb_id.up

if [ ! -d results ]; then
    mkdir results
fi

script_dir=$(cd $(dirname $0) && pwd)

for i in $(seq 0 $((n_rep-1)))
do
    traj=$output_dir/$sim_id/$pdb_id.run.$i.up
    python $script_dir/helpers/get_info_from_upside_traj.py $traj results/${pdb_id}_${sim_id}_$i
    python $UPSIDE_HOME/py/extract_vtf.py $traj results/${pdb_id}_${sim_id}_$i.vtf
done
