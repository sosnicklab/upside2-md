#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m3b_par_cfg
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m3b_build/logs/%x_%j.out
# M3b parity configs (CPU, broadwl): build nonzero random Stage A configs (3-atom & 4-atom) for chig & ubq.
set -euo pipefail

source /project/trsosnic/yinhan/upside4/env_upside4.sh
B=/project/trsosnic/yinhan/upside4/m3b_build
export UPSIDE_HOME="$B"
export PYTHONPATH="$B/py:$B"
cd "$B"

SMOKE=/project/trsosnic/yinhan/upside4/runs/m2_smoke_66520901
mkdir -p "$B/parity"

python3 - <<'EOF'
from pathlib import Path
import numpy as np
from cg_stage_a import CGStageALayout, write_zero_stage_a_h5
from upside4.cg_dm_config import cg_dm_config

B = Path("/project/trsosnic/yinhan/upside4/m3b_build")
SMOKE = Path("/project/trsosnic/yinhan/upside4/runs/m2_smoke_66520901")
pair_h5 = B / "parameters/cg_dm/sidechain_pair.h5"
bb_h5 = B / "parameters/cg_dm/bb_sc.h5"

sa0 = write_zero_stage_a_h5(B / "parity/sa0.h5", pair_h5)
lay = CGStageALayout(sa0, train_weights=True)
rng = np.random.default_rng(7)
sa_nz = B / "parity/sa_nz.h5"
lay.write(rng.normal(0.0, 0.2, size=lay.size), sa_nz)

for prot in ("chig", "ubq"):
    for apr, intgo in ((3, False), (4, True)):
        out = B / f"parity/{prot}_sa_nz_{apr}.up"
        cg_dm_config(SMOKE / f"{prot}.fasta", out, initial_structure=SMOKE / f"{prot}.initial.npy",
                     pair_table=pair_h5, bb_sc_table=bb_h5, stage_a_table=sa_nz, integrated_o=intgo)
        print("WROTE", out, flush=True)
EOF
echo DONE
