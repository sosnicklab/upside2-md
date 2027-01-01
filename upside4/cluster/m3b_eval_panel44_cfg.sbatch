#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m3b_p44_cfg
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=28
#SBATCH --mem=56G
#SBATCH --time=02:00:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m3b_build/logs/%x_%j.out
# Build held-out panel44 configs using trained Stage A tables from a pilot run (CPU broadwl).
# Usage: sbatch $(cat /project/trsosnic/yinhan/slurm/midway2.args) m3b_eval_panel44_cfg.sbatch <tables_dir> <out_cfg_dir>
set -euo pipefail

TABLES=$1
OUT_CFG=$2

B=/project/trsosnic/yinhan/upside4/m3b_build
source /project/trsosnic/yinhan/upside4/env_upside4.sh
export UPSIDE_HOME=$B
export PATH=$B/obj:$PATH
export PYTHONPATH=$B/py:$B
export LD_LIBRARY_PATH=$B/obj:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

DOM=/project/trsosnic/yinhan/ff3_selection/domains
LIST=/project/trsosnic/yinhan/upside4/m3a/panel44.domains
mkdir -p "$OUT_CFG"

python3 -W ignore - "$TABLES" "$OUT_CFG" "$DOM" "$LIST" "$SLURM_CPUS_PER_TASK" <<'PY'
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
sys.path.insert(0, str(Path.cwd() / "py"))
sys.path.insert(0, str(Path.cwd()))
from upside4.cg_dm_config import cg_dm_config

tables, out_cfg, dom, dom_list, n_proc = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), int(sys.argv[5])
codes = [ln.strip() for ln in dom_list.read_text().splitlines() if ln.strip()]

def _build(code):
    cg_dm_config(
        dom / f"{code}.fasta",
        out_cfg / f"{code}.up",
        initial_structure=dom / f"{code}.initial.npy",
        force_field="ff_3.0",
        pair_table=tables / "sidechain_pair.h5",
        bb_sc_table=tables / "bb_sc.h5",
        stage_a_table=tables / "stage_a.h5",
    )
    return code

with ProcessPoolExecutor(max_workers=n_proc) as ex:
    done = list(ex.map(_build, codes))
print(f"BUILT {len(done)}/{len(codes)} held-out panel44 configs into {out_cfg}")
PY
