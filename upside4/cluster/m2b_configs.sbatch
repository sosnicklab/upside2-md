#!/bin/bash
#SBATCH --account=pi-trsosnic
#SBATCH --job-name=m2b_configs
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=14
#SBATCH --mem=28G
#SBATCH --time=01:00:00
#SBATCH --output=/project/trsosnic/yinhan/upside4/m2b/logs/%x_%j.out
# M2b step 1 (CPU): the CG-DM config of every domain of the two ff3.0 release panels.
#
# Config writing is CPU work and stays off the GPU nodes (AGENTS.md).  One upside_config.py per domain,
# fourteen at a time; the domains are read from ff3_selection and never written.
#
#   sbatch $(cat /project/trsosnic/yinhan/slurm/midway2.args) m2b_configs.sbatch
set -euo pipefail

source /project/trsosnic/yinhan/upside4/env_upside4.sh
cd /project/trsosnic/yinhan/upside4

SEL=/project/trsosnic/yinhan/ff3_selection
M2B=/project/trsosnic/yinhan/upside4/m2b

for panel in panel44:domains mdcath89:domains_mdcath; do
    name=${panel%%:*}
    dir=$SEL/${panel##*:}
    ls $dir/*.native.npz | xargs -n 1 basename | sed 's/\.native\.npz$//' | sort > $M2B/$name.domains
    echo "$name: $(wc -l < $M2B/$name.domains) domains from $dir"
    xargs -a $M2B/$name.domains -n 1 -P "$SLURM_CPUS_PER_TASK" -I{} \
        python3 upside4/m2b_panel.py configs "$dir" "$M2B/configs/$name" --domains {}
    echo "$name: $(ls $M2B/configs/$name/*.up | wc -l) configs written"
done
echo DONE
