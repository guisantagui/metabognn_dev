#!/bin/bash
# Submits both steps of the Tahoe-100M pseudobulk: the download-and-sum array, then the merge,
# which starts only if every array task succeeded. Run from scripts/tahoe on a login node:
#   bash submit_tahoe_pseudobulk.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
mkdir -p logs
a=$(sbatch --parsable launch_tahoe_pseudobulk.sh)
m=$(sbatch --parsable --dependency=afterok:"${a%%_*}" --array=0 --mem=32G \
           --job-name=tahoe_pseudobulk_merge launch_tahoe_pseudobulk.sh merge)
echo "array job ${a} (34 tasks, 8 at a time); merge job ${m} runs after it"
echo "if an array task fails the merge stays pending: resubmit the failed tasks, cancel ${m}, and submit the merge by hand"
