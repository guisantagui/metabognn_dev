#!/bin/bash -l
#SBATCH --job-name=tahoe_pseudobulk
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --array=0-33%8
#SBATCH --output=logs/tahoe_pseudobulk_%A_%a.out
#SBATCH -p batch
#SBATCH --qos=normal
#
# Tahoe-100M pseudobulk (build_tahoe_pseudobulk.py). Use submit_tahoe_pseudobulk.sh, which submits
# both steps; or by hand, from scripts/tahoe:
#
#   sbatch launch_tahoe_pseudobulk.sh                       # step 1: array, one task per 100 shards
#   sbatch --array=0 --mem=32G launch_tahoe_pseudobulk.sh merge   # step 2: when every task is done
#
# Step 1: task i downloads shards [100 i, 100 i + 100), one at a time, sums them into
#   <work>/partials/chunk_<start>_<end>.npz and deletes each shard as soon as it is read. At most
#   8 tasks run together (--array ...%8), so at most 8 shards (under 1 GB) are on disk at once.
#   A task whose partial exists does nothing, so after a failure just resubmit the same line
#   (or only the failed tasks: sbatch --array=5,12 launch_tahoe_pseudobulk.sh).
# Step 2: sums the partials per sample x cell line, runs the checks, writes counts_plate<k>.npz,
#   groups.tsv, genes.tsv and merge_log.txt, and deletes the partials if every check passes.
# CHUNK (shards per task, default 100) must be the same in every task of a run; with another
# value set --array to 0-<ceil(3388 / CHUNK) - 1>.
set -uo pipefail

work="/scratch/users/gsantamaria/test_large_files/metabognn_dev/data/tahoe/pseudobulk"
obs="/scratch/users/gsantamaria/test_large_files/metabognn_dev/data/tahoe/metadata/obs_metadata.parquet"
py="/work/projects/car_t_methylome/software/micromamba/envs/metabolic_drug_repurposing/bin/python3"
here="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$here" || exit 1
[ -f build_tahoe_pseudobulk.py ] || { echo "submit from scripts/tahoe" >&2; exit 1; }
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}

echo "started $(date '+%F %T') on $(hostname)"
if [ "${1:-shards}" = "merge" ]; then
    "$py" build_tahoe_pseudobulk.py merge --work "$work" --obs "$obs" --delete-partials
else
    chunk="${CHUNK:-100}"
    start=$(( ${SLURM_ARRAY_TASK_ID:?run as an array job} * chunk ))
    "$py" build_tahoe_pseudobulk.py shards --work "$work" --start "$start" --end $(( start + chunk ))
fi
status=$?
echo "finished $(date '+%F %T'), exit $status"
exit $status
