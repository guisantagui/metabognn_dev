#!/bin/bash -l
#SBATCH --job-name=mmp_energy_gresid
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 6
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --output=logs/mmp_energy_gresid_%j.out
#SBATCH -p batch
#SBATCH --qos=normal
#
# MMP association of the energy subsystems on the g-removed MetChange labels (report 14).
#
#   cd scripts/mc_phenotype_assoc && sbatch launch_mmp_energy_gresid.sh
#
# 1. fit_info_nsig.csv for metchange/rank_gresid (launch_limma_DE_HEPG2_mc_gresid.sh,
#    unlike the generic launcher, does not write it).
# 2. mc_phenotype_assoc.py with identical settings on three label sets, run in parallel:
#      attene_gresid_3way    metchange/rank_gresid  (g removed before limma)
#      attene_mc_ref_3way    metchange/rank         (as reports 09-13)
#      attene_expr_ref_3way  expr                   (gene sets)
#    Contrasts: MMP_down vs inactive (finding A), MMP_up vs inactive, and MMP_down vs
#    MMP_up. The last compares two active groups, so the responsiveness difference that
#    drives the inactive-reference contrasts (report 13 section 5) mostly drops out.
set -uo pipefail

marker="scripts/mc_phenotype_assoc/mc_phenotype_assoc.py"
here=""
for start in "${SLURM_SUBMIT_DIR:-}" "$PWD"; do
    [ -n "$start" ] || continue
    d="$(cd "$start" 2>/dev/null && pwd)" || continue
    while [ -n "$d" ] && [ "$d" != "/" ]; do
        if [ -f "$d/$marker" ]; then here="$d/scripts/mc_phenotype_assoc"; repo="$d"; break 2; fi
        d="$(dirname "$d")"
    done
done
[ -n "$here" ] || { echo "cannot find $marker above the submit directory" >&2; exit 1; }
cd "$here"; mkdir -p logs
. "$here/python_env.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

base="/scratch/users/gsantamaria/test_large_files/metabognn_dev"
labels="$base/results/labels/HEPG2"
sets_dir="$base/results/mc_phenotype_assoc/metabolite_sets"
PH="$base/results/mc_phenotype_assoc/phenotypes_ALL/attene_ramos_mmp.tsv"
out="$base/results/mc_phenotype_assoc/HEPG2"

echo "started $(date '+%F %T') on $(hostname)"

if [ ! -f "$labels/metchange/rank_gresid/fit_info_nsig.csv" ]; then
    echo "--- n_sig for rank_gresid ---"
    "$py" -I "$repo/scripts/compute_labels/check_limma_nsign_vs_nsamps.py" --dir "$labels/metchange/rank_gresid" || exit 1
fi

run() {   # $1 label dir, $2 sets file, $3 output name
    "$py" -I "$here/mc_phenotype_assoc.py" \
        --labels "$1" --sets "$2" --phenotype "$PH" \
        --mode value --mode sign --mode abs \
        --case MMP_down --control inactive \
        --extra-contrast MMP_up:inactive --extra-contrast MMP_down:MMP_up \
        --out-dir "$out/$3" > "$here/logs/mmp_energy_${3}_${SLURM_JOB_ID:-local}.log" 2>&1
    echo "$3 finished with exit $? at $(date '+%T')"
}

run "$labels/metchange/rank_gresid" "$sets_dir/metabolite_sets.tsv" attene_gresid_3way &
run "$labels/metchange/rank"        "$sets_dir/metabolite_sets.tsv" attene_mc_ref_3way &
run "$labels/expr"                  "$sets_dir/gene_sets.tsv"       attene_expr_ref_3way &
wait
echo "finished $(date '+%F %T')"
