#!/bin/bash -l
#SBATCH --job-name=naia_reaudit
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 6
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --output=logs/naia_reaudit_%j.out
#SBATCH -p batch
#SBATCH --qos=normal
#
# Re-audit of the Naia SH-SY5Y ATP result (report 09 section 9) with the checks that undid
# finding A in report 13. Criteria and outputs: see the docstring of naia_reaudit.py.
#
#   cd scripts/mc_phenotype_assoc && sbatch launch_naia_reaudit.sh
#
# 1. Phenotype table (build_naia_phenotype.py, HEPG2 panel, the settings of run_naia_assoc.sh).
# 2. mc_phenotype_assoc.py with identical settings on three HEPG2 label sets, in parallel:
#      naia_gresid_3way    metchange/rank_gresid  (g removed before limma; the primary arm)
#      naia_mc_ref_3way    metchange/rank         (the labels of report 09)
#      naia_expr_ref_3way  expr                   (GPR gene sets)
#    Contrasts: ATP_down vs inactive (the report 09 result), ATP_up vs inactive, and
#    ATP_down vs ATP_up.
# 3. naia_reaudit.py on each arm: one-sample decomposition, strata, adjusted contrasts.
# 4. covariate_matched_check.py (1:1 matching on measured cytotoxicity and on n_sig) for the
#    headline set on both MetChange arms, as in report 09 section 9.2.
# Skip steps 1-2 with SKIP_ASSOC=1 when the arms already exist.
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
require_python || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

base="/scratch/users/gsantamaria/test_large_files/metabognn_dev"
labels="$base/results/labels/HEPG2"
sets_dir="$base/results/mc_phenotype_assoc/metabolite_sets"
PH="$base/results/mc_phenotype_assoc/phenotypes_ALL/naia_atp.tsv"
out="$base/results/mc_phenotype_assoc/HEPG2"
audit="$out/naia_reaudit"
job="${SLURM_JOB_ID:-local}"
mkdir -p "$audit"

echo "started $(date '+%F %T') on $(hostname), python $py"
status=0

if [ "${SKIP_ASSOC:-0}" != "1" ]; then
    echo "--- 1. phenotype table ---"
    "$py" -I "$here/build_naia_phenotype.py" --cell HEPG2 --z-flat 1.0 \
        --lincs-perts "$repo/data/LINCS/lincs_unique_perts_HEPG2.tsv" --out "$PH" || exit 1

    run() {   # $1 label dir, $2 sets file, $3 output name
        "$py" -I "$here/mc_phenotype_assoc.py" \
            --labels "$1" --sets "$2" --phenotype "$PH" \
            --mode value --mode sign --mode abs \
            --case ATP_down --control inactive \
            --extra-contrast ATP_up:inactive --extra-contrast ATP_down:ATP_up \
            --out-dir "$out/$3" > "$here/logs/naia_reaudit_${3}_${job}.log" 2>&1
        echo "$3 finished with exit $? at $(date '+%T')"
    }
    echo "--- 2. association, three arms ---"
    run "$labels/metchange/rank_gresid" "$sets_dir/metabolite_sets.tsv" naia_gresid_3way &
    run "$labels/metchange/rank"        "$sets_dir/metabolite_sets.tsv" naia_mc_ref_3way &
    run "$labels/expr"                  "$sets_dir/gene_sets.tsv"       naia_expr_ref_3way &
    wait
fi

echo "--- 3. re-audit ---"
nsig="$labels/expr/fit_info_nsig.csv"
"$py" -I "$here/naia_reaudit.py" --arm-dir "$out/naia_gresid_3way" --sets "$sets_dir/metabolite_sets.tsv" \
    --phenotype "$PH" --nsig-ref "$nsig" --g-labels "$labels/metchange/rank_gresid/g_labels.csv" \
    --out-prefix "$audit/gresid" > "$audit/gresid.out" 2>&1 || status=1
"$py" -I "$here/naia_reaudit.py" --arm-dir "$out/naia_mc_ref_3way" --sets "$sets_dir/metabolite_sets.tsv" \
    --phenotype "$PH" --nsig-ref "$nsig" \
    --out-prefix "$audit/mc_ref" > "$audit/mc_ref.out" 2>&1 || status=1
"$py" -I "$here/naia_reaudit.py" --arm-dir "$out/naia_expr_ref_3way" --sets "$sets_dir/gene_sets.tsv" --gene-sets \
    --phenotype "$PH" --nsig-ref "$nsig" \
    --out-prefix "$audit/expr" > "$audit/expr.out" 2>&1 || status=1

echo "--- 4. matched checks, glycolysis cyto ---"
for arm in naia_gresid_3way naia_mc_ref_3way; do
    "$py" -I "$here/covariate_matched_check.py" \
        --scores "$out/$arm/per_drug_scores.tsv" --phenotype "$PH" \
        --set glycolysis --variant cyto --case ATP_down \
        --covariate z_cytotox --covariate n_sig > "$audit/matched_${arm}.out" 2>&1 || status=1
done

echo "finished $(date '+%F %T'), status $status; outputs in $audit"
exit $status
