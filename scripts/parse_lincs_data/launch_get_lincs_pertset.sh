#!/bin/bash --login
#Usage # sbatch launch_get_lincs_pertset.sh <pert_set> [select_only]
#   pert_set:    crispr, shrna or drugs
#   select_only: "select_only" writes the selection (cells, perturbations) and
#                stops, without launching the extractions
# 1. get_lincs_celllist.R counts, per cell line, the wells that get_lincs_exe.R
#    would extract (same rule, lincs_select.R: QC-passing wells, controls of the
#    chosen type, batches with controls);
# 2. select_lincs_targets.py maps CRISPR/shRNA targets to GEM genes and picks
#    the cell lines; the selection is written to data/LINCS/selection/<pert_set>/;
# 3. one launch_get_lincs_generic.sh job per cell line: extraction into
#    cell_matrices/<pert_set>/<cell>/, Ensembl conversion and expression limma
#    (--qc_pass_only, labels in labels/<pert_set>/<cell>/expr_qcpass/).
# MetChange: metchange/metchange_list_launcher.sh <pert_set>.
#SBATCH -N 1
#SBATCH --mail-user=guillem.santamaria@uni.lu
#SBATCH --mail-type=begin,end,fail
#SBATCH --ntasks-per-node=1
#SBATCH --mem=48GB
#SBATCH -c 1
#SBATCH --time=00-02:00:00
#SBATCH -p batch
#SBATCH --qos=normal

set -eo pipefail   # no -u: conda activation scripts read unset variables

pert_set="${1:?usage: sbatch $0 <crispr|shrna|drugs> [select_only]}"
select_only="${2:-}"

project_dir="/home/users/gsantamaria/projects/metabognn_dev/"
proj_dir="/scratch/users/gsantamaria/test_large_files/metabognn_dev/"
lincs_dir="${proj_dir}/data/perturbation/lincs/"
ctrl_file="${lincs_dir}/ctl_predicted_RNAseq_profiles.gctx"
instinfo="${project_dir}/data/LINCS/instinfo_beta.txt"
geneinfo="${project_dir}/data/LINCS/geneinfo_beta.txt"
hgnc="${project_dir}/data/utilities/hgnc_complete_set.txt"
gem_f="${project_dir}/data/GEMs/Human-GEM/model/Human-GEM.xml"
sel_dir="${project_dir}/data/LINCS/selection/${pert_set}/"

# Selection thresholds (select_lincs_targets.py)
min_wells=2      # wells of a perturbation in a cell line for it to count
min_perts=100    # perturbations (GEM targets for CRISPR/shRNA) for a cell line to be extracted
min_ctrl=10      # control wells for a cell line to be extracted

overwrite=false
run_limma=true
limma_workers=64

case "$pert_set" in
    crispr)
        pert_file="${lincs_dir}/xpr_predicted_RNAseq_profiles.gctx"
        ctrls_keep=""
        ctrl_pert_types="ctl_vector"    # non-targeting guides / vectors (UnTrt is ctl_untrt)
        gem_args=(--gem "$gem_f" --hgnc "$hgnc")
        ;;
    shrna)
        pert_file="${lincs_dir}/shRNA_predicted_RNAseq_profiles.gctx"
        ctrls_keep=""
        ctrl_pert_types="ctl_vector"    # EMPTY_VECTOR, GFP, LACZ, LUCIFERASE, RFP, PGW
        gem_args=(--gem "$gem_f" --hgnc "$hgnc")
        ;;
    drugs)
        pert_file="${lincs_dir}/cp_predicted_RNAseq_profiles.gctx"
        ctrls_keep="DMSO"
        ctrl_pert_types=""
        gem_args=()
        ;;
    *)
        echo "Unknown perturbation set '${pert_set}': use crispr, shrna or drugs"
        exit 1
        ;;
esac

mkdir -p "logs/" "$sel_dir"

# 1. Counts per cell line
################################################################################
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate r-4.3.1
sel_args=(--instinfo "$instinfo" --qc_pass_only)
[[ -n "$ctrls_keep" ]] && sel_args+=(--ctrls_keep "$ctrls_keep")
[[ -n "$ctrl_pert_types" ]] && sel_args+=(--ctrl_pert_types "$ctrl_pert_types")
Rscript get_lincs_celllist.R \
    --gctx_pert "$pert_file" \
    --gctx_ctrl "$ctrl_file" \
    "${sel_args[@]}" \
    --out_dir "${sel_dir}/counts"
conda deactivate

# 2. Perturbations and cell lines
################################################################################
export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"
eval "$(micromamba shell hook --shell bash)"
micromamba activate metabolic_drug_repurposing
python select_lincs_targets.py \
    --counts_dir "${sel_dir}/counts" \
    "${gem_args[@]}" \
    --geneinfo "$geneinfo" \
    --min_wells "$min_wells" \
    --min_perts "$min_perts" \
    --min_ctrl "$min_ctrl" \
    --out_dir "$sel_dir"
micromamba deactivate

if [[ "$select_only" == "select_only" ]]; then
    echo "Selection written to ${sel_dir}; no extraction launched."
    exit 0
fi

# 3. One extraction (+ expression limma) job per cell line
################################################################################
perts_f=""
[[ "$pert_set" != "drugs" ]] && perts_f="${sel_dir}/perts.csv"

while IFS=$'\t' read -r cell; do
    echo "Launching ${pert_set} ${cell} extraction..."
    sbatch \
        --job-name="lincs_${pert_set}_${cell}" \
        --output="logs/get_lincs_${pert_set}_${cell}.out" \
        --error="logs/get_lincs_${pert_set}_${cell}.err" \
        launch_get_lincs_generic.sh \
        "$pert_file" \
        "$ctrl_file" \
        "$cell" \
        "$ctrls_keep" \
        "$hgnc" \
        "$gem_f" \
        "$proj_dir" \
        "$overwrite" \
        "$run_limma" \
        "$limma_workers" \
        "$pert_set" \
        "$instinfo" \
        "$perts_f" \
        "$ctrl_pert_types"
done < "${sel_dir}/cells.tsv"
