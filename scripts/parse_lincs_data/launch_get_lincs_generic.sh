#!/bin/bash
#Usage # sbatch [this script]
#Name of the job
#SBATCH --mem=150G
#SBATCH --time=00-15:00:00
#SBATCH --mail-user=guillem.santamaria@uni.lu
#SBATCH --mail-type=begin,end,fail
#SBATCH --ntasks-per-node=1
#Define sdout path
#Define sderr path
#Define the queue (Quality Of Service) to which the task shall be submitted to
#SBATCH --partition=batch

# Input arguments
################################################################################

pert_file="$1"
ctrl_file="$2"
cell="$3"
ctrls_keep="$4"
hgnc="$5"
gem_f="$6"
proj_dir="$7"
overwrite="$8"
run_limma="$9"
limma_workers="${10}"
# Optional arguments (for CRISPR / shRNA; drugs work as before without them):
#  11 pert_set         drugs (default), crispr or shrna: subdirectory of
#                      cell_matrices/ and labels/
#  12 instinfo         LINCS2020 instinfo_beta.txt: keep only wells with
#                      qc_pass == 1 (get_lincs_exe.R --qc_pass_only), and fit
#                      limma with --qc_pass_only too (labels in expr_qcpass/)
#  13 perts_f          CSV (index + column pert) of the perturbations to keep
#                      (e.g. GEM target genes, from select_lincs_targets.py)
#  14 ctrl_pert_types  control instinfo pert_types to keep (e.g. ctl_vector)
pert_set="${11:-drugs}"
instinfo="${12:-}"
perts_f="${13:-}"
ctrl_pert_types="${14:-}"


# Setting up output directory
################################################################################

out_dir="${proj_dir}/data/perturbation/lincs/cell_matrices/${pert_set}/"

extra_args=()
qc_pass=""
if [[ -n "$instinfo" ]]; then
    extra_args+=(--instinfo "$instinfo" --qc_pass_only)
    qc_pass="qc_pass"
fi
[[ -n "$ctrls_keep" ]] && extra_args+=(--ctrls_keep "$ctrls_keep")
[[ -n "$perts_f" ]] && extra_args+=(--drugs "$perts_f")
[[ -n "$ctrl_pert_types" ]] && extra_args+=(--ctrl_pert_types "$ctrl_pert_types")

out_dir_cell="${out_dir}/${cell}/"

mkdir -p "$out_dir_cell"

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate r-4.3.1

# Extract data from LINCS
################################################################################

if [[ ! -f "${out_dir_cell}/expr.csv" || $overwrite == true ]]; then
    echo "Extracting ${cell} expression data from LINCS GCTX files..."
    Rscript get_lincs_exe.R \
        --gctx_pert "$pert_file" \
        --gctx_ctrl "$ctrl_file" \
        --cell "$cell" \
        "${extra_args[@]}" \
        --out_dir "$out_dir_cell" \
        || { echo "LINCS extraction failed for ${cell}"; exit 1; }
else
    echo "expr.csv already exists in ${out_dir_cell}. Skipping extraction of ${cell} data."
fi

conda deactivate

# Translate symbols to ENSEMBL
################################################################################

# Convert symbols to ensembl_gene_id
export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"
eval "$(micromamba shell hook --shell bash)"

if [[ ! -f "${out_dir_cell}/expr_ensembl.csv" || $overwrite == true ]]; then
    echo "Converting ${cell} expr.csv HGNC gene symbols to ENSEMBL gene IDs..."
    micromamba activate metabolic_drug_repurposing

    python expr_symb_to_ensembl.py \
        --expr "${out_dir_cell}expr.csv" \
        --hgnc "$hgnc" \
        --gem "$gem_f" \
        --symbol_col "V1" \
        --is_log2 \
        --out_dir "$out_dir_cell" \
        || { echo "ENSEMBL conversion failed for ${cell}"; exit 1; }
    micromamba deactivate
else
    echo "expr_ensembl.csv already exists in ${out_dir_cell}. Skipping conversion to ENSEMBL gene IDs of ${cell} data..."
fi

# Compute DEGs with limma
################################################################################
expr_dir="${proj_dir}/results/labels/${pert_set}/${cell}/expr${qc_pass:+_qcpass}"
log2FC="${expr_dir}/log2FC.csv"
qvals="${expr_dir}/qvals.csv"
basal="${expr_dir}/basal.csv"
if [[ "$run_limma" == true ]] && \
   [[ "$overwrite" == true || ! -f "$basal" || ! -f "$qvals" || ! -f "$log2FC" ]]; then
    cd ../compute_labels

    mkdir -p "logs/"

    sbatch \
        --job-name="limma_${pert_set}_${cell}_expr" \
        --output="logs/limma_${pert_set}_${cell}_expr.out" \
        --error="logs/limma_${pert_set}_${cell}_expr.err" \
        launch_limma_DE_generic.sh \
        "$proj_dir" \
        "$cell" \
        "$limma_workers" \
        "$qc_pass" \
        "$pert_set"
else
    echo "Limma outputs already exist for ${cell}, or limma execution is disabled. Skipping."
fi