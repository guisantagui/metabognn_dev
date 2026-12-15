#!/bin/bash
# Submits one launch_limma_DE_generic_mc.sh job per cell line of a perturbation set.
#
# Usage (from scripts/compute_labels, on the login node):
#   bash launch_limma_celllist.sh <pert_set> [mode] [g] [qc] [penalty] [cells]
#     pert_set  drugs | crispr | shrna
#               cell lines: drugs -> data/LINCS/core_cell_lines.tsv,
#               others -> data/LINCS/selection/<pert_set>/cells.tsv
#     mode      mc (default; MetChange labels) | expr (expression labels) |
#               prodavg (no-LP baseline: producer-average of the gene penalties, built by
#               scripts/mc_genepert_assoc/build_producer_average.py; output <CELL>/prodavg/<penalty>...)
#     g         none (default) | regress_g  (remove the global axis g; output <...>_gresid/)
#     qc        qc_pass (default; LINCS QC-passing wells only; output <...>_qcpass/) | all
#     penalty   rank (default): MetChange input <penalty>_concat/
#     cells     optional, comma-separated: only these cell lines of the list (e.g. A375,ASC)
# Examples:
#   bash launch_limma_celllist.sh drugs                     # labels/drugs/<CELL>/metchange/rank_qcpass/
#   bash launch_limma_celllist.sh drugs mc regress_g        # .../metchange/rank_gresid_qcpass/
#   bash launch_limma_celllist.sh crispr expr               # labels/crispr/<CELL>/expr_qcpass/
#   bash launch_limma_celllist.sh shrna expr none qc_pass rank A375,ASC   # two cell lines only
#   bash launch_limma_celllist.sh crispr prodavg regress_g  # labels/crispr/<CELL>/prodavg/rank_gresid_qcpass/
# Cell lines whose input matrix does not exist (e.g. MetChange not run or not
# concatenated) are skipped with a message, rather than submitted to fail.

pert_set="${1:?usage: bash $0 <drugs|crispr|shrna> [mc|expr|prodavg] [none|regress_g] [qc_pass|all] [penalty] [cells]}"
mode="${2:-mc}"
g="${3:-none}"
qc="${4:-qc_pass}"
penalty="${5:-rank}"
cells="${6:-}"

project_dir="/home/users/gsantamaria/projects/metabognn_dev"
proj_dir="/scratch/users/gsantamaria/test_large_files/metabognn_dev/"
# forked limma workers per job; lower it for large expression matrices, which run out
# of memory with 64 (e.g. WORKERS=20 bash launch_limma_celllist.sh drugs expr none qc_pass rank A549)
workers="${WORKERS:-64}"
# only its name is used by the limma launcher (to find the MetChange matrix)
medium="${project_dir}/data/GEMs/gem_mediums/Human2-GEM/rpmi_medium.json"

case "$pert_set" in
    drugs) cell_file="${project_dir}/data/LINCS/core_cell_lines.tsv" ;;
    crispr|shrna) cell_file="${project_dir}/data/LINCS/selection/${pert_set}/cells.tsv" ;;
    *) echo "ERROR: pert_set must be drugs, crispr or shrna, got '${pert_set}'"; exit 1 ;;
esac
case "$mode" in mc|expr|prodavg) ;; *) echo "ERROR: mode must be mc, expr or prodavg, got '${mode}'"; exit 1 ;; esac
case "$g" in
    none) regress_g="" ;;
    regress_g) regress_g="regress_g" ;;
    *) echo "ERROR: g must be none or regress_g, got '${g}'"; exit 1 ;;
esac
case "$qc" in
    qc_pass) qc_pass="qc_pass" ;;
    all) qc_pass="" ;;
    *) echo "ERROR: qc must be qc_pass or all, got '${qc}'"; exit 1 ;;
esac

[[ -f "$cell_file" ]] || { echo "ERROR: ${cell_file} not found"; exit 1; }
if [[ -n "$cells" ]]; then
    for c in ${cells//,/ }; do
        grep -qx "$c" <(cut -f1 "$cell_file") || { echo "ERROR: ${c} is not in ${cell_file}"; exit 1; }
    done
fi
mkdir -p "logs/"

medium_name=$(basename "${medium%.json}")
while IFS=$'\t' read -r cell; do
    [[ -z "$cell" ]] && continue
    [[ -n "$cells" && ",${cells}," != *",${cell},"* ]] && continue
    if [[ "$mode" == "mc" ]]; then
        input="${proj_dir}/results/metChange/${pert_set}/${cell}/${penalty}_concat/expr_ensembl_${penalty}_metChange_${medium_name}_concat.csv"
    elif [[ "$mode" == "prodavg" ]]; then
        input="${proj_dir}/results/producer_average/${pert_set}/${cell}/${penalty}_concat/producer_average_${penalty}_concat.csv"
    else
        input="${proj_dir}/data/perturbation/lincs/cell_matrices/${pert_set}/${cell}/expr_ensembl.csv"
    fi
    if [[ ! -f "$input" ]]; then
        echo "${cell}: ${input} not found, skipped"
        continue
    fi
    job_name="limma_${pert_set}_${cell}_${mode}${regress_g:+_gresid}${qc_pass:+_qcpass}"
    echo "Submitting ${job_name}"
    sbatch \
        --job-name="$job_name" \
        --output="logs/${job_name}.out" \
        --error="logs/${job_name}.err" \
        launch_limma_DE_generic_mc.sh \
            "$proj_dir" \
            "$cell" \
            "$workers" \
            "$mode" \
            "$penalty" \
            "$medium" \
            "$regress_g" \
            "$qc_pass" \
            "$pert_set"
done < "$cell_file"
