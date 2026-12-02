#!/bin/bash -l
#Usage # cd scripts/metaflux && sbatch launch_metaflux_R_NCI60_DepMap.sh
#Name of the job
#SBATCH --job-name=MF_R_NCI60_DepMap
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 1
#SBATCH --mem=16GB
#SBATCH --time=00-03:00:00
#SBATCH --mail-user=guillem.santamaria@uni.lu
#SBATCH --mail-type=begin,end,fail
#SBATCH --output=MF_R_NCI60_DepMap.out
#SBATCH --error=MF_R_NCI60_DepMap.err
#SBATCH -p batch
#SBATCH --qos=normal

# The ORIGINAL METAFlux R package on the NCI-60 lines with DepMap expression (Public 26Q3, log2(TPM + 1)),
# the expression source the paper names, with the paper's cell-line medium. Same script and settings as
# launch_metaflux_R_NCI60_CORE.sh (CellMiner), so the two runs differ only in the expression input.
#
# Needs nci60_depmap_expr_ensembl.csv, written by
#   python scripts/mc_phenotype_assoc/NCI60_CORE/parse_NCI60_depmap.py      (from the repository root)
# which needs the DepMap Model.csv of the same release next to the expression file.

conda activate r-4.3.1

project_dir="/home/users/gsantamaria/projects/metabognn_dev"
project_dir_scratch="/scratch/users/gsantamaria/test_large_files/metabognn_dev"
expr_f="${project_dir}/data/validation/human1_nci60/nci60_depmap_expr_ensembl.csv"
hgnc_f="${project_dir}/data/utilities/hgnc_complete_set.txt"
gem_genes_f="${project_dir}/data/GEMs/Human-GEM/model/genes.tsv"
medium="cell_medium"
out_dir="${project_dir_scratch}/results/mc_phenotype_assoc/NCI60_CORE/metaflux_R_depmap/"

if [ ! -f "$expr_f" ]; then
    echo "ERROR: ${expr_f} not found; run scripts/mc_phenotype_assoc/NCI60_CORE/parse_NCI60_depmap.py first." >&2
    exit 1
fi
mkdir -p "$out_dir"

Rscript run_metaflux_R.R \
    --expr "$expr_f" \
    --id_type ensembl \
    --hgnc "$hgnc_f" \
    --gem_genes "$gem_genes_f" \
    --medium "$medium" \
    --name nci60_depmap \
    --out_dir "$out_dir"

conda deactivate
