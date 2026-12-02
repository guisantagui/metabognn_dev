#!/bin/bash -l
#Usage # cd scripts/metaflux && sbatch launch_metaflux_R_NCI60_CORE.sh
#Name of the job
#SBATCH --job-name=MF_R_NCI60_CORE
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 1
#SBATCH --mem=16GB
#SBATCH --time=00-03:00:00
#SBATCH --mail-user=guillem.santamaria@uni.lu
#SBATCH --mail-type=begin,end,fail
#SBATCH --output=MF_R_NCI60_CORE.out
#SBATCH --error=MF_R_NCI60_CORE.err
#SBATCH -p batch
#SBATCH --qos=normal

# The ORIGINAL METAFlux R package on the 60 NCI-60 lines (CellMiner RNA-seq composite), with the paper's
# cell-line medium. See run_metaflux_R.R for why this runs alongside run_metaflux.py.
#
# Single core: compute_flux() loops over samples with OSQP (~50-60 s per line on iris), so ~1 h for 60.
# Memory: the package densifies the 8,378 x 13,082 constraint matrix (~2 GB).
#
# The package and osqp live in ~/R/metaflux_lib, outside the conda environment's own library. The
# expression must be the version with QARS1 (scripts/mc_phenotype_assoc/NCI60_CORE/parse_NCI60_data.py resolves CellMiner's old symbol QARS):
# without it the Gln-tRNA ligase reads as unexpressed.

conda activate r-4.3.1

project_dir="/home/users/gsantamaria/projects/metabognn_dev"
project_dir_scratch="/scratch/users/gsantamaria/test_large_files/metabognn_dev"
expr_f="${project_dir}/data/validation/human1_nci60/nci60_expr_ensembl.csv"
hgnc_f="${project_dir}/data/utilities/hgnc_complete_set.txt"
gem_genes_f="${project_dir}/data/GEMs/Human-GEM/model/genes.tsv"
medium="cell_medium"
out_dir="${project_dir_scratch}/results/mc_phenotype_assoc/NCI60_CORE/metaflux_R/"

if ! grep -q "ENSG00000172053" "$expr_f"; then
    echo "ERROR: QARS1 (ENSG00000172053) is not in ${expr_f}; rerun scripts/mc_phenotype_assoc/NCI60_CORE/parse_NCI60_data.py (from the repository root) first." >&2
    exit 1
fi
mkdir -p "$out_dir"

Rscript run_metaflux_R.R \
    --expr "$expr_f" \
    --id_type ensembl \
    --hgnc "$hgnc_f" \
    --gem_genes "$gem_genes_f" \
    --medium "$medium" \
    --name nci60 \
    --out_dir "$out_dir"

conda deactivate
