#!/bin/bash --login
#Usage # cd scripts/mc_genepert_assoc && sbatch launch_build_producer_average.sh [--sets crispr --cells A375 ...]
# Per-well producer-average matrices (no-LP baseline) for every CRISPR / shRNA line
# (build_producer_average.py). Existing outputs are skipped unless --overwrite.
# Then: cd ../compute_labels && bash launch_limma_celllist.sh <crispr|shrna> prodavg regress_g
#SBATCH --job-name=genepert_prodavg
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 1
#SBATCH --mem=32GB
#SBATCH --time=00-03:00:00
#SBATCH --output=./logs/build_producer_average.out
#SBATCH --error=./logs/build_producer_average.err
#SBATCH -p batch
#SBATCH --qos=normal

set -eo pipefail
export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"
eval "$(micromamba shell hook --shell bash)"
micromamba activate metabolic_drug_repurposing

python -W ignore build_producer_average.py "$@"
