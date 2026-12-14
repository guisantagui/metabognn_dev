#!/bin/bash --login
#Usage # cd scripts/mc_genepert_assoc && sbatch launch_target_efficacy.sh
# Target-transcript efficacy of the CRISPR / shRNA knockdowns, by L1000 feature
# space (target_efficacy.py). Output: results/mc_genepert_assoc/target_efficacy/ on scratch.
#SBATCH --job-name=genepert_target_efficacy
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 2
#SBATCH --mem=48GB
#SBATCH --time=00-01:00:00
#SBATCH --output=./logs/target_efficacy.out
#SBATCH --error=./logs/target_efficacy.err
#SBATCH -p batch
#SBATCH --qos=normal

set -eo pipefail
export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"
eval "$(micromamba shell hook --shell bash)"
micromamba activate metabolic_drug_repurposing

python -W ignore target_efficacy.py "$@"
