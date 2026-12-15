#!/bin/bash --login
#Usage # cd scripts/mc_genepert_assoc && sbatch launch_build_target_sets.sh
# Hop-0 and hop-1-2 target metabolite sets per GEM gene (build_target_sets.py).
# Output: results/mc_genepert_assoc/target_sets/ on scratch.
#SBATCH --job-name=genepert_target_sets
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 1
#SBATCH --mem=16GB
#SBATCH --time=00-01:00:00
#SBATCH --output=./logs/build_target_sets.out
#SBATCH --error=./logs/build_target_sets.err
#SBATCH -p batch
#SBATCH --qos=normal

set -eo pipefail
export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"
eval "$(micromamba shell hook --shell bash)"
micromamba activate metabolic_drug_repurposing

python -W ignore build_target_sets.py "$@"
