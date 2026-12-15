#!/bin/bash --login
#Usage # cd scripts/mc_genepert_assoc && sbatch launch_power_check.sh
# Planted-signal power check of the primary test (power_check.py).
# Output: results/mc_genepert_assoc/power_check/ on scratch.
#SBATCH --job-name=genepert_power
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 8
#SBATCH --mem=64GB
#SBATCH --time=00-04:00:00
#SBATCH --output=./logs/power_check.out
#SBATCH --error=./logs/power_check.err
#SBATCH -p batch
#SBATCH --qos=normal

set -eo pipefail
export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"
eval "$(micromamba shell hook --shell bash)"
micromamba activate metabolic_drug_repurposing

python -W ignore power_check.py "$@"
