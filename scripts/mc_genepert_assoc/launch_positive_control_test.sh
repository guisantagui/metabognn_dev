#!/bin/bash --login
#Usage # cd scripts/mc_genepert_assoc && sbatch launch_positive_control_test.sh
# Genetic positive control of MetChange: the permutation tests of STATUS item l
# (positive_control_test.py). Needs target_sets/, target_efficacy/ and the labels;
# the producer-average comparator is added automatically once labels/<set>/<CELL>/prodavg/ exist.
# Output: results/mc_genepert_assoc/positive_control/ on scratch.
#SBATCH --job-name=genepert_posctrl
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 4
#SBATCH --mem=64GB
#SBATCH --time=00-06:00:00
#SBATCH --output=./logs/positive_control_test.out
#SBATCH --error=./logs/positive_control_test.err
#SBATCH -p batch
#SBATCH --qos=normal

set -eo pipefail
export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"
eval "$(micromamba shell hook --shell bash)"
micromamba activate metabolic_drug_repurposing

python -W ignore positive_control_test.py "$@"
