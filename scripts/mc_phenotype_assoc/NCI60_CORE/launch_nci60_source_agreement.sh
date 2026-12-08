#!/bin/bash -l
#Usage # cd scripts/mc_phenotype_assoc/NCI60_CORE && sbatch launch_nci60_source_agreement.sh
#SBATCH --job-name=nci60_source_agreement
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH --time=00-00:30:00
#SBATCH --output=nci60_source_agreement_%j.out
#SBATCH -p batch
#SBATCH --qos=normal

# CellMiner-vs-DepMap agreement of MetChange, METAFlux and expression on the shared NCI-60 lines
# (nci60_source_agreement.py; STATUS open item k, criterion 2). A few minutes. Outputs in
# results/mc_phenotype_assoc/NCI60_CORE/source_agreement/ on scratch.
#
# Inputs: both MetChange rankings and both METAFlux runs, on CellMiner and on DepMap expression. Rerun this
# after the CellMiner MetChange runs are redone on the QARS1-fixed expression (STATUS item g).

export MAMBA_ROOT_PREFIX=/work/projects/car_t_methylome/software/micromamba
eval "$(micromamba shell hook --shell bash)"
micromamba activate metabolic_drug_repurposing

here="${SLURM_SUBMIT_DIR:-$(pwd)}"
python -W ignore "$here/nci60_source_agreement.py"
