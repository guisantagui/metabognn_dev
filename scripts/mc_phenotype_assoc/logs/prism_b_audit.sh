#!/bin/bash -l
export MAMBA_ROOT_PREFIX=/work/projects/car_t_methylome/software/micromamba
eval "$(micromamba shell hook --shell bash)"
micromamba activate metabolic_drug_repurposing
cd /home/users/gsantamaria/projects/metabognn_dev
python -W ignore scripts/mc_phenotype_assoc/prism_b_audit.py --n-random 1000
