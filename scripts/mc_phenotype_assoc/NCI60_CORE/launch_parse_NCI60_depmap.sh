#!/bin/bash -p

export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"

eval "$(micromamba shell hook --shell bash)"

micromamba activate metabolic_drug_repurposing

cd ~/projects/metabognn_dev
srun -p interactive -c 2 --mem=16G -t 00:20:00 python scripts/mc_phenotype_assoc/NCI60_CORE/parse_NCI60_depmap.py
