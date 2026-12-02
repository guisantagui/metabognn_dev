#!/bin/bash -l
export MAMBA_ROOT_PREFIX=/work/projects/car_t_methylome/software/micromamba
eval "$(micromamba shell hook --shell bash)"
micromamba activate metabolic_drug_repurposing
cd /home/users/gsantamaria/projects/metabognn_dev/scripts/mc_phenotype_assoc
O=/scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_phenotype_assoc/HEPG2/mmp_energy
mkdir -p $O
COMMON="--phenotype /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_phenotype_assoc/phenotypes_ALL/attene_ramos_mmp.tsv --nsig-ref /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/labels/HEPG2/expr/fit_info_nsig.csv --n-perm 2000"
python -W ignore mmp_energy_stratified.py --arm-dir /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_phenotype_assoc/HEPG2/attene_gresid_3way --sets /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_phenotype_assoc/metabolite_sets/metabolite_sets.tsv --g-labels /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/labels/HEPG2/metchange/rank_gresid/g_labels.csv $COMMON --out $O/gresid_stratified.tsv > $O/gresid_stratified.out 2>&1 &
python -W ignore mmp_energy_stratified.py --arm-dir /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_phenotype_assoc/HEPG2/attene_mc_ref_3way --sets /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_phenotype_assoc/metabolite_sets/metabolite_sets.tsv $COMMON --out $O/mc_ref_3way_stratified.tsv > $O/mc_ref_3way_stratified.out 2>&1 &
python -W ignore mmp_energy_stratified.py --arm-dir /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_phenotype_assoc/HEPG2/attene_expr_ref_3way --sets /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_phenotype_assoc/metabolite_sets/gene_sets.tsv --gene-sets $COMMON --out $O/expr_stratified.tsv > $O/expr_stratified.out 2>&1 &
wait
