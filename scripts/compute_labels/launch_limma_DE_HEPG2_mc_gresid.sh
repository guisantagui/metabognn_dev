#!/bin/bash -l
#Usage # cd scripts/compute_labels && sbatch launch_limma_DE_HEPG2_mc_gresid.sh
#Name of the job
#SBATCH --job-name=limma_HEPG2_mc_gresid
#SBATCH -N 1
#SBATCH --mail-user=guillem.santamaria@uni.lu
#SBATCH --mail-type=begin,end,fail
#SBATCH --ntasks-per-node=1
#SBATCH --mem=128GB
#SBATCH -c 128
#SBATCH --time=00-12:00:00
#Define sdout path
#SBATCH --output=./limma_HEPG2_mc_gresid.out
#Define sderr path
#SBATCH --error=./limma_HEPG2_mc_gresid.err
#Define the queue (Quality Of Service) to which the task shall be submitted to
#SBATCH -p batch
#SBATCH --qos=normal

# limma on the HEPG2 MetChange scores with the global axis g removed first
# (limma_DE.R --regress_g; reports 12 and 13). Besides the usual basal/log2FC/
# pvals/qvals/fit_info, writes g_labels.csv (g per perturbation), g_params.csv,
# g_samples.csv and g_qc.txt to the output directory.
#
# Output goes to metchange/rank_gresid/, next to the labels without the
# removal (metchange/rank/), which are left untouched.
#
# Time: the fits themselves are ~0.6 core-hours for HEPG2; most of the wall
# time is reading the ~5.4 GB matrix line by line. Memory: the matrix is
# ~2.4 GB in R and the g removal holds about three copies at its peak.

conda activate r-4.3.1
# One BLAS thread per worker: the workers already use all the cores
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# Results are checkpointed in <out_dir>/checkpoints: if the job hits the time
# limit, resubmit it as is and it continues where it stopped. (The matrix is
# read and g removed again on resubmission; only the fits are skipped.)

project_dir_scratch="/scratch/users/gsantamaria/test_large_files/metabognn_dev"
cell_mat_dir="${project_dir_scratch}/data/perturbation/lincs/cell_matrices/"
cell="HEPG2"
penalty="rank"
medium_f="/home/users/gsantamaria/projects/metabo_pert/data/GEMs/gem_mediums/Human2-GEM/rpmi_medium.json"
workers=64
out_dir="${project_dir_scratch}/results/labels/"

medium=$(basename "${medium_f%.json}")
expr="${project_dir_scratch}/results/metChange/${cell}/${penalty}_concat/expr_ensembl_${penalty}_metChange_${medium}_concat.csv"
mdat="${cell_mat_dir}/${cell}/mdat.csv"
out_dir_cell="${out_dir}/${cell}/metchange/${penalty}_gresid/"

for f in "$expr" "$mdat"; do
    [ -f "$f" ] || { echo "ERROR: $f does not exist."; exit 1; }
done
mkdir -p "$out_dir_cell"

Rscript limma_DE.R --expr "$expr" \
        --mdat "$mdat" \
        --workers "$workers" \
        --reader lines \
        --regress_g \
        --out_dir "$out_dir_cell" \
        || { echo "limma failed or stopped for ${cell}: resubmit to resume from checkpoints"; exit 1; }
conda deactivate
