#!/bin/bash -l
#Usage # sbatch [this script]
#Name of the job
#SBATCH -N 1
#SBATCH --mail-user=guillem.santamaria@uni.lu
#SBATCH --mail-type=begin,end,fail
#SBATCH --ntasks-per-node=1
#SBATCH --mem=200GB
#SBATCH -c 128
#SBATCH --time=02-00:00:00
#Define sdout path
#Define sderr path
#Define the queue (Quality Of Service) to which the task shall be submitted to
#SBATCH -p batch
#SBATCH --qos=normal

conda activate r-4.3.1
# One BLAS thread per worker: the workers already use all the cores
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# Results are checkpointed in <out_dir>/checkpoints: if the job hits the time
# limit, resubmit it as is and it continues where it stopped. The checkpoints
# are deleted once the final tables are written.

# Script arguments
################################################################################

project_dir="$1"
cell="$2"
workers="$3"
# Optional 4th argument: "qc_pass" fits only wells with LINCS qc_pass == 1
# (limma_DE.R --qc_pass_only); output in expr_qcpass/.
qc_pass="${4:-}"
# Optional 5th argument: perturbation set (drugs, crispr, shrna; default drugs)
pert_set="${5:-drugs}"
instinfo="/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/instinfo_beta.txt"


# Get paths
################################################################################

echo "Running limma of ${cell}."

cell_mat_dir="${project_dir}/data/perturbation/lincs/cell_matrices/${pert_set}/"
out_dir="${project_dir}/results/labels/${pert_set}/"

mkdir -p "$out_dir"

expr="${cell_mat_dir}/${cell}/expr_ensembl.csv"
mdat="${cell_mat_dir}/${cell}/mdat.csv"
out_dir_cell="${out_dir}/${cell}/expr/"
qc_flag=()
if [[ "$qc_pass" == "qc_pass" ]]; then
    qc_flag=(--qc_pass_only --instinfo "$instinfo")
    out_dir_cell="${out_dir}/${cell}/expr_qcpass/"
elif [[ -n "$qc_pass" ]]; then
    echo "ERROR: 4th argument must be 'qc_pass' or empty, got '${qc_pass}'."
    exit 1
fi

mkdir -p "$out_dir_cell"

# Run limma
################################################################################

Rscript limma_DE.R --expr "$expr" \
        --mdat "$mdat" \
        --workers "$workers" \
        --out_dir "$out_dir_cell" \
        "${qc_flag[@]}" \
        || { echo "limma failed or stopped for ${cell}: resubmit to resume from checkpoints"; exit 1; }

# The final tables are built from the checkpoints (one file per perturbation). Once
# they are written the checkpoints are deleted: they count against the file quota
# of scratch (1,000,000 files), which a full set of label runs exceeds otherwise.
# Kept if any table is missing or empty, so that a rerun can still resume.
ckpt_dir="${out_dir_cell%/}/checkpoints"
if [[ -d "$ckpt_dir" ]]; then
    tables_ok=1
    for f in log2FC.csv pvals.csv qvals.csv basal.csv fit_info.csv; do
        [[ -s "${out_dir_cell%/}/${f}" ]] || tables_ok=0
    done
    if [[ "$tables_ok" == 1 ]]; then
        n_ckpt=$(find "$ckpt_dir" -mindepth 1 -maxdepth 1 -type f | wc -l)
        find "$ckpt_dir" -mindepth 1 -maxdepth 1 -type f -delete && rmdir "$ckpt_dir" \
            && echo "Deleted ${n_ckpt} checkpoint files of ${cell} (final tables written)."
    else
        echo "WARNING: a final table is missing or empty in ${out_dir_cell}; checkpoints kept."
    fi
fi
conda deactivate

export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"
eval "$(micromamba shell hook --shell bash)"


# Generate report file of number of DE genes per perturbation
################################################################################
micromamba activate metabolic_drug_repurposing

python check_limma_nsign_vs_nsamps.py --dir "$out_dir_cell"

micromamba deactivate