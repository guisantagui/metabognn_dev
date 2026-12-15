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

# Results are checkpointed in <out_dir>/checkpoints: if the job hits the time
# limit, resubmit it as is and it continues where it stopped.

# Script arguments
################################################################################

project_dir="$1"
cell="$2"
workers="$3"
mode="$4"
penalty="$5"
medium_f="$6"
# Optional 7th argument: "regress_g" removes the global axis g before fitting
# (limma_DE.R --regress_g) and writes to <penalty>_gresid/ (or expr_gresid/),
# so the labels without it are not overwritten.
regress_g="${7:-}"
# Optional 8th argument: "qc_pass" fits only wells with LINCS qc_pass == 1
# (limma_DE.R --qc_pass_only) and adds _qcpass to the output directory.
qc_pass="${8:-}"
# Optional 9th argument: perturbation set (drugs, crispr, shrna; default drugs),
# the subdirectory of cell_matrices/, metChange/ and labels/.
pert_set="${9:-drugs}"
instinfo="/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/instinfo_beta.txt"

# Validate arguments
if [[ $# -lt 4 ]]; then
    echo "Usage: sbatch $0 project_dir cell workers mode [penalty] [medium_f] [regress_g] [qc_pass] [pert_set]"
    exit 1
fi

if [[ ( "$mode" == "mc" && ( -z "$penalty" || -z "$medium_f" ) ) || ( "$mode" == "prodavg" && -z "$penalty" ) ]]; then
    echo "ERROR: mode 'mc' requires penalty and medium_f; mode 'prodavg' requires penalty."
    exit 1
fi

conda activate r-4.3.1
# One BLAS thread per worker: the workers already use all the cores
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

# Get paths
################################################################################

#mode="mc"
#penalty="rank"
#medium_f="/home/users/gsantamaria/projects/metabo_pert/data/GEMs/gem_mediums/Human2-GEM/rpmi_medium.json"


echo "Running limma of ${cell}."

mc_dir="${project_dir}/results/metChange/${pert_set}/"
cell_mat_dir="${project_dir}/data/perturbation/lincs/cell_matrices/${pert_set}/"
mdat="${cell_mat_dir}/${cell}/mdat.csv"
out_dir="${project_dir}/results/labels/${pert_set}/"
mkdir -p "$out_dir"

if [ "$mode" == "mc" ]; then
    medium=$(basename "${medium_f%.json}")
    expr="${mc_dir}/${cell}/${penalty}_concat/expr_ensembl_${penalty}_metChange_${medium}_concat.csv"
    out_dir_cell="${out_dir}/${cell}/metchange/${penalty}/"
    reader="lines"   # fread segfaults on the MetChange matrix (~150k columns)
elif [ "$mode" == "prodavg" ]; then
    # No-LP baseline: per-well mean of the producer genes' penalties
    # (scripts/mc_genepert_assoc/build_producer_average.py)
    expr="${project_dir}/results/producer_average/${pert_set}/${cell}/${penalty}_concat/producer_average_${penalty}_concat.csv"
    out_dir_cell="${out_dir}/${cell}/prodavg/${penalty}/"
    reader="lines"
elif [ "$mode" == "expr" ]; then
    expr="${cell_mat_dir}/${cell}/expr_ensembl.csv"
    out_dir_cell="${out_dir}/${cell}/expr/"
    reader="fread"
else
    echo "ERROR: Unknown mode '$mode'. Use 'mc', 'prodavg' or 'expr'."
    exit 1
fi

g_flag=()
if [[ "$regress_g" == "regress_g" ]]; then
    g_flag=(--regress_g)
    out_dir_cell="${out_dir_cell%/}_gresid/"
    echo "Removing the global axis g before fitting; output in ${out_dir_cell}"
elif [[ -n "$regress_g" ]]; then
    echo "ERROR: 7th argument must be 'regress_g' or empty, got '${regress_g}'."
    exit 1
fi

qc_flag=()
if [[ "$qc_pass" == "qc_pass" ]]; then
    qc_flag=(--qc_pass_only --instinfo "$instinfo")
    out_dir_cell="${out_dir_cell%/}_qcpass/"
    echo "Fitting only QC-passing wells; output in ${out_dir_cell}"
elif [[ -n "$qc_pass" ]]; then
    echo "ERROR: 8th argument must be 'qc_pass' or empty, got '${qc_pass}'."
    exit 1
fi

mkdir -p "$out_dir_cell"

# Run limma
################################################################################

if [[ -f "$mdat" && -f "$expr" ]]; then
    Rscript limma_DE.R --expr "$expr" \
        --mdat "$mdat" \
        --workers "$workers" \
        --reader "$reader" \
        --out_dir "$out_dir_cell" \
        "${g_flag[@]}" \
        "${qc_flag[@]}" \
        || { echo "limma failed or stopped for ${cell}: resubmit to resume from checkpoints"; exit 1; }
else
    echo "ERROR: either '${mdat}' or '${expr}' don't exist."
    exit 1
fi
conda deactivate

export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"
eval "$(micromamba shell hook --shell bash)"


# Generate report file of number of DE genes per perturbation
################################################################################
micromamba activate metabolic_drug_repurposing

python check_limma_nsign_vs_nsamps.py --dir "$out_dir_cell"

micromamba deactivate