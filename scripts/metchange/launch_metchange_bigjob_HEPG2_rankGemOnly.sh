#!/bin/bash --login
#Usage # cd scripts/metchange && sbatch launch_metchange_bigjob_HEPG2_rankGemOnly.sh
#Name of the job
#SBATCH --job-name=MC_master_HEPG2_rankGemOnly
#SBATCH -N 1
#SBATCH --mail-user=guillem.santamaria@uni.lu
#SBATCH --mail-type=begin,end,fail
#SBATCH --ntasks-per-node=1
#SBATCH --mem=200GB
#SBATCH -c 1
#SBATCH --time=00-08:00:00
#Define sdout path
#SBATCH --output=mc_master_HEPG2_rankGemOnly.out
#Define sderr path
#SBATCH --error=mc_master_HEPG2_rankGemOnly.err
#Define the queue (Quality Of Service) to which the task shall be submitted to
#SBATCH -p batch
#SBATCH --qos=normal

# MetChange on HEPG2 with rank penalties computed over the GEM genes only
# (create_penalties.py --gem_only), the sensitivity test of STATUS open item 2 /
# report 12 section 8.1.1. Same as launch_metchange_bigjob_HEPG2.sh except:
#   penalties : expr_ensembl_rank_gemonly.csv (next to expr_ensembl.csv)
#   batches   : batch_split/rank_gemonly/
#   MetChange : results/metChange/HEPG2/rank_gemonly/
# so nothing of the all-genes run (rank/) is touched. After the array finishes,
# concatenate with
#   python concat_mc_res.py --mc_dir <scratch>/results/metChange/HEPG2/rank_gemonly/ \
#       --out_dir <scratch>/results/metChange/HEPG2/rank_gemonly_concat/

set -euo pipefail

module --force purge || true

module load env/development/2024a
module load math/Gurobi/12.0.1-GCCcore-13.3.0

export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"

eval "$(micromamba shell hook --shell bash)"

micromamba activate metabolic_drug_repurposing

project_dir="/home/users/gsantamaria/projects/metabognn_dev/"
project_dir_scratch="/scratch/users/gsantamaria/test_large_files/metabognn_dev/"
cell="HEPG2"
penalty="rank"                 # --pen_mode of create_penalties.py
pen_tag="${penalty}_gemonly"   # names the penalty file and the output directories
cell_mat_dir="${project_dir_scratch}/data/perturbation/lincs/cell_matrices/"
hgnc_f="${project_dir}/data/utilities/hgnc_complete_set.txt"
input_type="penalty"
batch_size=1000
gem_f="${project_dir}/data/GEMs/Human-GEM/model/Human-GEM.xml"
medium_f="${project_dir}/data/GEMs/gem_mediums/Human2-GEM/rpmi_medium.json"
out_dir="${project_dir_scratch}/results/metChange/"

expr_f="${cell_mat_dir}/${cell}/expr_ensembl.csv"
mdat_f="${cell_mat_dir}/${cell}/mdat.csv"
out_dir_expr="${cell_mat_dir}/${cell}/batch_split/${pen_tag}/"
out_dir_metchange="${out_dir}/${cell}/${pen_tag}/"

mkdir -p "$out_dir_expr"
mkdir -p "$out_dir_metchange"

# create_penalties.py --gem_only writes <expr base>_rank_gemonly.csv
expr_pen_f="${expr_f%.csv}_${pen_tag}.csv"
pen_base=$(basename "$expr_pen_f" .csv)
mdat_base=$(basename "$mdat_f" .csv)

# Rank-based penalties over the GEM genes only: (re)computed only when missing or older than the expression
if [ ! -f "$expr_pen_f" ] || [ "$expr_f" -nt "$expr_pen_f" ]; then
    python create_penalties.py \
        --expr "$expr_f" \
        --hgnc "$hgnc_f" \
        --threshold 2 \
        --pen_mode "$penalty" \
        --gem_only \
        --gem "$gem_f" \
        --out_dir $(dirname "$expr_f")
else
    echo "${expr_pen_f} is up to date, skipping create_penalties.py."
fi
[ -f "$expr_pen_f" ] || { echo "ERROR: create_penalties.py did not write ${expr_pen_f}"; exit 1; }

# Batches: rewritten only when missing or older than the penalties / metadata. Batch 0 is written first, so
# if it is newer than both inputs the split finished (prepare_input_matrices.py exits non-zero otherwise).
n_expected=$(( ($(head -1 "$expr_pen_f" | tr ',' '\n' | wc -l) - 1 + batch_size - 1) / batch_size ))
# find, not ls: with no batches yet ls fails, and under set -e / pipefail that silently ends the job
n_found=$(find "$out_dir_expr" -maxdepth 1 -name "${pen_base}_batch_*.csv" | wc -l)
first_batch="${out_dir_expr}/${pen_base}_batch_0.csv"
if [ "$n_found" -ne "$n_expected" ] || [ "$expr_pen_f" -nt "$first_batch" ] || [ "$mdat_f" -nt "$first_batch" ]; then
    # Remove batches from earlier runs, so that the array size below counts only these
    rm -f "${out_dir_expr}/${pen_base}"_batch_*.csv "${out_dir_expr}/${mdat_base}"_batch_*.csv

    python prepare_input_matrices.py --expr "$expr_pen_f" \
        --mdat "$mdat_f" \
        --input_type "$input_type" \
        --hgnc "$hgnc_f" \
        --batch_size "$batch_size" \
        --gem "$gem_f" \
        --out_dir "$out_dir_expr"
else
    echo "${n_found} batches in ${out_dir_expr} are up to date, skipping prepare_input_matrices.py."
fi

# LP1 depends only on the GEM and the medium, not on the penalties: shared with the other runs
max_fluxes_file="${out_dir}/lp1_fluxes.npy"

if [ ! -f "$max_fluxes_file" ]; then
    python run_metchange_exe_lp1.py --medium "$medium_f" \
        --gem "$gem_f" \
        --out_dir "$out_dir"
else
    echo "${max_fluxes_file} already exists."
fi

cp "$max_fluxes_file" "$out_dir_metchange/"

# ---------------------------------------------------------
# Submit MetChange array
# ---------------------------------------------------------

# One array task per batch written by prepare_input_matrices.py
n_batches=$(ls "${out_dir_expr}/${pen_base}"_batch_*.csv | wc -l)
echo "Submitting ${n_batches} MetChange batches"
mkdir -p logs

# The batch files are named after the penalty matrix (expr_pen_f), which
# launch_metchange_array.sh uses to find them.
sbatch \
    --job-name="${SLURM_JOB_NAME}_arr" \
    --array=0-$((n_batches - 1))%8 \
    launch_metchange_array.sh \
    "$gem_f" \
    "$medium_f" \
    "$out_dir_expr" \
    "$out_dir_metchange" \
    "$expr_pen_f" \
    "$input_type"
