#!/bin/bash --login
#Usage # cd scripts/metchange && sbatch launch_metchange_bigjob_NCI60_DepMap.sh
#       # GEM-only ranks:  sbatch --export=ALL,gem_only=true launch_metchange_bigjob_NCI60_DepMap.sh
#Name of the job
#SBATCH --job-name=MC_master_NCI60_DepMap
#SBATCH -N 1
#SBATCH --cpus-per-task=128
#SBATCH --mail-user=guillem.santamaria@uni.lu
#SBATCH --mail-type=begin,end,fail
#SBATCH --ntasks-per-node=1
#SBATCH --mem=100GB
#SBATCH --time=00-08:00:00
#Define sdout path (%j: the two rankings can run side by side without overwriting each other's log)
#SBATCH --output=MC_master_NCI60_DepMap_%j.out
#Define sderr path
#SBATCH --error=MC_master_NCI60_DepMap_%j.err
#Define the queue (Quality Of Service) to which the task shall be submitted to
#SBATCH -p batch
#SBATCH --qos=normal

# MetChange on the NCI-60 lines with DepMap expression (Public 26Q3, log2(TPM + 1), 49 lines), so that
# MetChange and METAFlux (launch_metaflux_R_NCI60_DepMap.sh) can be compared on the same input. Same as
# launch_metchange_bigjob_NCI60_CORE(_rankGemOnly).sh except for the expression file and the output names:
#   penalties : data/validation/human1_nci60/nci60_depmap_expr_ensembl_rank[_gemonly].csv
#   MetChange : results/mc_phenotype_assoc/NCI60_CORE/metchange/rank[_gemonly]_depmap/
#
# The expression comes from scripts/mc_phenotype_assoc/NCI60_CORE/parse_NCI60_depmap.py.
#
# NOTE on the all-genes ranks: DepMap's file holds protein-coding genes only (19,218), while CellMiner's holds
# ~22,000 including non-coding ones, so "rank over all genes" is not the same gene universe in the two runs.
# The GEM-only ranks (gem_only=true) are unaffected by this.
#
# --cpus-per-task=128 with no -c line: in the CellMiner launcher a later "-c 1" overrode it and the run got
# one core. Submit from aion (128-core nodes); iris batch nodes have 28 cores.

set -euo pipefail

module --force purge || true

module load env/development/2024a
module load math/Gurobi/12.0.1-GCCcore-13.3.0

export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"

eval "$(micromamba shell hook --shell bash)"

micromamba activate metabolic_drug_repurposing

gem_only="${gem_only:-false}"

project_dir="/home/users/gsantamaria/projects/metabognn_dev/"
project_dir_scratch="/scratch/users/gsantamaria/test_large_files/metabognn_dev/"
penalty="rank"
expr_f="${project_dir}/data/validation/human1_nci60/nci60_depmap_expr_ensembl.csv"
input_type="penalty"
gem_f="${project_dir}/data/GEMs/Human-GEM/model/Human-GEM.xml"
medium_f="${project_dir}/data/GEMs/gem_mediums/Human2-GEM/rpmi_medium.json"
out_dir="${project_dir_scratch}/results/mc_phenotype_assoc/NCI60_CORE/metchange/"

if [ "$gem_only" = "true" ]; then
    pen_tag="${penalty}_gemonly"
    gem_only_flag=(--gem_only)
else
    pen_tag="${penalty}"
    gem_only_flag=()
fi
out_dir_metchange="${out_dir}/${pen_tag}_depmap/"
expr_pen_f="${expr_f%.csv}_${pen_tag}.csv"

[ -f "$expr_f" ] || { echo "ERROR: ${expr_f} not found; run scripts/mc_phenotype_assoc/NCI60_CORE/parse_NCI60_depmap.py first."; exit 1; }
mkdir -p "$out_dir_metchange"
echo "ranks: ${pen_tag} | expression: ${expr_f} | output: ${out_dir_metchange}"

# Rank-based penalties: (re)computed only when missing or older than the expression
if [ ! -f "$expr_pen_f" ] || [ "$expr_f" -nt "$expr_pen_f" ]; then
    python create_penalties.py \
        --expr "$expr_f" \
        --threshold 2 \
        --pen_mode "$penalty" \
        "${gem_only_flag[@]}" \
        --gem "$gem_f" \
        --out_dir $(dirname "$expr_f")
else
    echo "${expr_pen_f} is up to date, skipping create_penalties.py."
fi
[ -f "$expr_pen_f" ] || { echo "ERROR: create_penalties.py did not write ${expr_pen_f}"; exit 1; }

# LP1 depends only on the GEM and the medium, not on the penalties or the expression, and
# run_metchange_exe.py skips it when lp1_fluxes.npy is in the output directory: reuse the CellMiner run's.
lp1_rank="${out_dir}/${penalty}/lp1_fluxes.npy"
if [ ! -f "${out_dir_metchange}/lp1_fluxes.npy" ] && [ -f "$lp1_rank" ]; then
    cp "$lp1_rank" "$out_dir_metchange/"
    echo "Reusing LP1 from ${lp1_rank}"
fi

python run_metchange_exe.py \
    --expr "$expr_pen_f" \
    --input_type "$input_type" \
    --gem "$gem_f" \
    --medium "$medium_f" \
    --n_workers 124 \
    --out_dir "$out_dir_metchange"
