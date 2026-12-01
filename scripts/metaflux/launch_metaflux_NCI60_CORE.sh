#!/bin/bash --login
#Usage # cd scripts/metaflux && sbatch launch_metaflux_NCI60_CORE.sh
#Name of the job
#SBATCH --job-name=MF_NCI60_CORE
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32GB
#SBATCH --time=00-02:00:00
#SBATCH --mail-user=guillem.santamaria@uni.lu
#SBATCH --mail-type=begin,end,fail
#SBATCH --output=MF_NCI60_CORE.out
#SBATCH --error=MF_NCI60_CORE.err
#SBATCH -p batch
#SBATCH --qos=normal

# METAFlux on the 60 NCI-60 cell lines (CellMiner RNA-seq composite), for the comparison with the
# measured exchange fluxes in scripts/utilities/nci60_comp_mc_vs_fluxes.ipynb.
#
# Unlike the LINCS launchers there is no batching or prepare_input_matrices.py step: 60 samples, one
# job. The expression file is already Ensembl, duplicates aggregated, log scale and non-negative
# (min 0, max 24.5, 2,811 of 2,848 GEM genes), which is what METAFlux asks for ("normalized (e.g.,
# log-transformed)", no negatives), so it is passed as it is with --expr_scale log2.
#
# --mras_floor 0, as the R package: the floor exists for LINCS A549, where some biomass-essential
# reactions read 0 in every sample. Check the status file afterwards: every line must have a
# positive biomass flux; if not, rerun with a floor.
#
# Medium: RPMI-1640, the medium the NCI-60 lines are grown in (the package's cell_medium has 44
# metabolites; the paper's NCI-60 validation may have used that one).

set -euo pipefail

module --force purge || true
module load env/development/2024a

export MAMBA_ROOT_PREFIX="/work/projects/car_t_methylome/software/micromamba"
eval "$(micromamba shell hook --shell bash)"
micromamba activate metabolic_drug_repurposing

project_dir="/home/users/gsantamaria/projects/metabognn_dev"
project_dir_scratch="/scratch/users/gsantamaria/test_large_files/metabognn_dev"
expr_f="${project_dir}/data/validation/human1_nci60/nci60_expr_ensembl.csv"
gem_f="${project_dir}/data/GEMs/Human-GEM/model/Human-GEM.xml"
medium_f="${project_dir}/data/GEMs/gem_mediums/Human2-GEM/rpmi_medium.json"
mras_floor=0
out_dir="${project_dir_scratch}/results/mc_phenotype_assoc/NCI60_CORE/metaflux/floor_${mras_floor}/"
status_dir="${project_dir_scratch}/results/mc_phenotype_assoc/NCI60_CORE/metaflux/floor_${mras_floor}_status/"

mkdir -p "$out_dir" "$status_dir"

python run_metaflux.py \
    --expr "$expr_f" \
    --expr_scale log2 \
    --gem "$gem_f" \
    --medium "$medium_f" \
    --solver clarabel \
    --mras_floor "$mras_floor" \
    --n_workers "${SLURM_CPUS_PER_TASK:-1}" \
    --save_mras \
    --status_dir "$status_dir" \
    --out_dir "$out_dir"

# Every line must have a solved QP and a positive biomass flux
python - "$status_dir" <<'EOF'
import glob, sys
import pandas as pd
st = pd.concat(pd.read_csv(f) for f in glob.glob(sys.argv[1] + "/*_status.csv"))
bad = st[(st.biomass_flux <= 1e-12) | ~st.status.isin(["Solved", "AlmostSolved"])]
print(f"{len(st)} lines: status {st.status.value_counts().to_dict()}; biomass flux median {st.biomass_flux.median():.3g}, "
      f"range {st.biomass_flux.min():.3g}-{st.biomass_flux.max():.3g}")
if len(bad):
    print(f"WARNING: {len(bad)} lines unsolved or without biomass flux: {bad['sample'].tolist()}")
EOF
