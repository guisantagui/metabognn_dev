#!/bin/bash
pert_set="drugs"   # drugs, crispr or shrna (subdirectory of metChange/ and labels/)
if [[ "$pert_set" == "drugs" ]]; then
    cell_file="/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/core_cell_lines.tsv"
else
    cell_file="/home/users/gsantamaria/projects/metabognn_dev/data/LINCS/selection/${pert_set}/cells.tsv"
fi
proj_dir="/scratch/users/gsantamaria/test_large_files/metabognn_dev/"
workers=64
mode="mc"
penalty="rank"
regress_g=""   # "regress_g" to remove the global axis g (output in <penalty>_gresid/)
qc_pass="qc_pass"   # "qc_pass" to fit only LINCS QC-passing wells (output in ..._qcpass/); "" for all wells
medium="/home/users/gsantamaria/projects/metabo_pert/data/GEMs/gem_mediums/Human2-GEM/rpmi_medium.json"

mkdir -p "logs/"

while IFS=$'\t' read -r cell; do
    job_name="limma_${pert_set}_${cell}_${mode}${regress_g:+_gresid}${qc_pass:+_qcpass}"
    sbatch \
        --job-name="$job_name" \
        --output="logs/${job_name}.out" \
        --error="logs/${job_name}.err" \
        launch_limma_DE_generic_mc.sh \
            "$proj_dir" \
            "$cell" \
            "$workers" \
            "$mode" \
            "$penalty" \
            "$medium" \
            "$regress_g" \
            "$qc_pass" \
            "$pert_set"
done < "$cell_file"