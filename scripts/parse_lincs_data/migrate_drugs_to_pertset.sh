#!/bin/bash
# One-off (2026-12-10): moves the per-cell drug (LINCS cp) directories into a
# drugs/ subdirectory, next to the new crispr/ and shrna/ ones:
#   data/perturbation/lincs/cell_matrices/<CELL> -> cell_matrices/drugs/<CELL>
#   results/metChange/<CELL>                     -> metChange/drugs/<CELL>
#   results/labels/<CELL>                        -> labels/drugs/<CELL>
# and leaves a symlink <CELL> -> drugs/<CELL> at each old path, so the scripts
# written before the reorganisation keep working. Files at the top of these
# directories (lp1_fluxes.npy, qc_audit_lincs.tsv, batch_split/) are not moved.
# Undo: for each symlink, rm it and mv drugs/<CELL> back.
#
# Usage: bash migrate_drugs_to_pertset.sh          (dry run: prints what it would do)
#        bash migrate_drugs_to_pertset.sh run

set -eo pipefail

proj_dir="/scratch/users/gsantamaria/test_large_files/metabognn_dev"
trees=("${proj_dir}/data/perturbation/lincs/cell_matrices"
       "${proj_dir}/results/metChange"
       "${proj_dir}/results/labels")
skip="^(drugs|crispr|shrna|batch_split)$"
mode="${1:-dry}"

for tree in "${trees[@]}"; do
    [[ "$mode" == "run" ]] && mkdir -p "${tree}/drugs"
    for d in "$tree"/*/; do
        d="${d%/}"
        name="$(basename "$d")"
        [[ "$name" =~ $skip ]] && continue
        [[ -L "$d" ]] && { echo "already a link: $d"; continue; }
        if [[ -e "${tree}/drugs/${name}" ]]; then
            echo "ERROR: ${tree}/drugs/${name} exists; not moving ${d}"
            exit 1
        fi
        echo "mv ${d} -> ${tree}/drugs/${name}; ln -s drugs/${name} ${d}"
        if [[ "$mode" == "run" ]]; then
            mv "$d" "${tree}/drugs/${name}"
            ln -s "drugs/${name}" "$d"
        fi
    done
done
[[ "$mode" == "run" ]] || echo "(dry run: nothing moved; rerun with 'run')"
