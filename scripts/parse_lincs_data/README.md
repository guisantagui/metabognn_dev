# parse_lincs_data: from LINCS profiles to per-cell matrices and labels

This folder turns the Ma'ayan lab predicted RNA-seq profiles of LINCS L1000
(CycleGAN, about 23,600 genes) into one expression matrix per cell line and
perturbation set. The sets are:

| set | LINCS type | `.gctx` | controls |
|---|---|---|---|
| `drugs` | `trt_cp` | `cp_predicted_RNAseq_profiles.gctx` | DMSO (`ctl_vehicle`) |
| `crispr` | `trt_xpr` | `xpr_predicted_RNAseq_profiles.gctx` | non-targeting guides (`ctl_vector`) |
| `shrna` | `trt_sh` | `shRNA_predicted_RNAseq_profiles.gctx` | GFP, EMPTY_VECTOR, LACZ, PGW, LUCIFERASE, RFP (`ctl_vector`) |

All controls come from `ctl_predicted_RNAseq_profiles.gctx`. The `.gctx` files
are on scratch at `/scratch/users/gsantamaria/test_large_files/metabognn_dev/data/perturbation/lincs/`.
The LINCS metadata (`instinfo_beta.txt`, `geneinfo_beta.txt`) is in
`data/LINCS/`; how it was downloaded is in `data/LINCS/notes.md`.

Run every launcher from its own folder (they call their scripts by relative
path), for example `cd scripts/parse_lincs_data && sbatch ...`.

## Sample rule (the same in every step)

`lincs_select.R` defines which wells are used. `get_lincs_exe.R`,
`get_lincs_celllist.R` and `compute_labels/limma_DE.R --qc_pass_only` all
apply this rule:

1. **QC:** keep only wells with `instinfo` `qc_pass == "1"`. A blank or
   missing flag counts as failed; the CRISPR plates XPR038–047 have only blank
   flags. **The Ma'ayan files include the failed wells:** 15–39% of drug wells
   per cell line, about 31% of CRISPR wells and about 34% of shRNA wells.
2. **Controls:** keep the controls of the perturbation batches. The batch is
   the first three fields of the well id, e.g. `XPR001_A375.311_96H`.
   Drugs keep DMSO; CRISPR and shRNA keep `ctl_vector`. Untreated wells
   (`ctl_untrt`) are not used: they skip lentiviral infection and selection,
   so every knockdown would differ from them by the infection response.
3. **Batches without controls:** drop the perturbation wells of any batch left
   without controls.

limma then compares each perturbation with the controls of its own batches at
the same timepoint.

## Output layout (scratch, `proj_dir=/scratch/users/gsantamaria/test_large_files/metabognn_dev`)

```
data/perturbation/lincs/cell_matrices/<set>/<CELL>/   expr.csv, expr_ensembl.csv, mdat.csv, penalties, batch_split/
results/metChange/<set>/<CELL>/                       MetChange per batch (<penalty>/) and concatenated (<penalty>_concat/)
results/metChange/lp1_fluxes.npy                      LP1 (GEM + medium only), shared by all sets
results/labels/<set>/<CELL>/                          limma labels: expr[_qcpass]/, metchange/<penalty>[_gresid][_qcpass]/
```

The drug directories used to be directly under `cell_matrices/`, `metChange/`
and `labels/`. `migrate_drugs_to_pertset.sh` moved them into `drugs/` on
2026-12-10 and left symlinks `<CELL> -> drugs/<CELL>`, so older scripts still
work.

## Files

| file | what it does |
|---|---|
| `lincs_select.R` | the sample rule above (sourced by the R scripts) |
| `get_lincs_exe.R` | extracts one cell line: `expr.csv` (genes x wells, perturbations then controls) and `mdat.csv` (`batch`, `exper_group`, `perturbation` = name_dose_time, and with `--instinfo` also `qc_pass`, `pert_type`) |
| `get_lincs_celllist.R` | counts, per cell line and perturbation, the wells that `get_lincs_exe.R` would extract (metadata only) |
| `select_lincs_targets.py` | CRISPR/shRNA: maps target symbols to GEM genes (same mapping as the expression), tags each target landmark / inferred (`geneinfo_beta.txt`), and picks cell lines |
| `expr_symb_to_ensembl.py`, `gene_id_mapping.py` | symbols to Ensembl ids (HGNC approved; previous/alias symbols only if unique; GEM overrides). Writes `expr_ensembl.csv` and `expr_ensembl_mapping.tsv` |
| `launch_get_lincs_generic.sh` | one cell line: extraction, Ensembl conversion, then submits expression limma |
| `launch_get_lincs_celllist.sh` | **drugs** master: one `launch_get_lincs_generic.sh` job per line of `data/LINCS/core_cell_lines.tsv` |
| `launch_get_lincs_pertset.sh` | **crispr / shrna** master: selection, then one `launch_get_lincs_generic.sh` job per selected cell line |
| `migrate_drugs_to_pertset.sh` | one-off move of the drug directories into `drugs/` (already run) |
| `get_lincs_pert_info.R` | drug metadata from the `.gctx` |
| `launch_get_lincs_exe_A549.sh` | old single-line launcher (old paths); kept for the record |

## Drugs

Cell lines: `data/LINCS/core_cell_lines.tsv`. MetChange has been run on the
first 9 of them.

```bash
# 1. Extraction + Ensembl conversion + expression limma
#    (if the expression labels already exist, the cell line is skipped)
cd scripts/parse_lincs_data
sbatch launch_get_lincs_celllist.sh
```

**The drug matrices were extracted without the QC filter.** They are kept as
they are, because the MetChange runs were computed from them and MetChange is
computed per well. QC is applied at the limma step instead. Do not re-extract
the drugs with `--qc_pass_only`: `mdat.csv` would no longer match the MetChange
matrices.

```bash
# 2. Expression labels on QC-passing wells (labels/drugs/<CELL>/expr_qcpass/)
cd scripts/compute_labels
proj=/scratch/users/gsantamaria/test_large_files/metabognn_dev
while read -r cell; do
    sbatch --job-name="limma_drugs_${cell}_expr_qcpass" \
           --output="logs/limma_drugs_${cell}_expr_qcpass.out" \
           --error="logs/limma_drugs_${cell}_expr_qcpass.err" \
           launch_limma_DE_generic.sh "$proj" "$cell" 64 qc_pass drugs
done < /home/users/gsantamaria/projects/metabognn_dev/data/LINCS/core_cell_lines.tsv

# 3. MetChange (rank penalties over all genes, RPMI medium), then concatenate
cd scripts/metchange
sbatch metchange_list_launcher.sh drugs
sbatch --array=1-9 mc_res_concat_list_launcher.sh drugs

# 4. MetChange labels: edit the top of launch_limma_mc_celllist.sh:
#    pert_set="drugs", qc_pass="qc_pass", regress_g="regress_g" (or "" without g removal)
cd scripts/compute_labels
bash launch_limma_mc_celllist.sh
```

## CRISPR and shRNA

```bash
# 1. Selection + extraction + Ensembl conversion + expression limma (QC-passing wells)
cd scripts/parse_lincs_data
sbatch launch_get_lincs_pertset.sh crispr
sbatch launch_get_lincs_pertset.sh shrna
#    To write only the selection, add select_only:
#    sbatch launch_get_lincs_pertset.sh crispr select_only
```

The selection is written to `data/LINCS/selection/<set>/`:

| file | content |
|---|---|
| `counts/` | wells per cell line x perturbation after the sample rule (`get_lincs_celllist.R`), and `selection_log.txt` |
| `target_mapping.tsv` | every target symbol: Ensembl id, in GEM, L1000 feature space (landmark = measured; best inferred / inferred = imputed by L1000; not in L1000 = only in the Ma'ayan genes), kept |
| `perts.csv` | GEM targets kept: the `--drugs` file of `get_lincs_exe.R`, so only GEM-gene knockdowns are extracted |
| `cells.tsv` | cell lines extracted |
| `cell_summary.tsv` | per cell line: targets, wells, controls, targets per feature space |

The thresholds are set at the top of `launch_get_lincs_pertset.sh`:
- at least 2 wells for a target to count in a cell line;
- at least 100 targets and 10 control wells for a cell line to be kept.

Result on 2026-12-10:

| | CRISPR | shRNA |
|---|---|---|
| cell lines | 10: U251MG, AGS, PC3, A549, YAPC, BICR6, HT29, A375, ES2, MCF7 | 11: VCAP, PC3, HT29, MCF7, A375, HA1E, HEPG2, A549, HCC515, NPC, ASC |
| GEM targets per line | ~1,170–1,190 (MCF7 819) | 476–995 |
| landmark targets per line | ~97 | ~220 |
| wells per target | ~6 | ~10 |

```bash
# 2. MetChange, then concatenate (one array task per line of cells.tsv)
cd scripts/metchange
sbatch metchange_list_launcher.sh crispr
n=$(wc -l < /home/users/gsantamaria/projects/metabognn_dev/data/LINCS/selection/crispr/cells.tsv)
sbatch --array=1-${n} mc_res_concat_list_launcher.sh crispr
#    (same for shrna)

# 3. MetChange labels: edit the top of launch_limma_mc_celllist.sh:
#    pert_set="crispr" (or "shrna"), qc_pass="qc_pass", regress_g as needed
cd scripts/compute_labels
bash launch_limma_mc_celllist.sh
```

For CRISPR and shRNA, `--qc_pass_only` in limma removes nothing, because the
extraction already applied the rule. It is kept so that every label set goes
through the same definition, and its `qc_filter.txt` confirms that 0 wells were
removed.

## Caveats

- **Perturbations are pooled by name.** Guides or hairpins targeting the same
  gene are pooled, and so are the doses × timepoints of a drug
  (`perturbation` = name_dose_time). shRNA has 96, 120 and 144 h timepoints;
  limma matches controls by timepoint.
- **Circularity depends on the method and the target.** shRNA degrades the
  target mRNA, so a landmark target's own expression shows the knockdown
  directly. CRISPR knockouts often leave the transcript. Most targets are not
  measured by L1000. See STATUS item l (2 × 2 design: method × landmark /
  inferred target).
- **Cell lines dropped by the selection.** After QC, the CRISPR lines DLD1,
  HCC44 and a few others (K562, THP1, …) have fewer than 100 GEM targets, and
  so do about ten shRNA lines. See `cell_summary.tsv`.
