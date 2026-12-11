# parse_lincs_data: from LINCS profiles to per-cell expression matrices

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
3. **Timepoint:** wells without a timepoint in the Ma'ayan metadata (3,171
   shRNA wells, some drug wells) get the `instinfo` `pert_time`, which always
   equals the time in the plate name. Without it they form separate
   `<name>_<dose>_nan` perturbations with very few controls. The shRNA
   `mdat.csv` files extracted on 2026-12-10 were patched with
   `fill_mdat_timepoint.py` (originals in `mdat_before_timepoint_fill.csv`).
4. **Batches without controls:** drop the perturbation wells of any batch left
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
| `launch_get_lincs_generic.sh` | one cell line: extraction, Ensembl conversion, then submits expression limma (`compute_labels/launch_limma_DE_generic.sh`) |
| `launch_get_lincs_celllist.sh` | **drugs** master: one `launch_get_lincs_generic.sh` job per line of `data/LINCS/core_cell_lines.tsv` |
| `launch_get_lincs_pertset.sh` | **crispr / shrna** master: selection, then one `launch_get_lincs_generic.sh` job per selected cell line |
| `fill_mdat_timepoint.py` | fills missing timepoints of already extracted `mdat.csv` files from `instinfo` (one-off, shRNA 2026-12-11) |
| `migrate_drugs_to_pertset.sh` | one-off move of the drug directories into `drugs/` (already run) |
| `get_lincs_pert_info.R` | drug metadata from the `.gctx` |
| `launch_get_lincs_exe_A549.sh` | old single-line launcher (old paths); kept for the record |

## Running the extraction

After extraction, MetChange is run with `scripts/metchange/` (see its
README.md), and the labels are fitted with `scripts/compute_labels/` (see its
README.md). `scripts/README.md` gives the order of the whole pipeline.

### Drugs

Cell lines: `data/LINCS/core_cell_lines.tsv`.

```bash
cd scripts/parse_lincs_data
sbatch launch_get_lincs_celllist.sh     # one launch_get_lincs_generic.sh job per cell line
```

This extracts, converts to Ensembl and submits expression limma. A cell line
is skipped if its expression labels already exist.

**The drug matrices were extracted without the QC filter.** They are kept as
they are, because the MetChange runs were computed from them; MetChange is
computed per well. QC is applied at the limma step instead
(`compute_labels/launch_limma_celllist.sh drugs ...`, `qc_pass` by default).
Do not re-extract the drugs with `--qc_pass_only`: `mdat.csv` would no longer
match the MetChange matrices.

### CRISPR and shRNA

```bash
cd scripts/parse_lincs_data
sbatch launch_get_lincs_pertset.sh crispr
sbatch launch_get_lincs_pertset.sh shrna
# only the selection, no extraction:  sbatch launch_get_lincs_pertset.sh crispr select_only
```

This writes the selection to `data/LINCS/selection/<set>/`, then submits one
job per selected cell line: extraction of the QC-passing wells of GEM-target
knockdowns and their vector controls, Ensembl conversion, and expression limma
on QC-passing wells (`labels/<set>/<CELL>/expr_qcpass/`).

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
| wells failing QC | 129,569 of 414,816 | 156,140 of 453,175 |
| cell lines | 10: U251MG, AGS, PC3, A549, YAPC, BICR6, HT29, A375, ES2, MCF7 | 11: VCAP, PC3, HT29, MCF7, A375, HA1E, HEPG2, A549, HCC515, NPC, ASC |
| GEM targets per line | ~1,170–1,190 (MCF7 819) | 476–995 |
| landmark targets per line | ~97 | ~220 |
| wells per target | ~6 | ~10 |

**Controls.** Every CRISPR batch has both vector controls (about 16
non-targeting guides) and untreated wells. 99.96% of shRNA knockdown wells have
a vector control in their batch at the same timepoint. Only `ctl_vector` is
used, pooled across names, as DMSO is pooled across plates for drugs.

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
