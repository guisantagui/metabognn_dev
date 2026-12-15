# compute_labels: limma labels per perturbation

For each perturbation of a cell line, `limma_DE.R` fits treated wells against
the control wells of the same batches and timepoint, blocking by batch. The
features are either genes (expression labels) or metabolites (MetChange
labels). The output is a perturbation × feature table of log2FC, p and q
values, which the downstream analyses and the target-prediction models use as
labels.

Inputs come from `scripts/parse_lincs_data/` (expression matrices and `mdat.csv`)
and `scripts/metchange/` (MetChange matrices). Run the launchers from this
folder.

## Running it

```bash
cd scripts/compute_labels
bash launch_limma_celllist.sh <pert_set> [mode] [g] [qc] [penalty] [cells]
```

| argument | values | default |
|---|---|---|
| `pert_set` | `drugs`, `crispr`, `shrna` | required |
| `mode` | `mc` (MetChange labels), `expr` (expression labels), `prodavg` (no-LP baseline from `scripts/mc_genepert_assoc/build_producer_average.py`; output `<CELL>/prodavg/<penalty>...`) | `mc` |
| `g` | `none`, `regress_g` (remove the global axis `g` before fitting) | `none` |
| `qc` | `qc_pass` (LINCS QC-passing wells only), `all` | `qc_pass` |
| `penalty` | MetChange penalty, i.e. the input `<penalty>_concat/` | `rank` |
| `cells` | comma-separated cell lines of the list, to run only these (e.g. `A375,ASC`) | all |

- **Cell lines:** `drugs` uses `data/LINCS/core_cell_lines.tsv`; `crispr` and
  `shrna` use `data/LINCS/selection/<pert_set>/cells.tsv`.
- **Skipped lines:** a cell line whose input matrix doesn't exist is skipped
  with a message. For example, drugs YAPC, MDAMB231 and U2OS have no MetChange
  results.
- **Jobs:** one `launch_limma_DE_generic_mc.sh` job per cell line
  (128 cores, 200 GB, 2 days).

Examples:

```bash
bash launch_limma_celllist.sh drugs                  # MetChange labels, QC-passing wells
bash launch_limma_celllist.sh drugs mc regress_g     # same, with g removed
bash launch_limma_celllist.sh drugs expr             # expression labels, QC-passing wells
bash launch_limma_celllist.sh crispr                 # after scripts/metchange for crispr
bash launch_limma_celllist.sh shrna expr none qc_pass rank A375,ASC   # two cell lines only
```

**Where to submit:** the jobs ask for 128 cores and 200 GB, which iris batch
nodes (28 cores, 112 GB) cannot give. Submit from an aion login node; scratch is
shared.

### Recomputing the drug labels (STATUS to-do of 2026-12-15, group 0)

The drug labels fitted before 2026-12-10 include wells that fail LINCS QC, and
only HEPG2 has `g`-removed labels. To refit them for all core cell lines:

```bash
cd scripts/compute_labels

# 0.1 QC-passing wells only (qc_pass is the default)
bash launch_limma_celllist.sh drugs expr             # labels/drugs/<CELL>/expr_qcpass/
bash launch_limma_celllist.sh drugs mc               # labels/drugs/<CELL>/metchange/rank_qcpass/

# 0.2 the same with the global axis g removed
bash launch_limma_celllist.sh drugs mc regress_g     # labels/drugs/<CELL>/metchange/rank_gresid_qcpass/

# 0.3 no-LP baseline (producer average). Needs the pvals.csv of 0.2 for the row list.
cd ../mc_genepert_assoc
sbatch launch_build_producer_average.sh --sets drugs
cd ../compute_labels
bash launch_limma_celllist.sh drugs prodavg regress_g   # labels/drugs/<CELL>/prodavg/rank_gresid_qcpass/
```

- Each line submits one job per cell line. YAPC, MDAMB231 and U2OS are skipped
  by the `mc` and `prodavg` modes until their MetChange results are
  concatenated (`scripts/metchange/README.md`:
  `sbatch --array=10-12 ... mc_res_concat_list_launcher.sh drugs`).
- To run only some lines, give them as the sixth argument, for example the
  five PRISM lines:
  `bash launch_limma_celllist.sh drugs mc regress_g qc_pass rank A375,A549,HT29,MCF7,PC3`.
- MetChange itself is computed per well, so it is not rerun.
- The old directories (`expr/`, `metchange/rank/`, `metchange/rank_gresid/`)
  are left in place.

**Resuming:** each perturbation's fit is saved in `<out_dir>/checkpoints/`.
If a job hits the time limit, resubmit the same command and it continues where
it stopped. Once the final tables are written the launcher deletes the
checkpoints (since 2026-12-15).

**File quota:** the checkpoints are one file per perturbation, and scratch
allows 1,000,000 files per user. The 12 drug lines have about 305,000
perturbations per label type, so three label types in flight at once exceed the
quota: every fit then fails with "function calls resulted in an error", or the
final write fails with "Disk quota exceeded". Submit a few cell lines at a time
(sixth argument) and check `lfs quota -h -u $USER /scratch` first. Nothing is
lost when it happens: free files and resubmit the same command.

**Memory:** the expression matrices of the largest lines (A549, MCF7, PC3,
U2OS) do not fit 64 forked workers in 200 GB ("unable to fork ... Cannot
allocate memory", or an OOM kill). Set fewer workers for those:
`WORKERS=20 bash launch_limma_celllist.sh drugs expr none qc_pass rank A549,MCF7,PC3,U2OS`. The checkpoint manifest records the perturbations, features,
`--regress_g` and `--qc_pass_only`, and limma stops instead of mixing in
checkpoints made with other settings.

## Outputs

Everything is written under
`/scratch/users/gsantamaria/test_large_files/metabognn_dev/results/labels/<pert_set>/<CELL>/`:

```
expr[_gresid][_qcpass]/                    expression labels
metchange/<penalty>[_gresid][_qcpass]/     MetChange labels
```

Each output directory contains:

| file | content |
|---|---|
| `log2FC.csv`, `pvals.csv`, `qvals.csv` | perturbation × feature |
| `basal.csv` | control means |
| `fit_info.csv` | per perturbation: wells, controls, batches, within-batch correlation. Perturbations with no matched controls or fewer than 3 wells (no residual df) get NA columns |
| `reference_level.txt` | sign convention: treated − control |
| `qc_filter.txt` | with `qc_pass`: wells removed, and why |
| `g_labels.csv`, `g_params.csv`, `g_samples.csv`, `g_qc.txt` | with `regress_g`: `g` fitted as its own outcome, the per-feature slopes, per-well `g`, and the PC1 check |
| `fit_info_nsig.csv` + plot | significant features vs wells per perturbation (`check_limma_nsign_vs_nsamps.py`) |

The drug labels written before 2026-12-10 (`expr/`, `metchange/rank/`,
`metchange/rank_gresid/`) include wells that fail LINCS QC: 15–39% per cell
line (`qc_audit_lincs.py`). The `_qcpass` labels are primary for new work.

## Options of limma_DE.R

`--expr`, `--mdat`, `--out_dir`, `--workers`, plus:
- `--reader fread|lines`: use `lines` for MetChange matrices of ~150k columns,
  on which `fread` crashes;
- `--regress_g`: per-sample `g` is the mean of per-feature z-scores, equal to
  PC1. Each feature's slope on `g` is fitted on all wells (batch-centred) and
  removed;
- `--qc_pass_only`, `--instinfo`: keep wells with `qc_pass == "1"` (from
  `mdat.csv`, or from `instinfo_beta.txt` if `mdat.csv` lacks the column), and
  drop perturbation wells of batches left without controls. This is the rule of
  `parse_lincs_data/lincs_select.R`;
- `--perts <file>`: fit only these perturbations.

## Other files

| file | purpose |
|---|---|
| `launch_limma_DE_generic_mc.sh` | one cell line (positional: `proj_dir cell workers mode [penalty] [medium] [regress_g] [qc_pass] [pert_set]`) |
| `launch_limma_DE_generic.sh` | one cell line, expression only (`proj_dir cell workers [qc_pass] [pert_set]`); called by `parse_lincs_data/launch_get_lincs_generic.sh` |
| `check_limma_nsign_vs_nsamps.py` | number of significant features vs number of wells, per perturbation |
| `qc_audit_lincs.py` | how many QC-failed wells went into the drug labels, and their relation to `g` (2026-12-10) |
| `launch_limma_DE_<CELL>_{expr,mc}.sh`, `launch_limma_DE_HEPG2_mc_gresid.sh` | earlier single-cell runs, kept for the record |
| `fix_limma_reference_sign.py`, `limma_reference_order.R`, `check_limma_sign_fix.py`, `compare_label_dirs.py`, `launch_fix_limma_reference_sign_*.sh`, `launch_compare_label_dirs.sh`, `move_corr_files*.sh`, `rsync_flipped_files.sh` | one-off fix of the labels that limma wrote as control − treated before the reference level was set explicitly |
| `mechange_vs_exp_fit_info_comp.py` | compares fit info between MetChange and expression labels |
