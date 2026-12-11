# metchange: per-well metabolic signatures with MetChange

MetChange turns a well's expression profile into one cost per metabolite: how
hard it is to produce that metabolite, given gene penalties on the reactions of
Human-GEM. Higher cost means harder to produce. It works in two linear
programs:
- **LP1** gives each metabolite's maximum production flux. It depends only on
  the GEM and the medium, so it is computed once.
- **LP2** runs per well and gives the penalty-weighted cost of producing each
  metabolite.

Each well is computed independently, so removing wells later (for example
those failing QC) never requires rerunning MetChange.

The inputs are the matrices from `scripts/parse_lincs_data/`. The outputs are
used by `scripts/compute_labels/`. Run the launchers from this folder: they
need Gurobi, loaded through `module load math/Gurobi/...`.

## Running it

```bash
cd scripts/metchange
# 1. Penalties, batches, LP1 (once), then a MetChange array per cell line
sbatch -J metchange_master_<pert_set> \
       -o logs/metchange_master_<pert_set>.out -e logs/metchange_master_<pert_set>.err \
       metchange_list_launcher.sh <pert_set>            # drugs | crispr | shrna
# 2. When ALL MetChange array tasks of the set are done: concatenate
#    (one array task per line of the cell file; --array must cover them)
n=$(wc -l < <cell file>)
sbatch --array=1-${n} \
       -o logs/mc_concat_<pert_set>_%a.out -e logs/mc_concat_<pert_set>_%a.err \
       mc_res_concat_list_launcher.sh <pert_set>
```

For the current sets:

```bash
sbatch --array=1-9  -o logs/mc_concat_drugs_%a.out  -e logs/mc_concat_drugs_%a.err  mc_res_concat_list_launcher.sh drugs
sbatch --array=1-10 -o logs/mc_concat_crispr_%a.out -e logs/mc_concat_crispr_%a.err mc_res_concat_list_launcher.sh crispr
sbatch --array=1-11 -o logs/mc_concat_shrna_%a.out  -e logs/mc_concat_shrna_%a.err  mc_res_concat_list_launcher.sh shrna
# drugs, the 3 lines added later (YAPC, MDAMB231, U2OS) once their MetChange is done:
sbatch --array=10-12 -o logs/mc_concat_drugs_%a.out -e logs/mc_concat_drugs_%a.err mc_res_concat_list_launcher.sh drugs
```

**Before concatenating:**
- **Check that every array task of the cell line has finished.** The
  concatenation merges whatever batch files are present, so a line
  concatenated too early silently lacks wells.
- **A cell line that already has a `*_concat.csv` is skipped.** Set
  `overwrite=true` in the script to redo it.
- **The output** is
  `results/metChange/<pert_set>/<CELL>/rank_concat/expr_ensembl_rank_metChange_rpmi_medium_concat.csv`,
  which is the input of `compute_labels/launch_limma_celllist.sh <pert_set>`
  (mode `mc`).

**Logs:** the scripts set fixed log names with `#SBATCH --output/--error`:
- `metchange_list_launcher.sh` writes `logs/metchange_master.{out,err}`;
- `mc_res_concat_list_launcher.sh` writes `logs/mc_concat_celllist_<task>.{out,err}`.

Two sets submitted at the same time (for example `crispr` and `shrna`) would
therefore overwrite each other's logs. Give each submission its own names, as
above: `-J`, `-o` and `-e` on the command line override the `#SBATCH` lines.
For the concatenation:
`sbatch --array=1-${n} -o logs/mc_concat_<pert_set>_%a.out -e logs/mc_concat_<pert_set>_%a.err mc_res_concat_list_launcher.sh <pert_set>`.
The per-cell jobs submitted by the master already include the set in their log
names: `logs/mc_master_<pert_set>_<CELL>_rankAll.{out,err}`.

**Cell file:** `drugs` uses `data/LINCS/core_cell_lines.tsv`, where MetChange
has been run on the first 9 lines, hence `--array=1-9`. `crispr` and `shrna`
use `data/LINCS/selection/<pert_set>/cells.tsv`. The `--array` given on the
command line overrides the `#SBATCH --array=1-9` in the script.

**Per cell line,** `metchange_list_launcher.sh` submits
`launch_metchange_bigjob_generic.sh <CELL> <pert_set>`, which does the
following:
1. **Penalties:** `create_penalties.py --pen_mode rank` writes
   `expr_ensembl_rank.csv` next to the expression. Each gene's penalty comes
   from its rank within the well. It is recomputed only if the expression is
   newer.
2. **Batches:** `prepare_input_matrices.py` splits the wells into batches of
   1,000 in `cell_matrices/<pert_set>/<CELL>/batch_split/rank/`.
3. **LP1:** `run_metchange_exe_lp1.py` writes
   `results/metChange/lp1_fluxes.npy` if it is missing. It is shared by all
   sets.
4. **LP2 array:** `launch_metchange_array.sh` runs `run_metchange_exe.py`, one
   task per batch with at most 8 running at once. Results go to
   `results/metChange/<pert_set>/<CELL>/rank/`.

**Concatenation:** `mc_res_concat_list_launcher.sh` (`concat_mc_res.py`) writes
`results/metChange/<pert_set>/<CELL>/rank_concat/expr_ensembl_rank_metChange_rpmi_medium_concat.csv`.
That file is the input of `compute_labels/launch_limma_celllist.sh <pert_set>`.

**Settings:**
- penalty: `rank` over all genes;
- medium: RPMI (`data/GEMs/gem_mediums/Human2-GEM/rpmi_medium.json`);
- GEM: Human-GEM (`data/GEMs/Human-GEM/model/Human-GEM.xml`).

Why `rank` over all genes, with the common axis `g` removed afterwards at the
limma step: report 12 and STATUS.

## Options of create_penalties.py

- `--pen_mode rank` (default in the launchers); other modes are listed by
  `python create_penalties.py -h`.
- `--gem_only`: rank genes within the GEM genes only (output suffix
  `_gemonly`). Tested on HepG2 and NCI-60; not the default (STATUS item k).

## Other files

| file | purpose |
|---|---|
| `launch_metchange_bigjob_<CELL>.sh` (A375, HA1E, HCC515, HEPG2, HT29, MCF7, PC3, VCAP) | earlier per-cell runs of the drug set (old paths, through the symlinks) |
| `launch_metchange_bigjob_HEPG2_mixture.sh`, `_HEPG2_rankGemOnly.sh`, `_rnkAllPnlt.sh` | penalty variants on HepG2 / A549 |
| `launch_metchange_bigjob_NCI60_CORE.sh`, `_NCI60_CORE_rankGemOnly.sh`, `_NCI60_DepMap.sh` | NCI-60 runs for the flux validation (CellMiner and DepMap expression; reports 13 and 14) |
| `get_delta_mat.py`, `launch_get_delta_mat.sh` | MetChange minus the mean of the batch's controls, averaged per perturbation (an older alternative to limma labels) |
