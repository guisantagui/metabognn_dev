# scripts/: what each folder does, and in which order

The project builds **metabolic labels** for LINCS perturbations: drugs, CRISPR
knockouts and shRNA knockdowns. These labels are tested against measured
phenotypes and used to train target-prediction models (FNN/GNN). Project
status, findings and open items are in `../STATUS.md`; write-ups are in
`../reports/`.

Most launchers are Slurm scripts that call their helpers by relative path, so
run them **from their own folder**. They use two environments:
- the `r-4.3.1` conda environment;
- the `metabolic_drug_repurposing` micromamba environment, plus Gurobi through
  `module load` for MetChange.

Large files are on scratch, under
`/scratch/users/gsantamaria/test_large_files/metabognn_dev/`, and the code and
small data are in this repository.

## The main pipeline

```
 LINCS predicted RNA-seq (.gctx, Ma'ayan CycleGAN)  +  data/LINCS/instinfo_beta.txt (QC), geneinfo_beta.txt
        |
  1. parse_lincs_data/   per-cell expression matrices        data/perturbation/lincs/cell_matrices/<set>/<CELL>/
        |
  2. metchange/          per-well metabolite costs           results/metChange/<set>/<CELL>/
        |
  3. compute_labels/     limma labels per perturbation       results/labels/<set>/<CELL>/{expr,metchange/<penalty>}[_gresid][_qcpass]/
        |
        +--> 4. mc_phenotype_assoc/   do the labels track measured phenotypes?   results/mc_phenotype_assoc/
        +--> 5. predict_targets/      target prediction from the labels          results/predict_targets/
                 (network from build_network/, drug targets from build_drug_targets/)
```

`<set>` is `drugs`, `crispr` or `shrna`. The commands for each step and each
set are in the folder's own README.md:

| step | folder | README |
|---|---|---|
| 1 | `parse_lincs_data/` | sample rule (QC, controls, batches); drugs, CRISPR and shRNA extraction; output layout |
| 2 | `metchange/` | penalties, LP1/LP2, MetChange array, concatenation |
| 3 | `compute_labels/` | `launch_limma_mc_celllist.sh <set> [mc\|expr] [none\|regress_g] [qc_pass\|all]`; output files |
| 4 | `mc_phenotype_assoc/` | `REPRODUCING.md`: which script produces each number of reports 08 onwards |
| 5 | `predict_targets/` | training runs and their shuffle controls |

In short, for one perturbation set:

```bash
repo=/home/users/gsantamaria/projects/metabognn_dev
cd $repo/scripts/parse_lincs_data && sbatch launch_get_lincs_pertset.sh crispr   # drugs: sbatch launch_get_lincs_celllist.sh
# when the extractions are done:
cd $repo/scripts/metchange && sbatch metchange_list_launcher.sh crispr
# when the MetChange arrays are done:
sbatch --array=1-$(wc -l < $repo/data/LINCS/selection/crispr/cells.tsv) mc_res_concat_list_launcher.sh crispr
# when the concatenation is done:
cd $repo/scripts/compute_labels && bash launch_limma_mc_celllist.sh crispr mc regress_g
```

**Two rules that hold across the pipeline:**
- **LINCS QC.** Only wells with `qc_pass == "1"` are used, because Ma'ayan's
  files include the failed wells. CRISPR and shRNA wells are filtered at
  extraction. The drug wells, extracted before this rule existed, are filtered
  at limma (`qc_pass`, the default of `launch_limma_mc_celllist.sh`).
- **The common axis `g`.** The mean of the per-metabolite z-scores (equal to
  PC1) dominates MetChange and is mostly not drug-driven. It is removed at the
  limma step with `regress_g`. See report 12 and STATUS.

## Other folders

| folder | what it does |
|---|---|
| `build_network/` | coupled network for the GNN: drug target → signalling → TF → enzyme gene → reaction → metabolite (OmniPath, CollecTRI, TRRUST, Human-GEM). `--network metabolic / tf / gene` for the ablations. KEGG-derived edges must not be redistributed |
| `build_drug_targets/` | drug → target table, with direction of effect, for the LINCS perturbagens (ChEMBL, DrugCentral, IUPHAR, ChemPert, Repurposing Hub) |
| `metaflux/` | METAFlux flux predictions: the original R package (`run_metaflux_R.R`; NCI-60 with CellMiner and DepMap expression) and a Python reimplementation (`run_metaflux.py`; not usable on the current Human-GEM, whose biomass fails). Reports 13 and 14 |
| `mc_phenotype_assoc/NCI60_CORE/` | NCI-60 flux validation: expression parsing (CellMiner, DepMap), dimensionality, `g` vs gene penalties, CellMiner vs DepMap agreement (report 14) |
| `metpath/` | MetPath pathways (Mattei et al. 2023): production and consumption pathways per metabolite from a reference flux state, then scoring of differential expression on them |
| `benchmarking/` | maps external compound screens (Attene-Ramos mitochondrial membrane potential, Hallinger, Schuhknecht) onto the LINCS perturbations by structure (`map_smiles.R`) |
| `schuhknecht_map/`, `schuhknecht_mc_assoc/`, `mc_schuhk_assoc/` | the Schuhknecht et al. A549 metabolomics comparison: drug mapping, MetChange vs metabolomics association, follow-up analyses |
| `utilities/` | notebooks: NCI-60 MetChange vs fluxes (`nci60_comp_mc_vs_fluxes.ipynb`), `g` removal (`regress_g.ipynb`), MMP/TCA sign check; Jupyter launcher, transfer helpers |
