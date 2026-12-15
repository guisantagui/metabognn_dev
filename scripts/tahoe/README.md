# tahoe: Tahoe-100M (CC0; huggingface.co/datasets/tahoebio/Tahoe-100M)

This folder holds the Tahoe-100M data: about 100 M single cells, 50 cancer lines,
379 drugs × 3 doses (0.05 / 0.5 / 5 µM), 24 h, DMSO controls on each of 14 plates.
The plan is in STATUS item i (step 0) and in the 2026-12-15 note there.

## Steps

```bash
cd scripts/tahoe
bash fetch_tahoe_metadata.sh      # small metadata tables -> data/tahoe/metadata/; obs_metadata (2.3 GB) -> <scratch>/data/tahoe/metadata/
srun -p interactive -c 2 --mem=32G -t 00:40:00 bash -lc 'micromamba activate metabolic_drug_repurposing; python tahoe_panel_check.py'
```

`tahoe_panel_check.py` counts three things:
- drugs with annotated targets, how many of those are in the FNN network, and
  how many hit a Human-GEM enzyme;
- cells per drug × dose × line;
- overlap with LINCS: lines matched by Cellosaurus id, drugs by name, alias,
  SMILES, or name without a salt suffix.

Outputs go to `<scratch>/results/tahoe/panel_check/`: `summary.txt`, `drugs.tsv`,
`cell_lines.tsv`, `coverage.tsv`, `overlap_pairs.tsv`.

## Pseudobulk counts (added 2026-12-15)

The expression table is 3,388 parquet shards of about 100 MB (338 GB), one row per cell, raw
counts. It holds exactly the 95,624,334 cells with `pass_filter == 'full'`. A sample is one well
(one drug at one dose) with the 50 lines pooled, so the pseudobulk unit is sample × cell line
(about 67,000 profiles). `build_tahoe_pseudobulk.py` downloads the shards, sums them and deletes
them as it goes, so the 338 GB never sit on scratch.

```bash
cd scripts/tahoe
bash submit_tahoe_pseudobulk.sh     # array of 34 tasks (8 at a time), then the merge
```

- **Step 1, array** (`launch_tahoe_pseudobulk.sh`; 2 cores, 24 GB, about 15 min per task): task
  *i* takes shards 100 *i* to 100 *i* + 99. Each shard is downloaded to `<work>/tmp/`, read and
  deleted before the next one, so at most 8 shards (under 1 GB) are on disk at once. The task
  writes one partial, `<work>/partials/chunk_<start>_<end>.npz` (a few hundred MB; about 10 GB
  for all 34).
- **Step 2, merge** (32 GB, starts only if every array task succeeded): sums the partials per
  sample × cell line, plate by plate, runs the checks, and deletes the partials if all pass.
- **After a failure:** a task whose partial exists does nothing, so resubmit the failed tasks
  (`sbatch --array=5,12 launch_tahoe_pseudobulk.sh`), cancel the pending merge and submit it by
  hand: `sbatch --array=0 --mem=32G launch_tahoe_pseudobulk.sh merge`.
- **Run it on compute nodes.** They reach Hugging Face. On the login node the same code was
  about six times slower in the test.

`<work>` is `<scratch>/data/tahoe/pseudobulk/`. Outputs of the merge:

| file | content |
|---|---|
| `counts_plate<k>.npz` | scipy CSR matrix of summed raw counts (int64): rows = the plate's sample × cell line groups, columns = genes. Load with `z = np.load(f); scipy.sparse.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=z["shape"])` |
| `groups.tsv` | one row per group: `plate`, `row` (in that plate's matrix), `sample`, `drug`, `dose`, `dose_unit`, `cell_line_id` (Cellosaurus), `cell_name`, `depmap_id`, `n_cells`, `total_counts`, `n_genes_detected` |
| `genes.tsv` | `column`, `token_id`, `ensembl_id`, `gene_symbol` (62,710 genes) |
| `merge_log.txt` | the totals and the checks |

Checks made by the merge: every shard seen exactly once; total cells equal to the dataset's row
count; no group on two plates; cells per sample × cell line equal to those of `obs_metadata`
(`pass_filter == 'full'`).

Record layout, verified on shard 0: the first entry of every cell is a marker (token 1,
expression −2.0), and gene tokens run from 3 to 62,712, so column = token − 3. Rows within a
plate are shuffled, so one shard holds cells of every sample of its plate.

Tested on 2026-12-15 on six shards (169,350 cells of plate 4), both steps, on a compute node.
The Slurm launcher and the full run have not been executed yet.

Next step, not written yet: turn the counts into the per-cell-line expression matrices that
`scripts/metchange/` reads (normalisation, a minimum number of cells per group, DMSO controls
per plate).

## Results (2026-12-15)

**Drugs:** 379 names; a few are salt forms of the same compound.
- 264 have at least one annotated target, and all 264 have a target in the
  network (278 of 280 distinct targets are network proteins).
- 67 hit a Human-GEM enzyme, broadly defined: this includes CYPs, PTGS, PDEs,
  PI3K and SLC transporters.
- The core metabolic subset includes the antifolates and other nucleotide
  inhibitors (methotrexate, pemetrexed, trimetrexate, raltitrexed, 5-FU,
  hydroxyurea), the statins, eflornithine, allopurinol, PARP inhibitors and
  auranofin.

**Coverage:** all 50 lines for every drug. Median 1,296 cells per
drug × dose × line; 5% of conditions have fewer than 50 cells.

**LINCS overlap:**
- 12 Tahoe lines match a LINCS line. Tahoe's HepG2/C3A has its own Cellosaurus
  id, so it does not match LINCS HEPG2.
- 237 Tahoe drugs were profiled in LINCS.
- There are 664 drug × line pairs in both datasets. In the two lines with
  LINCS MetChange labels here (A549, HT29), that's 422 pairs (215 drugs), 388
  of them with a 24 h LINCS well.

**Not used:** the distributed `pseudobulk_differential_expression` (about 92 GB)
holds DE statistics, not expression levels. MetChange ranks expression within
each sample, so pseudobulk expression has to be built from the cells.
