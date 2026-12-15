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
