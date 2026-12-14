# mc_genepert_assoc: MetChange vs genetic perturbations (CRISPR / shRNA)

This folder holds the positive control of STATUS item l: does a knockout or
knockdown of a metabolic enzyme read, in MetChange, as a specific change in the
metabolites that enzyme's reactions produce? The pre-registered specification
(primary stratum: CRISPR non-landmark; replication cohort: shRNA non-landmark; statistics, target sets, null, secondary analyses) is in
STATUS item l, dated 2026-12-14. Record any deviation from it there.

The inputs are the limma labels of `scripts/compute_labels/`:
`results/labels/{crispr,shrna}/<CELL>/{expr_qcpass, metchange/rank_qcpass, metchange/rank_gresid_qcpass}/`.
Results go to `/scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_genepert_assoc/`.
Run the launchers from this folder.

| script | what it does | output |
|---|---|---|
| `target_efficacy.py` (`sbatch launch_target_efficacy.sh`) | Does each knockdown lower its own target's transcript (expression labels only), by L1000 feature space? This checks the specification's exclusion of CRISPR landmark targets from the primary. | `target_efficacy/`: `per_target.tsv`, `summary_by_space.tsv`, `summary_by_cell.tsv`, `tests.tsv`, `pct_ecdf.png` |

Still to write, per the specification:
- target sets and GPR visibility classes from Human-GEM;
- producer-average expression labels for CRISPR and shRNA;
- the permutation test (CRISPR primary, shRNA non-landmark replication, secondaries).

## target_efficacy.py

For each knockdown of gene E in a cell line, it computes:
- `own_lfc`, `own_p`, `own_q`: E's own log2FC, p and q under its own knockdown;
- `pct`: where `own_lfc` falls among E's log2FC under every other knockdown of
  the line. 0 means lowest, and it is uniform if the knockdown has no effect on
  its target;
- `z_vs_others`: the same, as a z-score.

Results are grouped by set × feature space (landmark, best inferred, inferred,
not in L1000), with these tests:
- each group against no effect: `pct` median below 0.5, and an excess of
  `pct` < 0.05;
- landmark against each other space (Mann-Whitney on `pct`).

shRNA landmark targets are the reference: they should drop clearly.
