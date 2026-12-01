# Report 13 — Finding A is a property of the inactive group, and the global axis is structural

Follows report 11 §10 and report 12. Two things are settled here, both on HepG2:

1. **Where finding A comes from.** The new one-sample tests (each group against zero) and the `g`-removed arm
   from the report 11 rerun show which group deviates.
2. **Whether the global axis `g` is created by drugs.** This decides how to remove it before limma.

Sources: report 11 jobs 6428260 (Nov 27) and 6450351 (Nov 30); `onesample_results.tsv` and `set_results.tsv`
in `results/mc_phenotype_assoc/HEPG2/attene_{mc_ref,prodavg,resid,expr_ref}/`; a perturbation-level
stratification run ad hoc from `attene_mc_ref/set_member_values.npz`; and
`scripts/mc_phenotype_assoc/g_axis_source.py` (§6), with its output in
`results/mc_phenotype_assoc/HEPG2/g_axis_source/`.

## 1. Verdict first

**Finding A is not a membrane-potential phenotype as currently stated.**
- In MetChange, MMP-down drugs do not move the TCA endpoints, either absolutely or relative to the rest of the
  metabolome.
- The group that deviates is the **inactive reference group**.
- Once the global axis is removed, **MMP-up vs inactive gives the same AUROC as MMP-down vs inactive** (0.349
  vs 0.349). The contrast therefore separates "inactive" from "everything else", not MMP-down from the rest.
- The inactive group's deviation is concentrated in **non-responsive perturbations, mostly at 6 h**. That looks
  like a property of the noise floor or of composition, not biology.

**The global axis `g` is structural, not drug-driven.**
- It holds 93.5% of the variance in DMSO wells, and 93.6% even between replicate DMSO wells within one batch.
- Batch explains about half of its variance.
- The drug-specific share is about 12% of the variance in treated samples, and replicates agree weakly
  (split-half r 0.23).
- The slopes fitted on controls and on all samples give the same residual. So the all-sample fit in
  `scripts/utilities/regress_g.ipynb` is fine.

## 2. The report 11 rerun

The Nov 27 run (6428260) exited 0, but sections 8 (set-level part), 9.3, 10.2 and 11 failed. There were three
causes, all fixed:
- `feature_dimensionality.py` was not given `--sets`, so it looked for the sets file in the repo.
- The producer-average and residual arms were read from a path relative to the repo, although they were
  written to scratch. This bug predates this round of work.
- `compare_arms.py` rejected the new `median_raw` and `tz_mean` statistics.

The Nov 30 rerun (6450351) completed sections 8, 9 and 10.1–10.3. It was **killed by the 4 h time limit in
10.4**, so **section 11 did not run**. The section list in its header reads `8 9 10 1`, which looks like a typo
for `11`. To finish it, raise `--time` in `launch_report11_slurm.sh` (8 h should do) and submit
`sbatch launch_report11_slurm.sh 10 11`.

Two defects in the matched comparisons (9.4, 10.3), found in that log:
- **"matched on n_sig" is uninformative in the derived arms.** `global_residual/` and `producer_average/` have
  no q-values, so `n_sig` is 0 for every perturbation, and the log shows the imbalance going from `+0.00` to
  `+0.00`. The residual-arm result "AUROC 0.326 after matching on n_sig" is therefore just the pooled result
  on a subset, not a matched one.
- **"matched on z_cytotox" finds 0 pairs within the caliper in every arm.** Either the covariate is missing
  from the derived arms' `per_drug_scores.tsv`, or the caliper is mis-scaled. Not yet investigated.

## 3. One-sample decomposition of finding A (MetChange reference arm)

`tca_endpoints all_nohub`. Each drug's score is first aggregated over its perturbations; the test is a
Wilcoxon test against zero across drugs. `rand` is the fraction of size-matched random metabolite sets with a
|median| at least as large as the observed one.

| statistic | MMP-down (144 drugs) | inactive (475 drugs) | contrast AUROC |
|---|---|---|---|
| `z` (relative) | −0.10, p 0.10, rand 0.005 | **+0.23, p 5e-14**, rand 0.005 | **0.358** |
| `sign_mean` | −0.11, p 0.42 | −0.10, p 0.04, rand 1.0 | 0.513 |
| `median_raw` | −2.1, p 0.76 | −3.0, p 0.40, rand 1.0 | 0.518 |
| `tz_mean` | −0.02, p 0.98 | −0.05, p 0.09, rand 1.0 | 0.520 |

`tca` and `pyruvate` show the same pattern (inactive `z` +0.16 and +0.08, with p 3e-11 and 9e-7).

The absolute statistics are null for the contrast, and the significant one-sample result belongs to the
**inactive** group. Every absolute statistic in the inactive group is negative with random-set p ≈ 1.0. That
is a global shift that every metabolite shares, not a TCA-specific one.

**The global axis per drug** (mean raw label over metabolites, in cost units, from `colmean_z`):

| group | median `g` | p vs 0 |
|---|---|---|
| MMP-down | +3.9 | 0.48 |
| inactive | −20.7 | 0.002 |
| MMP-up | −69 | 0.0015 |

`z` for the TCA endpoints correlates with `g` across drugs (Spearman −0.35), because TCA's baseline cost is
below average and `z` works in raw units. Regressing `g` out of the drug scores leaves the contrast unchanged
(AUROC 0.362, p 5e-7). Adjusting each group to `g = 0` gives:
- inactive +0.234 (p 5e-15)
- MMP-down −0.065 (p 0.22)
- MMP-up −0.05 (p 0.91)

So the contrast is not an artefact of `g`, but in every version it is the inactive group that deviates.

## 4. The `g`-removed arm settles it

`attene_resid`: the label matrix with the global component removed (report 11 §10.1; 4.9% of the variance
remains). `tca_endpoints all_nohub`:

| statistic | MMP-down | inactive (472) | MMP-down vs inactive | MMP-up vs inactive |
|---|---|---|---|---|
| `z` | −0.003, p 0.49 | **+0.48, p 2e-26** | 0.349 | **0.349** |
| `median_raw` | +0.0001, p 0.99 | **+0.074, p 6e-23** | 0.350 | 0.366 |
| `sign_mean` | 0.00, p 0.50 | **+0.37, p 2e-22** | 0.371 | 0.372 |

All of the inactive-group rows have rand 0.005.

Three readings follow:
1. **MMP-down sits at zero on everything.** In this representation, mitochondrial depolarisation does not
   change TCA endpoint cost relative to the global axis.
2. **Inactive drugs make the TCA endpoints harder to produce than the global axis predicts**, strongly and
   coherently across `z`, the median and the sign.
3. **MMP-up drugs separate from inactive ones exactly as MMP-down drugs do.** A contrast that separates both
   phenotype directions from the reference equally is a property of the reference.

In this arm the absolute statistics agree with `z`. That is expected rather than a new finding: once `g` is
removed, the column mean is about zero, so "uncentred" and "relative to the global axis" coincide.

In the producer-average arm (`attene_prodavg`), MMP-down drugs show TCA producer genes relatively down
(`tca` `z` −0.12, p 2e-5, rand 0.005), but the contrast with inactive drugs is null (AUROC 0.467). This is the
only representation in which MMP-down deviates on its own. It is on the gene side, and only for the broad
`tca` set, which is contaminated (STATUS: under half citrate cycle).

## 5. Where in the inactive group the signal lives

Perturbation level, MetChange reference arm, `tca_endpoints all_nohub` `z`. A perturbation counts as
responsive if `n_sig > 0`.

| | MMP-down | inactive |
|---|---|---|
| responsive perturbations | −0.29 (p 1e-12) | −0.18 (p 7e-5) |
| non-responsive perturbations | −0.04 (p 0.64) | **+0.15 (p 4e-10)** |
| 6 h | −0.09 (n 144) | **+0.31 (n 430)** |
| 24 h | −0.17 (n 434) | −0.005 (n 775) |
| 48 h | −0.25 | +0.15 |
| share responsive | 22% (4.2 perturbations per drug) | 8% (2.7 per drug) |

- **Responsive perturbations of both groups move the same way**: TCA endpoints become relatively easier to
  produce, MMP-down drugs somewhat more so.
- **The inactive group's positive `z` comes from perturbations that changed nothing** (non-responsive), and is
  largest at 6 h. A perturbation without a transcriptional response should sit at zero. That it doesn't means
  that **`z = 0` is not "no change"**: the noise floor of `z` for the TCA endpoints is shifted, and the shift
  depends on timepoint.
- **The groups differ in composition.** Inactive drugs are 3× less often responsive and more often measured at
  6 h. Composition alone could produce a contrast in `z`.
- **A residual difference remains within strata**, about 0.1–0.2 in `z`. Report 09's matched check covered
  `n_sig` and cytotoxicity but not timepoint. A formal time × responsiveness stratified test has not been run.

This stratification was run ad hoc and is not yet scripted.

**The expression arm** (the `tca` gene set) is more symmetric: inactive `z` +0.08 (p 2e-4), MMP-down −0.06
(p 0.06). Both groups contribute there, in opposite directions.

## 6. Is the global axis drug-driven?

`g_axis_source.py`: HepG2 absolute MetChange (the rank concat: 5,707 metabolites, 27 dropped for NaN or zero
variance, 51,455 samples of which 2,895 are controls). It uses the same z-scoring as `regress_g.ipynb`, with
`g` = the mean over metabolites of the per-metabolite z-scores.

**The axis is there without drugs.**

| samples | PC1 variance fraction | match of PC1 loading with the all-sample slopes |
|---|---|---|
| all | 0.947 | 1.000 |
| treated | 0.947 | 1.000 |
| controls | 0.935 | 0.968 |
| controls, batch means removed | 0.936 | 0.848 |

Even comparing replicate DMSO wells within one batch, 94% of the variance falls on one axis. That is report
12's mechanism: the LP averages any variation in a sample's penalties, including pure noise, into a shift of
every metabolite. The slopes are close to uniform (mean 1.00, SD 0.09), as report 12 found for the PC1
loadings.

**What moves samples along it:**

| source | result |
|---|---|
| spread | var(`g`): controls 0.60, treated 0.96 |
| batch | R² 0.52 in controls, 0.43 in treated |
| timepoint | R² 0.03 |
| perturbation, within batch (treated) | R² 0.51 vs 0.30 ± 0.004 with labels shuffled within batch → about 0.21 of within-batch variance, **~12% of total** |
| replicate agreement | split-half r of batch-centred `g` 0.23, over 14,004 perturbations |
| within-batch SD of `g` | controls 0.54, treated 0.74 |
| treated samples more than 2 control SDs from their batch's controls | 10.6% (5% expected from noise) |

By timepoint, the treated spread of `Δg` against the controls' within-batch SD is:
- 6 h: 0.83 vs 0.72
- 24 h: 0.73 vs 0.49
- 48 h: 0.72 vs 0.37

At 6 h the drug-driven movement along `g` is barely distinguishable from noise.

**Where the slope is fitted makes no difference.** Slopes fitted on controls and on all samples correlate at
0.967. After removal, both leave 5.3% of the variance, with 22% of that on the residual's first component.

Report 12 called the level shift "real information: metabolic genes sit high in this transcriptome". That
holds for what it measures. But in this dataset, the variance along it is mostly batch and replicate noise.
Drugs contribute a reproducible minority.

## 7. Consequences

**For finding A.** The defensible statement is now narrower than STATUS's:

> In HepG2 MetChange, the TCA endpoints of inactive drugs sit higher, relative to the rest of the metabolome,
> than those of drugs with either MMP phenotype. The deviation is concentrated in non-responsive 6 h
> perturbations.

Nothing here shows a metabolic phenotype of membrane-potential loss. Two analyses decide whether anything
specific survives:
- the time × responsiveness stratified contrast;
- one-sample tests against an empirical reference (non-responsive or DMSO-vs-DMSO perturbations) instead of
  zero.

**For removing `g` (the FNN path, STATUS open item 3).** `g` is a structural channel mostly filled by batch and
noise, so removing it is justified. The decisions taken:

1. Remove `g` from the absolute MetChange scores, per cell line, **before** limma:
   - z-score each metabolite across samples;
   - `g` = the per-sample mean z;
   - regress each metabolite on `g` with its own slope.

   Use `g` rather than PC1: it means the same thing in every cell line and degrades safely where the axis is
   weaker. Never run one PCA across cell lines, or it removes cell identity.
2. Fit the slope on all samples, as `regress_g.ipynb` does (§6: no difference from a controls-only fit). Log
   the PC1–`g` correlation per cell line as a QC check, not as a gate.
3. Run `limma_DE.R` unchanged on the residual matrix. Its design is a small fit per perturbation against
   matched controls, with batch as a block, so `g` should not go into the design as a covariate.

   Effect sizes equal "regress out afterwards" when the slopes are the same. P-values and t-statistics are
   only correct when residualising first, because the correction afterwards needs the covariance between
   each coefficient and `Δg`.
4. Keep `g` as a separate feature, fitted as its own one-row limma outcome. Expect a reliability of about 0.2
   per perturbation.

**Points to fix in `regress_g.ipynb`** before its output feeds limma:
- **The `g` row appended to the output CSV.** Every downstream consumer treats rows as metabolites: the
  random-set nulls in `mc_phenotype_assoc.py`, feature_dimensionality, the FNN targets. Write `g` to its own
  file.
- **The output is in z units.** limma's `basal.csv` becomes about 0 and the effect sizes are in SDs. To keep
  cost units and basal-dependent statistics, back-transform with `Z_resid * sd + mean` before saving.
- **Features with any NaN are dropped** (27 in HepG2). `limma_DE.R` deliberately keeps features with some
  missing values.
- `load_mc(f)` ignores its argument, and the file is read twice. Writing with `float_format="%.7g"` keeps the
  CSV size in line with `create_penalties.py`.

## 8. Corrections

| claim | status |
|---|---|
| "in MMP-down drugs the TCA endpoints sit lower against the rest of the metabolome" (STATUS synthesis) | **misattributed**: the inactive group sits higher; MMP-down is at zero (§3, §4) |
| "removing the dominant global component: signal retained" (STATUS table) | **true for the contrast**, but the same arm shows MMP-up vs inactive at the same AUROC, so the signal is not MMP-down-specific (§4) |
| residual arm "matched on n_sig, AUROC 0.326" (job 6450351 §10.3) | **uninformative**: `n_sig` is 0 throughout in that arm (§2) |
| one-sample `z` against 0 as "no change" | **wrong reference**: non-responsive perturbations sit at +0.15 (§5) |

## 9. Open

1. **A time × responsiveness stratified test of the contrast**, plus one-sample tests against an empirical
   reference (non-responsive or DMSO-vs-DMSO) rather than zero. The `n_sig` it needs is in the reference
   arm's `per_drug_scores.tsv`.
2. **Finish report 11**: raise the time limit and run sections 10 (10.4 onwards) and 11.
3. **Fix the derived arms' matching**:
   - carry `n_sig` from the reference arm's q-values into `producer_average/` and `global_residual/`;
   - find out why `z_cytotox` matching yields 0 pairs in every arm.
4. **Produce `g`-residualised limma labels**: `regress_g.ipynb` with the §7 fixes, then `limma_DE.R` on the
   residual matrix and `g` as a separate one-row fit. Rerun the association on those labels; this is the
   proper version of the `attene_resid` arm, with p-values, so `tz_mean` becomes available.
5. **Check the 6 h positive offset in non-responsive perturbations**: does it appear in DMSO-vs-DMSO
   comparisons? If it does, `z` needs per-timepoint recentring before any one-sample test.

## 10. Reproducing

| result | how |
|---|---|
| §2 run status | `scripts/mc_phenotype_assoc/logs/report11_6428260.out`, `report11_6450351.out` |
| §3, §4 tables | `results/mc_phenotype_assoc/HEPG2/attene_{mc_ref,resid,prodavg}/{onesample,set}_results.tsv`, filtered to `tca_endpoints all_nohub`, groups `MMP_down` and `inactive` |
| §3 `g` per drug, §5 stratification | ad hoc, from `attene_mc_ref/set_member_values.npz` (`colmean_z`) and `per_drug_scores.tsv`; not yet scripted |
| §6 | `scripts/mc_phenotype_assoc/g_axis_source.py`, output `results/mc_phenotype_assoc/HEPG2/g_axis_source/g_axis_source.out`. Run with `srun -p interactive -c 8 --mem=64G` in the `metabolic_drug_repurposing` env, about 10 min |
