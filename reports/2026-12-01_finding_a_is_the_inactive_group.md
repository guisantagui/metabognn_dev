# Report 13 — Finding A is a property of the inactive group, and the global axis is structural

Follows report 11 §10 and report 12. Two things are settled here, both on HepG2:

1. **Where finding A comes from.** The new one-sample tests (each group against zero) and the `g`-removed arm
   from the report 11 rerun show which group deviates.
2. **Whether the global axis `g` is created by drugs.** This decides how to remove it before limma.

**Part II (§11–§18), added the same day**, is a separate question: on the NCI-60 cell lines with measured
exchange fluxes, does MetChange or METAFlux track metabolism? It also reviews METAFlux's own validation.

**Part III (§19–§23), added the same day**, returns to the two phenotype findings:
- the MMP energy-set contrasts on the `g`-removed limma labels, adjusted for timepoint and responsiveness;
- an audit of finding B (PRISM proliferation ↔ nucleotides) with the checks that undid finding A.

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

---

# Part II — NCI-60: MetChange and METAFlux against measured exchange fluxes

## 11. Verdict first

**Neither MetChange nor METAFlux tracks how exchange fluxes differ between cell lines.** On the
pre-registered test (per metabolite, across lines, with the lines permuted as a whole), every arm is null:
- MetChange with `g` removed;
- MetChange with GEM-only ranks;
- METAFlux with CellMiner expression;
- METAFlux with DepMap expression;
- an expression-only producer-average null.

The test is weak: 11 lines, null SD of the mean correlation about 0.10. So this rules out a strong
between-line signal, not a weak one.

**METAFlux's published NCI-60 validation does not test expression.** I reproduce its numbers:
- overall pooled Spearman 0.70–0.75 (paper 0.74);
- per cell line 0.71–0.74 (paper 0.7–0.8);
- ornithine −0.58 with DepMap (paper about −0.5).

But both statistics are unchanged when each line is given **another line's** predictions, or one average
profile for every line. METAFlux's predicted exchange profile is about 95% the same in every line, fixed by the
medium, the network and the biomass. The expression-dependent part changes almost completely between two
RNA-seq datasets of the same lines (median r 0.09) and matches the measured differences with neither. The
paper's own control is consistent with this: without the medium, the overall Spearman drops to 0.15.

**One positive hint, exploratory:** MetChange's global axis `g` tracks measured growth rate across the 11 lines
(Spearman −0.65, p 0.03): lines scored as globally cheaper to produce in grow faster. Expression's own mean axis
does not (−0.15).

## 12. Data and mapping

- **Fluxes:** S5 of the Human1 paper (Robinson et al. 2020), 11 lines × 26 exchanges plus growth. The
  values are themselves from Zielinski et al. 2017. Its Human1 ids map to Human-GEM through `reactions.tsv`
  (`rxnHMR2ID`: `HMR_9135` → `MAR09135`; `biomass_human` → `MAR13082` through `rxnRetired`). Each exchange
  carries one `[e]` metabolite, and all 26 are MetChange features (`data/validation/human1_nci60/s5_exchange_map.tsv`).
- **Only about 14 of the 25 informative metabolites can carry metabolite-specific signal.** Nine essential amino
  acids have identical MetChange profiles (pairwise r ≥ 0.9999), and choline and carnitine nearly so (0.995):
  they are costed by import, so they move with `g` only. Folate is dead. The ones the network can produce are:
  lactate, pyruvate, glucose, AKG, glycine, alanine, serine, ornithine, proline, glutamate, glutamine,
  asparagine, aspartate and arginine.
- **A mapping bug, fixed:** CellMiner still uses the old symbol `QARS`. HGNC lists it as a previous symbol of
  both QARS1 and EPRS1, so the project mapping dropped it, and QARS1 (glutaminyl-tRNA synthetase) was missing
  from `nci60_expr_ensembl.csv`.
  - `parse_NCI60_data.py` now resolves ambiguous old symbols within the dataset: CellMiner also lists `EPRS`,
    so its `QARS` is QARS1.
  - QARS1 is the only GEM gene affected. The MetChange NCI-60 runs predate the fix and need rerunning.
- **DepMap expression** (Public 26Q3, log2(TPM + 1), `parse_NCI60_depmap.py`):
  - **Lines:** 49 of the 60 NCI-60 lines. NCI/ADR-RES and MDA-N are not DepMap models; nine more have no
    RNA-seq. All 11 flux lines are present.
  - **Genes:** DepMap includes the 13 mtDNA-encoded OXPHOS genes that CellMiner lacks.
- **CellMiner and DepMap agree only moderately on how lines rank.**
  - Per line, across genes, they agree well (median r 0.89). Per gene, across lines, only moderately (median
    r 0.53).
  - Three flux lines match their own counterpart poorly, after centring each gene: SR (r 0.21; DepMap's is
    SR-786, CVCL_1711) and MDA-MB-231 (0.32); RPMI-8226 is closer to SR than to itself.

## 13. NCI-60 MetChange is one-dimensional too

`scripts/mc_phenotype_assoc/NCI60_CORE/nci60_dimensionality.py`, 60 lines (at most 59 dimensions):

| matrix | PC1 | PR | eig@90% |
|---|---|---|---|
| expression, all genes | 15.0% | 19.9 | 41 |
| rank penalties | 12.6% | 25.3 | 43 |
| **MetChange** | **87.7%** | **1.30** | 2 |
| MetChange minus `g` | 23.2% | 8.78 | 19 |
| MetChange, GEM-only ranks | 75.7% | 1.72 | 5 |
| iid Gaussian / features shuffled | 2.0% | 58.4 | 53 |

- **`g` is PC1** (r −0.9999). Removing leukaemia lines leaves it unchanged.
- **Unlike HepG2, the line's mean GEM penalty explains only 14% of `g`.** With GEM-only ranks it explains
  0.3%, yet `g` keeps 76% of the variance and is the same axis (r 0.89 between the two rankings).
- **Tissue explains `g` only at chance level** (14.8% vs ~14%). Colon lines sit at both extremes.
- **Re-ranking mostly changes `g`, not the information underneath:** the `g` residuals of the two rankings
  correlate at a median 0.96 per metabolite.
- **`g` follows many penalties moderately, not a few strongly** (`nci60_g_gene_penalty.py`):
  - 43 genes pass the family-wise threshold (|r| ≥ 0.52) with all-genes ranks, 17 with GEM-only ranks.
  - Positive genes are core metabolism (ACO2, GPI, TECR, HSD17B10). Negative genes are mostly "Isolated" genes
    with no reactions (ubiquitin ligases).
  - It isn't hub genes (|r| vs number of reactions: −0.02) and it isn't one penalty component (best r 0.40).
  - With GEM-only ranks, the mean penalty of the 398 "Isolated" genes tracks `g` at −0.57. Rank competition
    with genes the LP never uses is part of the mechanism.

These were computed before the QARS1 fix (one gene).

## 14. MetChange vs measured fluxes

Notebook `scripts/utilities/nci60_comp_mc_vs_fluxes.ipynb`. MetChange is a cost, so the prediction is
r(cost, flux) < 0 for every metabolite in release-positive units. The primary statistic is the mean Spearman over
the 14 producible metabolites, with one-sided permutation p over the 11 lines.

| arm | mean r | p |
|---|---|---|
| MetChange, `g` removed | −0.062 | 0.25 |
| MetChange GEM-only, `g` removed | −0.040 | 0.33 |
| MetChange, `g` not removed | +0.022 | 0.65 |
| expression producer average (predicted +) | −0.004 | 0.96 (two-sided) |

- **Other cuts are null too:** the released metabolites alone, fluxes per unit growth, and the 55-pair sign
  concordance (51.7% vs 49.8% null, p 0.30).
- **`g` vs line-level properties (exploratory):**
  - growth −0.65 (p 0.03; GEM-only −0.61, p 0.05);
  - total uptake −0.54;
  - glucose uptake −0.56;
  - expression's mean axis only −0.15 against growth.

## 15. METAFlux: implementation, and why the original package was used

- **`scripts/metaflux/run_metaflux.py` matches the package's math**, checked line by line against
  `calculate_score.R` and `optimization.R`:
  - MRAS: gene / number of reactions, AND = min, OR = sum, per-sample max scaling;
  - QP: ½‖v‖² − 10000·v_biomass, MRAS bounds, medium lower bound −1;
  - the medium is qualitative, only reaction ids are used.

  Its differences are an exact rescaling, exact solvers in place of OSQP at 1e-4, and GPRs of any depth.
- **On the repository's newer Human-GEM, it makes no biomass in any NCI-60 line.**
  - QARS1 (above) blocks protein synthesis. With it fixed, 32/60 lines make biomass with RPMI, 27/60 with the
    paper's cell-line medium and 17/60 with human blood.
  - The rest are blocked by this GEM version's biomass, which needs tissue-specific enzymes: CYP26 retinoid
    hydroxylation (even with retinoate supplied), CYP24A1, the LDL pool, and citrulline → ornithine with the
    paper's medium. An unexpressed enzyme closes its reaction.
  - With the human-blood medium this GEM makes no biomass even ignoring expression.
- **The original R package was therefore used** (KChen-lab/METAFlux, installed in `~/R/metaflux_lib`).
  - It ships its own model (13,082 reactions, HMR ids), medium and solver.
  - Gene coverage is 98.7% with CellMiner and 99.1% with DepMap.
  - Every line makes biomass in both runs: 60/60 and 49/49.
  - The paper's media are in `data/GEMs/gem_mediums/Human2-GEM/metaflux_{hams_medium,human_blood}.json`
    (`build_metaflux_media.py`), mapped to Human-GEM ids for the Python version.

## 16. METAFlux vs measured fluxes, and the paper's statistics

METAFlux predicts the exchange fluxes directly, release-positive, so agreement is a positive r.

**The paper's statistics, reproduced, with the controls that test whether they depend on expression:**

| run | pooled | pooled, lines shuffled | per line, own prediction | per line, other lines' predictions | per line, one average profile |
|---|---|---|---|---|---|
| CellMiner | 0.702 | 0.702 | 0.739 | 0.725 | 0.761 |
| DepMap | 0.705 | 0.690 | 0.709 | 0.723 | 0.752 |

The wrong line's predictions do as well as the right one's, and one average profile does best. Why:
- **Predicted profiles are nearly the same in every line.** Across the 26 exchanges, two lines' predicted
  profiles correlate at a median 0.95.
- **Metabolite identity explains 94% of the variance** of the within-line ranks.
- **Direction (uptake vs release) is right in 85%** of entries, set by the medium.

Expression does move predictions: the main fluxes vary 20–30% between lines, and 11 of 26 metabolites flip
direction somewhere. But per-line and pooled statistics cannot see it.

**The part that depends on expression is not reproducible and does not match the measured differences:**
- **Same exchange, same 11 lines:** CellMiner- and DepMap-based predictions correlate at a median 0.09
  (−0.26 to 0.80).
- **Per metabolite, across lines (the paper's Fig. 2b):** the two expression sources agree at only 0.18.
  - glycine −0.53 → +0.65;
  - ornithine +0.16 → −0.58 (DepMap reproduces the paper);
  - pyruvate +0.55 → −0.06.
- **Pre-registered test:** CellMiner +0.084 (p 0.21, 14 producible) and +0.089 (all but folate); DepMap +0.006
  (p 0.96 two-sided) and −0.056 (all 26).
- **Predicted biomass vs measured growth:** +0.21 (p 0.54).

**The design problem in the paper's validation.** Eleven cell lines in one medium have nearly the same exchange
profile, so any prediction with the right overall shape scores well. The paper's own no-medium control (0.15)
shows the medium, not expression, carries the agreement. Lines with genuinely different exchange profiles, or
one line under perturbations that change its metabolism, would be needed to validate expression-to-flux.

## 17. Consequences and open

- **For the project:** METAFlux has no better evidence than MetChange for detecting metabolic change between
  samples, which is the claim the tool needs. STATUS open item 6 (evaluate a reaction-centric method) is
  answered for NCI-60: no advantage.
- **The S5 test cannot decide either method.** Even the expression-only null is flat. Three things could:
  1. **The original CORE data** (Jain et al. 2012): consumption/release for many more metabolites in all 60
     lines, with MetChange and METAFlux already computed for 60 and 49 of them. This is the only route here
     to a test with power.
  2. **A downstream comparison on the project's own task:** METAFlux vs MetChange vs expression on the drug
     phenotypes and target prediction.
  3. **Optional, a gene-shuffle null for METAFlux:** shuffle genes within each line's profile and rerun. If
     the per-line Spearman stays around 0.7, the paper's statistic is shown to be independent of expression,
     not just insensitive to which line's expression is used. About 3 h of compute.
- **Housekeeping:**
  - rerun both NCI-60 MetChange runs on the QARS1-fixed expression;
  - SOD2 was not matched in the DepMap METAFlux run, a symbol-fallback gap in `run_metaflux_R.R` (one
    reaction).

## 18. Reproducing (Part II)

| result | how |
|---|---|
| §12 mapping | `scripts/utilities/nci60_comp_mc_vs_fluxes.ipynb` (first section); `scripts/mc_phenotype_assoc/NCI60_CORE/parse_NCI60_data.py` (CellMiner, run from the repo root; needs `xlrd`), `parse_NCI60_depmap.py` (DepMap + `Model.csv`) |
| §13 | `scripts/mc_phenotype_assoc/NCI60_CORE/nci60_dimensionality.py`, `nci60_g_gene_penalty.py`; outputs in `results/mc_phenotype_assoc/NCI60_CORE/{dimensionality,dimensionality_gemonly,g_gene_penalty,g_gene_penalty_gemonly}/` (scratch) |
| §14, §16 | `scripts/utilities/nci60_comp_mc_vs_fluxes.ipynb`, cells 9–33 |
| §15 | `scripts/metaflux/run_metaflux_R.R` with `launch_metaflux_R_NCI60_CORE.sh` (CellMiner) and `launch_metaflux_R_NCI60_DepMap.sh`; outputs in `results/mc_phenotype_assoc/NCI60_CORE/metaflux_R{,_depmap}/`; media from `scripts/metaflux/build_metaflux_media.py` |

---

# Part III — The phenotype findings revisited: MMP on `g`-removed labels, and an audit of finding B

## 19. Verdict first

**Finding B survives every check that undid finding A.**
- Random metabolite sets of the same size do not reproduce it: 0 of 1,000 reach the observed +0.291.
- Neither the global axis `g` nor the size of the transcriptional response explains it: +0.27 with both
  partialled out.
- It remains post-hoc in its drug selection (report 10 §11.4) and rests on 5 cell lines, so it needs a fresh
  confirmatory test with the specification fixed in advance. It is now the only result in the project that
  stands.

**MMP on the `g`-removed labels: no membrane-potential-specific shift in glycolysis or TCA.**
- Against inactive drugs, both MMP directions make TCA endpoints, pyruvate and glycolysis endpoints easier to
  produce, the same way. As in §3–§5, that separates inactive drugs from active ones.
- MMP-down vs MMP-up differ only on adenylates and energy currency: harder to produce in MMP-up. That is a
  post-hoc lead.
- The pre-registered glycolysis prediction fails.

## 20. MMP energy sets on the `g`-removed labels

**Inputs and method.**
- Labels: `labels/HEPG2/metchange/rank_gresid/`, from `limma_DE.R --regress_g` with `g` fitted per cell line
  on all samples (report 13 §7). `g_qc.txt`: `g` explains 94.5% of the variance, r(PC1, `g`) −0.99999.
- Association: `mc_phenotype_assoc.py` with contrasts MMP_down vs inactive, MMP_up vs inactive and MMP_down vs
  MMP_up, on three arms (`attene_gresid_3way`, `attene_mc_ref_3way`, `attene_expr_ref_3way`).
- Test: `mmp_energy_stratified.py` on 12 energy sets. Per perturbation:
  `score ~ group + timepoint + log1p(n_sig_expr) + [n_sig_expr > 0]`.
  - Weighted 1/(perturbations per drug), so every drug counts once.
  - Responsiveness comes from the **expression** labels, not from the arm being tested.
  - p-values from permuting group labels between drugs; BH q within each contrast.

**Predictions recorded before the results** (in the session, before the job finished):
- P1, glycolytic shift: glycolysis, glycolysis endpoints and pyruvate easier in MMP-down than in inactive
  **and** than in MMP-up drugs.
- P2, integrated stress response: amino-acid endpoints easier in MMP-down.
- P3: the expression arm goes the same way.

**`g`-removed arm** (adjusted difference in `z`, first group minus second; negative = easier to produce in the
first group):

| set | MMP-down − inactive | MMP-up − inactive | MMP-down − MMP-up |
|---|---|---|---|
| `tca_endpoints` | **−0.53** (q 0.004) | **−0.74** (q 0.002) | n.s. |
| `tca` | **−0.43** (q 0.004) | −0.42 (q 0.016) | n.s. |
| `pyruvate` | **−0.31** (q 0.007) | **−0.46** (q 0.002) | n.s. |
| `glycolysis_endpoints` | −0.23 (q 0.037) | **−0.43** (q 0.003) | n.s. |
| `adenylates` | n.s. | **+0.27** (q 0.002) | **−0.23** (q 0.041) |
| `energy_currency` | +0.07 (q 0.035) | **+0.19** (q 0.002) | −0.11 (q 0.06; `tz_mean` q 0.025) |
| `Δg` (global axis itself) | n.s. | **−0.17** (q 0.004) | n.s. (p 0.06) |

`z`, `median_raw`, `sign_mean` and `tz_mean` agree in direction on every significant row. With `g` removed,
the uncentred statistics are interpretable as absolute moves (§4).

- **P1 fails as specified.** The shift against inactive drugs is equal or larger in MMP-up drugs, and MMP-down
  vs MMP-up shows no difference in glycolysis, pyruvate or TCA. Adjusting for timepoint and expression
  responsiveness does not remove the inactive group's deviation: the composition effect of §5 is not linear in
  those covariates, or the inactive group differs in a way they do not capture.
- **P2 fails:** amino-acid endpoints show no significant contrast.
- **The one direction-specific difference is the ATP-related sets.** Adenylates and energy currency are harder
  to produce in MMP-up than in MMP-down drugs. Many MMP-up compounds inhibit ATP synthase, which hyperpolarises
  the membrane, so the direction is plausible. But the two sets overlap heavily, the effect is small, and
  nothing predicted it, so it is a lead rather than a finding.

**Expression arm** (GPR gene sets):
- MMP-up vs inactive: central-carbon genes up (pyruvate +0.21, glycolysis +0.17, amino acid +0.15, TCA +0.16;
  q ≤ 0.01).
- MMP-down vs inactive: nothing at q < 0.1.
- MMP-down vs MMP-up: TCA, glycolysis and pyruvate genes lower in MMP-down (q 0.018–0.024).

**P3 fails, and the arms disagree on where the MMP directions separate:** expression on central-carbon genes,
MetChange only on adenylates.

**Reference arm** (labels without `g` removed): the uncentred statistics of MMP-down vs MMP-up move by about
+0.3 for every set alike. That is the global axis (§6), not anything set-specific, and it is why §20 relies on
the `g`-removed arm.

## 21. Finding B under the checks that undid finding A

Finding B, frozen in report 10 §11.4:
- **drugs:** the 28 PRISM compounds with an inhibited target in a Human-GEM
  nucleotide/purine/pyrimidine/folate subsystem, excluding `^PDE|^TXNRD|^XDH|^GCK$|^HK1$|^EEF2$`;
- **test:** per cell pair, Spearman across drugs of the between-cell difference in the `dntp_endpoints` (`all`)
  score against the between-cell difference in PRISM AUC;
- **reported:** +0.291, 10/10 pairs, complement −0.05; with expression partialled out +0.302 (report 10 §12).

Finding A fell because its relative statistic was carried by something other than the named pathway: the
reference group, the noise floor and the global axis. The equivalent threats for B are tested in
`prism_b_audit.py`. It rebuilds every drug's score from the per-perturbation values in `set_member_values.npz`,
which makes the random-set and global-axis tests possible, and selects the drugs with `prism_differential.py`'s
own functions.

| test | matched drugs (28), mean r | pairs > 0 | complement (641) |
|---|---|---|---|
| 0. reconstruction (reported +0.291) | **+0.291** | 10/10 | −0.050 |
| 2a. `g` alone as the predictor | −0.031 | 5/10 | +0.006 |
| 2b. `dntp_endpoints` partial on `g` | **+0.278** | 9/10 | −0.051 |
| 3a. log1p(`n_sig`) alone | +0.053 | 6/10 | −0.020 |
| 3b. `dntp_endpoints` partial on log1p(`n_sig`) | **+0.281** | 10/10 | −0.049 |
| 3c. partial on both | **+0.268** | 9/10 | −0.050 |
| 4. `sign_mean` (uncentred) | +0.025 | 5/10 | −0.004 |

- **The reconstruction matches `per_drug_scores.tsv`** to 5×10⁻⁵ and reproduces every per-pair value.
- **1. Random-set null:** 1,000 random sets of 12 metabolites, scored identically on the same 28 drugs.
  - The median mean r is +0.006 (90th percentile +0.130, 99th +0.233); **none reach +0.291**.
  - For matched minus complement, 1 in 1,000 reaches the observed +0.341. Random sets are positive about half
    the time (52.9%), as a null should be.
  - The pool is the 1,138 features stored in the npz (members of any curated set); the npz keeps no others.
    That pool contains other nucleotide sets, which makes the null harder rather than easier.
- **2. The global axis carries none of it.** `g` alone is flat, and partialling it out leaves +0.278. Unlike
  §3–§4, the association is not a by-product of a global shift.
- **3. Transcriptional response size carries none of it.** `n_sig` alone is +0.05, and the partial is +0.281.
- **4. The `sign_mean` null is not evidence against.** On labels with `g` left in, the uncentred sign of almost
  every metabolite follows `g`'s sign, so `sign_mean` cannot resolve a set-specific signal (§6, §20 reference
  arm). The meaningful version is 2b, which holds. A direct absolute test needs `g`-removed limma labels for
  A375, A549, HT29, MCF7 and PC3 (`limma_DE.R --regress_g`).

## 22. What B now is, and what it is not

**It is** a mechanism-matched association that:
- holds against random metabolite sets;
- holds against the global axis and against response size;
- has a well-behaved complement;
- carries information the matching gene set does not (report 10 §12);
- has a coherent mechanism: antimetabolites → nucleotide endpoints → selective sensitivity.

**It is not confirmatory.** Report 10 §11.4 stands:
- the 28-drug set is the product of five successive narrowings, each chosen after seeing the previous result;
- the 10 cell pairs share 5 cell lines and the same drugs, so every p-value is at its floor;
- specificity cannot be tested in this library, which has essentially one metabolic drug class (report 10 §13).

**The decisive next step** is the frozen specification, run once on data the search never touched: other
viability screens (GDSC, CTRP) or more LINCS cell lines with MetChange labels. A replication would be a narrow
but real claim to build on. A failure would leave the project with no evidence that GEM-derived labels reflect
metabolic biology.

## 23. Reproducing (Part III)

| result | how |
|---|---|
| §20 association runs | `scripts/mc_phenotype_assoc/launch_mmp_energy_gresid.sh` (job 6455587): `fit_info_nsig.csv` for `rank_gresid`, then the three arms |
| §20 adjusted contrasts | `scripts/mc_phenotype_assoc/mmp_energy_stratified.py` (job 6458223, launcher `logs/mmp_strat.sh`); outputs `results/mc_phenotype_assoc/HEPG2/mmp_energy/{gresid,mc_ref_3way,expr}_stratified.{tsv,out}` (scratch) |
| §20 labels | `scripts/compute_labels/launch_limma_DE_HEPG2_mc_gresid.sh` (`limma_DE.R --regress_g`) |
| §21 | `scripts/mc_phenotype_assoc/prism_b_audit.py --n-random 1000` (job 6458233, launcher `logs/prism_b_audit.sh`); outputs `results/mc_phenotype_assoc/cross_cell/prism_b_audit.tsv` and `prism_b_audit_random_null.tsv` (scratch) |
