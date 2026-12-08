# Report 14 — MetChange is as reproducible as the expression it comes from; METAFlux is not

Follows report 13 Part II (NCI-60 exchange fluxes), where both methods were null on the per-metabolite flux
test, and METAFlux's expression-dependent predictions changed almost completely between two RNA-seq datasets
of the same lines (median r 0.09). This report asks the same question of MetChange, and of expression itself.
That separates "a method whose predictions don't match fluxes" from "a method whose predictions are mostly
measurement noise".

It is criterion 2 of STATUS open item k, fixed before any penalty variant is tried: **stability across
expression sources**. It needs no flux data, so it is not limited by S5's 11 lines.

## 1. Verdict first

**MetChange keeps all of expression's reproducible information. METAFlux loses almost all of it.**

On the 49 NCI-60 lines with both CellMiner (NCI) and DepMap (Broad CCLE) RNA-seq, the agreement of each
feature between the two sources is:
- **expression of GEM genes** (the reference ceiling): median Spearman 0.51;
- **MetChange with `g` removed:** 0.52 (all-genes ranks) and 0.54 (GEM-only ranks), i.e. the ceiling;
- **METAFlux reaction fluxes:** 0.07, with a third of the reactions anti-correlated.

Consequences:
1. **MetChange's NCI-60 flux null is not a noise problem.** It gives stable, cell-specific predictions that did
   not match the measured fluxes of 11 lines. Either that test had too little power, or what MetChange
   reproducibly measures is not flux. Reproducible is not the same as correct.
2. **METAFlux is a poor choice for perturbation data.** Its output is dominated by noise in the expression
   input, which explains why its per-metabolite validation (the paper's Fig. 2b) reshuffles with the RNA-seq
   source.
3. **Finding B rests on a stable measurement,** which makes its confirmatory test worth running.

## 2. Design

Data: `nci60_expr_ensembl.csv` (CellMiner, 60 lines) and `nci60_depmap_expr_ensembl.csv` (DepMap 26Q3,
49 lines), and from each of them:
- MetChange with ranks over all genes (`metchange/rank`, `rank_depmap`);
- MetChange with GEM-only ranks (`rank_gemonly`, `rank_gemonly_depmap`);
- the original METAFlux R package with the paper's cell-line medium (`metaflux_R`, `metaflux_R_depmap`).

All under `results/mc_phenotype_assoc/NCI60_CORE/` on scratch.

For every feature (gene, metabolite, reaction) finite and non-constant in both sources, the statistic is the
Spearman correlation **across the 49 shared lines** between the CellMiner-based and the DepMap-based values.
- **`g` removed:** each source's metabolites standardised across the 49 lines; that source's own `g` (per-line
  mean) regressed out of every metabolite. Done separately per source, so nothing is shared between them.
- **Subsets:** the 26 S5 exchange features (MetChange `[e]` species, METAFlux exchange reactions), on all 49
  lines and on the 11 flux lines. The latter is directly comparable with report 13 §16's 0.09.

## 3. Results

| comparison | features | median r | IQR | r > 0.5 | r < 0 |
|---|---|---|---|---|---|
| **expression, GEM genes (ceiling)** | 2,795 | **0.51** | 0.37–0.65 | 51% | 3% |
| expression, GEM genes expressed in both | 1,704 | 0.53 | 0.42–0.65 | 58% | 0% |
| MetChange all-genes ranks, raw | 5,707 | 0.41 | 0.37–0.43 | 8% | 0% |
| **MetChange all-genes ranks, `g` removed** | 5,707 | **0.52** | 0.41–0.63 | 55% | 0% |
| MetChange GEM-only ranks, raw | 5,659 | 0.56 | 0.49–0.59 | 73% | 0% |
| **MetChange GEM-only ranks, `g` removed** | 5,659 | **0.54** | 0.43–0.63 | 58% | 0% |
| **METAFlux, all varying reactions** | 12,937 | **0.07** | −0.04–0.18 | 3% | 36% |
| METAFlux, 26 S5 exchange reactions | 26 | 0.25 | 0.14–0.32 | 4% | 12% |

**The 26 exchange features on the 11 flux lines:**

| | median r |
|---|---|
| MetChange all-genes ranks, `g` removed | 0.49 |
| MetChange GEM-only ranks, `g` removed | 0.61 |
| METAFlux (report 13 §16: 0.09) | **0.09** |

**Per-line global quantities:**

| quantity | Spearman across the 49 lines |
|---|---|
| MetChange `g`, all-genes ranks | 0.39 |
| MetChange `g`, GEM-only ranks | 0.56 |
| METAFlux predicted biomass | 0.35 |

## 4. Reading

- **MetChange behaves like a smooth transform of expression.** Its metabolite-level output, once the global
  axis is removed, agrees across sources exactly as well as the genes it is computed from. The LP neither
  destroys the reproducible information nor amplifies the noise.
  - The raw values agree less (0.41) because they are dominated by `g`, and `g` itself is less reproducible
    with all-genes ranks (0.39).
  - With GEM-only ranks, `g` is more reproducible (0.56), consistent with report 13 §13: there `g` no longer
    depends on how non-metabolic genes rank.
- **METAFlux's optimisation is unstable with respect to its input.** It maximises biomass under bounds set by
  the reaction scores. Small changes in those scores move the optimum to different routes, so most reactions'
  fluxes change with the RNA-seq source almost arbitrarily. Only the medium-determined skeleton (exchange
  directions, report 13 §16) and, partly, biomass survive.
- **What it does not show:** that MetChange measures metabolism. Reproducibility across two RNA-seq
  measurements is necessary for a useful metabolic readout, not sufficient. MetChange passes it, and METAFlux
  does not, but the evidence that MetChange's stable signal is *metabolic* still rests on finding B alone.

## 5. Caveats

- **The CellMiner MetChange runs used here predate the QARS1 fix** (report 13 §12; one gene of about 2,800).
  The reruns were launched on aion on 2026-12-08; the comparison will be repeated with
  `launch_nci60_source_agreement.sh` when they finish. The conclusions are not expected to change.
- **Two sources of the same lines are not independent of everything:** same cell line identities, similar
  culture, some shared processing conventions. So 0.5 is an upper reference, not a pure biological ceiling.
  Report 13 §12 found three flux lines whose two RNA-seq profiles match poorly (SR, MDA-MB-231, RPMI-8226).
- **All-genes ranks use a different gene universe in the two sources:** DepMap is protein-coding only. The
  GEM-only comparison is unaffected and gives the same picture.

## 6. Consequences

- **STATUS open item k (penalty variants):** criterion 2 now has a reference. Current MetChange already sits
  at the expression ceiling, so a penalty variant has little room to improve reproducibility (averaging over
  more genes could push it slightly above the gene-level value, no more). The variants could mainly change
  *what* is reproducibly measured, so item k is deprioritised.
- **STATUS open item 6 (reaction-centric methods):** METAFlux is not a viable replacement for perturbation
  labels.
- **Next:** confirm finding B on independent data (Tahoe-100M and GDSC, STATUS item i), and check the second,
  mechanistically independent readouts listed in STATUS.

## 7. Reproducing

| result | how |
|---|---|
| §3 | `scripts/mc_phenotype_assoc/NCI60_CORE/nci60_source_agreement.py`, launcher `launch_nci60_source_agreement.sh` (job 6497453; log `nci60_source_agreement_6497453.out` next to the launcher); outputs `results/mc_phenotype_assoc/NCI60_CORE/source_agreement/source_agreement{,_global,_per_feature}.tsv` (scratch) |
| inputs | MetChange: `launch_metchange_bigjob_NCI60_CORE{,_rankGemOnly}.sh` (CellMiner), `launch_metchange_bigjob_NCI60_DepMap.sh` (DepMap; `gem_only=true` for the second ranking). METAFlux: `scripts/metaflux/launch_metaflux_R_NCI60_{CORE,DepMap}.sh`. Expression: `scripts/mc_phenotype_assoc/NCI60_CORE/parse_NCI60_{data,depmap}.py` |
