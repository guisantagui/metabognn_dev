# Report 15 — The genetic positive control: single-enzyme knockouts leave no specific MetChange footprint in L1000

This is the test that reports 05 §9.1, 07, 08 §7 and 09 §6 called "the one real test of the labels" and
that had never been run: LINCS CRISPR knockouts and shRNA knockdowns of Human-GEM enzymes (STATUS item l).
A knockdown has no chemotype, no mechanism class and no dose, so the confounders of reports 07–10 do not
apply.

The specification was fixed in STATUS on 2026-12-14, before any MetChange test was computed. The full run
is from 2026-12-15, with no deviation. Code: `scripts/mc_genepert_assoc/`. Results:
`results/mc_genepert_assoc/` on scratch.

## 1. Verdict first

**All four pre-registered primary tests are null.** In the L1000 profiles, a CRISPR knockout of a metabolic
enzyme does not read as a specific change in the metabolites that enzyme's reactions produce, nor in the
metabolites one or two reactions downstream.

| primary test (CRISPR, non-landmark targets, 10 lines) | knockouts | D | z vs null | p | Holm p |
|---|---|---|---|---|---|
| hop 0, signed | 7,440 | −0.003 | −0.53 | 0.71 | 0.85 |
| hop 0, unsigned | 7,440 | +0.002 | +0.36 | 0.35 | 0.85 |
| hop 1–2, signed | 6,973 | +0.007 | +1.26 | 0.11 | 0.44 |
| hop 1–2, unsigned | 6,973 | +0.001 | +0.56 | 0.28 | 0.85 |

Three things qualify that null:
1. **The no-LP baseline is null too.** The producer average (the same gene penalties, averaged over each
   metabolite's producer genes, same limma) shows nothing either, and MetChange does not beat it (§4.3). So
   the test does not separate MetChange from plain expression. The limit is in the data.
2. **The data barely register the perturbation.** A non-landmark target's own transcript does not move at
   all, in CRISPR or in shRNA (§3). Only about 1% of knockout × metabolite cells are significant (§4.5).
3. **Where the transcript does move, MetChange carries it to the products.** For CRISPR landmark targets
   (71 genes), hop 0 signed D is +0.097, p 0.0006, positive in 9 of 10 lines (§4.4). This is a secondary
   analysis and partly self-confirming. It shows the pipeline works mechanically, not that it captures a
   metabolic response.

**So the test neither validates MetChange nor counts against it specifically.** What it does show is that
LINCS genetic perturbations cannot serve as the positive control. The project still has no positive control,
and finding B is still the only standing evidence.

## 2. Design, in brief

The full specification is in STATUS item l. The essentials:

- **Data:** CRISPR, 10 lines (U251MG, AGS, PC3, A549, YAPC, BICR6, HT29, A375, ES2, MCF7), 820–1,188
  knockouts per line. shRNA, 11 lines, 245–1,003 knockdown genes per line. QC-passing wells, vector controls.
- **Labels:** MetChange `rank_gresid_qcpass` (`g` removed). Per knockout and metabolite,
  z = sign(log2FC) · Φ⁻¹(1 − p/2). Higher means harder to produce. No p-value needed clipping.
- **Target sets:** hop 0 is the products of the reactions whose GPR contains the enzyme E. Hop 1–2 is what
  those products are turned into within two reactions. The FNN network's exclusions apply, with ATP, NAD+
  and NADPH kept as terminal products. Sets of fewer than 2 label rows are dropped.
- **Statistic:** per line, the knockout × metabolite matrix is double-centred, and D is the mean of the
  centred values over each knockout's own set, averaged over knockouts and then over lines. Signed D tests
  "E's products become harder to produce". Unsigned D (on |z|) tests specificity in either direction.
- **Null:** the assignment of sets to knockouts is permuted within each line, 10,000 times.
- **Primary stratum:** CRISPR knockouts whose target is not an L1000 landmark gene. There MetChange cannot
  read the knockout through the target's own measured transcript, so a positive result would have to come
  from the cell's downstream response.
- **Replication cohort:** shRNA non-landmark targets, to be tested only for the primaries that pass.
- **Comparator:** the same test on the producer average, and the paired difference.

**Sizes actually tested.**

| stratum | target genes | with a hop-0 set ≥ 2 | with a hop-1–2 set ≥ 2 |
|---|---|---|---|
| CRISPR non-landmark | 1,024 | 777 | 728 |
| CRISPR landmark | 90 | 71 | 72 |
| shRNA non-landmark | 738 | 563 | 518 |
| shRNA landmark | 193 | 132 | 135 |

- Of the 5,707 label rows, 4,712 are usable after the exclusions.
- Among tested knockouts, the median hop-0 set has 9 rows. The median hop-1–2 set has about 350 rows
  (7% of the usable rows).
- "Knockouts" in the tables counts gene × line, so 7,440 is about 775 genes in 10 lines.

## 3. Does the knockdown lower its own target's transcript?

Checked on the expression labels before any MetChange test (`target_efficacy.py`). `pct` is where the
target's own log2FC falls among its log2FC under the line's other knockdowns; 0.5 means no effect.

| set | L1000 feature space of the target | n | median own log2FC | median `pct` | significantly down |
|---|---|---|---|---|---|
| CRISPR | landmark | 968 | −0.033 | 0.37 | 3.2% |
| CRISPR | best inferred | 7,474 | 0.000 | 0.50 | 0.7% |
| CRISPR | inferred | 1,371 | 0.000 | 0.50 | 0.2% |
| CRISPR | not in L1000 | 1,406 | 0.000 | 0.50 | 0.1% |
| shRNA | landmark | 2,716 | −0.055 | 0.41 | 5.7% |
| shRNA | best inferred | 5,513 | −0.013 | 0.49 | 2.2% |
| shRNA | inferred | 331 | 0.000 | 0.54 | 2.1% |
| shRNA | not in L1000 | 369 | −0.001 | 0.52 | 1.4% |

- **Landmark targets drop specifically but weakly:** Wilcoxon p 2e-24 (CRISPR) and 6e-27 (shRNA), and lower
  than every non-landmark space (p ≤ 5e-12 in CRISPR, ≤ 0.002 in shRNA). The landmark exclusion stands.
- **Non-landmark targets do not move, even under shRNA.** shRNA degrades the mRNA, so the transcript is
  certainly lower in the cells. The inferred values do not show it (best inferred: p 0.11). **The inferred
  part of the profile does not follow a single-gene perturbation.** This was the "information ceiling" worry
  of STATUS §1, and here it is measured.
- **Even measured targets drop little:** a median log2FC of −0.055 for shRNA landmark targets, after pooling
  hairpins, with 5.7% individually significant.

## 4. Results

### 4.1 Primaries

See the table in §1. Per line, signed D is positive in 4 of 10 lines at hop 0 and 5 of 10 at hop 1–2.

The descriptive ranks agree. A knockout's own set sits at the median of its row (median percentile 0.49 to
0.51) and 5.1–5.2% of knockouts have their own set in the top 5%, which is the chance rate.

Two lines stand out, both post hoc among 40 per-line tests:
- ES2, signed: hop 0 D +0.062 (p 0.022), hop 1–2 D +0.056 (p 0.001).
- MCF7, unsigned: hop 0 D +0.066 (p 0.001), hop 1–2 D +0.027 (p 0.004).

The smallest of the 40 p-values is 0.001, so 0.04 after Bonferroni. They are leads at most.

### 4.2 What the null rules out

A shift was planted on each knockout's own set in the real CRISPR primary matrices (`power_check.py`, 20
replicates, power = share with p < 0.0125). The SD of z per line is 0.92–1.31. The table gives the smallest
planted shift, in z units, detected in every replicate.

| scenario, share of knockouts affected | hop 0 signed | hop 0 unsigned | hop 1–2 signed | hop 1–2 unsigned |
|---|---|---|---|---|
| same sign, 100% | 0.03 | 0.15 | 0.01 | 0.15 |
| same sign, 25% | 0.15 | 0.3 (75% of replicates) | 0.05 | 0.3 |
| same sign, 10% | 0.3 | above 0.3 | 0.1 | above 0.3 |
| random sign, 100% | — | 0.15 | — | 0.15 |
| random sign, 25% | — | 0.3 (80% of replicates) | — | 0.3 |
| random sign, 10% | — | above 0.3 | — | above 0.3 |

- **Ruled out:** a consistent knockout-specific shift above a few hundredths of an SD.
- **Not ruled out:** effects confined to about 10% of knockouts, or effects of random sign below about
  0.15 SD.
- The plant is uniform over the set. Real effects would be uneven, so these are best cases.

### 4.3 Comparator: does the LP add anything?

No primary passed, so by the specification this is descriptive. Rows present in both arms.

| CRISPR non-landmark | MetChange D (p) | producer average D (p) | difference (p) |
|---|---|---|---|
| hop 0, signed | −0.007 (0.80) | +0.011 (0.12) | −0.018 (0.93) |
| hop 0, unsigned | +0.003 (0.31) | +0.005 (0.16) | −0.002 (0.60) |
| hop 1–2, signed | +0.007 (0.14) | +0.008 (0.025) | −0.001 (0.57) |
| hop 1–2, unsigned | +0.002 (0.27) | +0.001 (0.47) | +0.001 (0.33) |

Both arms are null and the difference is null. Nominally the baseline is slightly ahead on the signed
statistic.

### 4.4 Landmark targets: the pipeline carries a measured transcript drop

| stratum | hop | statistic | knockouts | D | null mean | z | p |
|---|---|---|---|---|---|---|---|
| CRISPR landmark | 0 | signed | 708 | +0.097 | −0.019 | 3.5 | 0.0006 |
| CRISPR landmark | 0 | unsigned | 708 | +0.033 | 0.000 | 1.8 | 0.034 |
| CRISPR landmark | 1–2 | signed | 718 | +0.036 | +0.002 | 1.8 | 0.037 |
| CRISPR landmark, own target not significantly down | 0 | signed | 682 | +0.071 | −0.020 | 2.8 | 0.004 |
| shRNA landmark | 0 | signed | 1,380 | +0.086 | +0.059 | 1.0 | 0.15 |
| shRNA landmark | 1–2 | signed | 1,418 | −0.018 | +0.013 | −2.0 | 0.97 |
| shRNA landmark, own target significantly down (4 lines) | 0 | signed | 78 | +0.43 | +0.27 | 1.2 | 0.12 |

- **CRISPR landmark, hop 0, signed** is positive in 9 of 10 lines (A549 +0.32, A375 +0.21, HT29 +0.14,
  BICR6 +0.12; ES2 is the negative one).
- **How to read it.** These are the targets whose measured transcript drops slightly (§3). Their penalty
  rises, and the LP passes that to their products. It is the expected mechanical route, and it is the route
  the primary stratum was designed to exclude.
- **Caveats.**
  - It is one of about 70 secondary tests, uncorrected. Bonferroni over those needs about 0.0007, which it
    just meets.
  - The 708 knockouts are the same 71 genes in 10 lines.
  - shRNA landmark targets, whose transcript drops more, are weaker and not significant. Their null mean is
    well above zero (+0.059): in shRNA, the products of any landmark enzyme score higher under any landmark
    knockdown. That is a group effect, not a specific one, and the permutation removes it.
  - At hop 1–2 the shRNA landmark stratum goes the opposite way (z −2.0; −3.2 once knockdowns with a
    significantly lower target are dropped). The test is one-sided, so this is only noted.
- **Not computed:** the producer-average comparator for the landmark strata. At hop 0 it should match
  MetChange by construction, because E is among the producers. Hop 1–2 is where the two can differ.

### 4.5 Replication cohort and other secondaries

- **shRNA non-landmark (not tested, as no primary passed):**
  - hop 0 signed D +0.017 (p 0.053), positive in 5 of 11 lines, carried by HEPG2 (+0.11, p 0.005) and VCAP
    (+0.06, p 0.046);
  - hop 0 unsigned p 0.31; hop 1–2 p 0.19 (signed) and 0.61 (unsigned);
  - dropping knockdowns whose own target is significantly down changes nothing (hop 0 signed p 0.068).
- **shRNA comparator:** MetChange minus producer average is positive throughout (D +0.019 to +0.028,
  p 0.05–0.34). On rows present in both arms MetChange alone reaches p 0.032 at hop 0 signed, while the
  baseline is flat. Suggestive, not tested.
- **Raw labels (`g` left in), CRISPR non-landmark:** hop 0 signed p 0.12; hop 1–2 signed p 0.033.
- **Hop 1 and hop 2 separately:** hop 1 signed p 0.046; hop 2 signed p 0.27; unsigned null in both.
- **Transport reactions excluded:** null (hop 0 signed p 0.89, hop 1–2 signed p 0.15).
- **Significant-call counts:** null or weak (CRISPR hop 1–2 signed p 0.037, the rest p ≥ 0.07). The share of
  significant cells is low everywhere: 0.1–1.5% of knockout × metabolite cells in most CRISPR lines (A549
  about 5%) and 1–8% in shRNA. It is no higher inside a knockout's own set than outside.

**A pattern, noted only:** the signed statistic at hop 1–2 comes out nominally positive in several
correlated versions (primary p 0.11, raw labels 0.033, hop 1 alone 0.046, significant calls 0.037, the
producer average 0.025). None survives correction. If there is a real effect behind it, it is at the edge of
what this test resolves (about 0.01 SD), and expression alone shows it equally.

## 5. Reading

- **The LINCS genetic perturbations of enzymes are a weak stimulus in this data.** The target's own
  transcript is invisible unless it is a landmark, weakly visible if it is, and the downstream response is
  small: about 1% of cells are significant.
- **MetChange is a transform of expression** (report 14). If the expression profile does not carry the
  perturbation, no transform of it can. The null baseline says that is the case here.
- **The pre-registered reading applies:** "MetChange does not see enzyme knockouts in this stratum". The
  compensatory and mixed-direction readings would need the unsigned test to pass, and it does not.
- **What it does not show:** that MetChange fails where a response exists. The landmark result says that
  when the transcript moves, the products move as designed.
- **What it adds to the project's balance:** a third null against a ground truth, after Schuhknecht
  metabolomics (report 05) and NCI-60 fluxes (report 13). Each has a data-side explanation. Together they
  leave the question "does the LP add anything over expression" answered only by finding B, and there only
  against a flat subsystem gene set.

## 6. Caveats

- **L1000 and the CycleGAN profiles.** About 978 genes are measured and the rest inferred. §3 shows that
  inference does not follow single-gene perturbations. The result is about this data, not about genetic
  perturbations in general.
- **About 6 wells per CRISPR target,** and one timepoint per line.
- **CRISPR knockouts leave the transcript,** so the primary stratum tests only the cell's downstream
  transcriptional response to losing the protein. For many enzymes there may be none within the assay time.
- **Hop 1–2 sets are large** (median about 350 rows), which dilutes D. That costs power but does not bias
  the test.
- **Five lines are shared between CRISPR and shRNA** (PC3, A549, HT29, A375, MCF7).
- **The smoke test** (200 permutations, 2026-12-14) showed the four primary statistics before the full run.
  Nothing in the specification or the code's choices changed afterwards. The power check was added after it
  and changes no decision rule.

## 7. Directions (proposals, not decisions)

**Stop here on LINCS.** More variants of this test (other hop ranges, responsive knockouts only, single
lines) would be forking paths on a stimulus the data barely register. The ES2 and MCF7 leads and the hop 1–2
pattern are recorded in §4 and should stay there unless independent data points the same way.

In order of value for the effort:

1. **Run the producer-average baseline on finding B (PRISM).** Report 11 §8.7 proposed it and it was never
   done. B's "104% retention" was measured against a flat subsystem gene set, which is a far easier
   comparator. The builder and the limma route now exist (`build_producer_average.py`,
   `launch_limma_celllist.sh <set> prodavg regress_g`), so this is five label runs and one rescoring. Fix the
   reading in advance: if the producer average reproduces B, then B is evidence for the GEM's gene-to-
   metabolite mapping but not for the LP. That would change what the Tahoe confirmation is able to show, so
   it should come before it.
2. **Confirm B on Tahoe-100M (item i),** with the producer average as a pre-declared second arm. Still the
   decisive item; nothing here changes it. The LINCS–Tahoe agreement on the shared A549 and HT29 pairs comes
   with it and decides whether LINCS labels stay usable at all.
3. **Move the on-target inhibitor test (item m) to Tahoe and reuse this code.** 67 Tahoe drugs hit a
   Human-GEM enzyme, in 50 lines at 3 doses, with fully measured expression. The design carries over
   unchanged: drug × metabolite matrix, target-proximal sets, double-centring, set-label permutation, the
   producer-average comparator. A drug is a much stronger stimulus than a single knockout, and three doses
   give a dose gradient that Attene-Ramos could not (report 08 §5). Count the usable drugs per enzyme class
   before specifying it.
4. **A genetic positive control on fully measured profiles (Perturb-seq),** as STATUS already lists. The
   candidate is the genome-scale CRISPRi Perturb-seq of Replogle et al. 2022 (K562, plus essential-gene
   sets in K562 and RPE1). Two points for the design:
   - CRISPRi lowers the transcript, and the transcript is measured. So hop 0 becomes a sanity check for
     every target, and the informative primary is **hop 1–2, MetChange minus producer average**. That is the
     one place where the LP can show something that averaging E's neighbours cannot.
   - Check usable n first. Most single-gene knockdowns have little transcriptional phenotype there as well.
     Count the GEM enzymes with enough cells and a detectable response before writing the specification.
5. **Cheap and exploratory, on data in hand:** the producer-average comparator on the CRISPR landmark
   stratum at hop 1–2 (§4.4). It asks the question of item 4 on 72 genes. Low power, and the stratum was
   chosen after seeing its result, so it can only suggest.

**One decision to take before the next results arrive:** what ends the validation phase. A possible rule:
if the producer average matches MetChange on B (item 1) and again on Tahoe (items 2–3), the LP is dropped
and the tool goes forward on producer-average or expression features with the GEM as the network prior. If
B fails on Tahoe in both arms, the metabolic-label premise is reported as a negative result. Writing the
rule down now keeps item 1's outcome from deciding it.

## 8. Reproducing

| result | how |
|---|---|
| §3 | `target_efficacy.py`, `sbatch launch_target_efficacy.sh`; outputs `target_efficacy/` (`summary_by_space.tsv`, `tests.tsv`, `per_target.tsv`) |
| §2 sizes | `build_target_sets.py`, `sbatch launch_build_target_sets.sh`; outputs `target_sets/` (`gene_summary.tsv`, `sets_long.tsv`, `universe.tsv`) |
| §4.3 inputs | `build_producer_average.py`, `sbatch launch_build_producer_average.sh`, then `launch_limma_celllist.sh <crispr\|shrna> prodavg regress_g` in `scripts/compute_labels/` |
| §1, §4.1, §4.3–4.5 | `positive_control_test.py`, `sbatch launch_positive_control_test.sh` (10,000 permutations, seed 20261214); outputs `positive_control/` (`tests.tsv`, `per_line.tsv`, `per_knockout.tsv`, `sig_share.tsv`, `line_info.tsv`, `null_primary.png`) |
| §4.2 | `power_check.py`, `sbatch launch_power_check.sh` (1,000 permutations); outputs `power_check/` (`power.tsv`, `replicates.tsv`, `scale.tsv`, `power.png`) |

All scripts are in `scripts/mc_genepert_assoc/` (README there), with logs in its `logs/`. All outputs are
under `results/mc_genepert_assoc/` on scratch. Upstream label runs are listed in that README, step 0.
