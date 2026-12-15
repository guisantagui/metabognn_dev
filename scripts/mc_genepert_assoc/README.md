# mc_genepert_assoc: MetChange vs genetic perturbations (CRISPR / shRNA)

This folder holds the genetic positive control of STATUS item l: does a CRISPR
knockout or shRNA knockdown of a metabolic enzyme E read, in MetChange, as a
specific change in the metabolites E's reactions produce? And does MetChange do
better than a baseline without the LP (the producer average)?

The specification was fixed on 2026-12-14, before any test was run. It is in
STATUS item l: primary stratum (CRISPR non-landmark targets), replication cohort
(shRNA non-landmark targets), target sets, statistic, null, decision rules and
secondary analyses. **Record any deviation from it there, with the reason.**

Results go to `/scratch/users/gsantamaria/test_large_files/metabognn_dev/results/`
(called `<scratch>` below). Run every launcher from this folder; logs go to `./logs/`.
Every script takes `--help` and writes a `README.txt` (command, parameters, date)
next to its outputs.

## Steps to reproduce

### 0. Upstream inputs (other folders)

The analysis needs these, for `crispr` and `shrna`. See `scripts/README.md` and the
READMEs of each folder for how they are made:

| input | made by | where |
|---|---|---|
| target selection per set: `cells.tsv`, `target_mapping.tsv` | `scripts/parse_lincs_data/launch_get_lincs_pertset.sh` | `data/LINCS/selection/<set>/` |
| per-well matrices and rank gene penalties | same, then `scripts/metchange/launch_metchange_bigjob_generic.sh` | `<scratch>/data/perturbation/lincs/cell_matrices/<set>/<CELL>/` (`expr_ensembl_rank.csv`) |
| MetChange per well, concatenated | `scripts/metchange/metchange_list_launcher.sh`, `mc_res_concat_list_launcher.sh` | `<scratch>/results/metChange/<set>/<CELL>/rank_concat/` |
| expression labels | `bash launch_limma_celllist.sh <set> expr` (in `scripts/compute_labels/`) | `<scratch>/results/labels/<set>/<CELL>/expr_qcpass/` |
| MetChange labels, `g` removed (primary) | `bash launch_limma_celllist.sh <set> mc regress_g` | `.../metchange/rank_gresid_qcpass/` |
| MetChange labels, raw (secondary) | `bash launch_limma_celllist.sh <set> mc` | `.../metchange/rank_qcpass/` |

### 1. Knockdown efficacy (check of the landmark exclusion)

```bash
sbatch launch_target_efficacy.sh
```
Does each knockdown lower its own target's transcript, by L1000 feature space?
Expression labels only. Output: `<scratch>/results/mc_genepert_assoc/target_efficacy/`.
Step 4 also uses `per_target.tsv` (its `sig_down` column) for the efficacy analyses.

### 2. Target metabolite sets

```bash
sbatch launch_build_target_sets.sh
```
Hop-0 and hop-1–2 sets of every GEM gene, with and without transport reactions,
mapped to the MetChange label rows. Output: `<scratch>/results/mc_genepert_assoc/target_sets/`.

### 3. No-LP baseline (producer average)

```bash
sbatch launch_build_producer_average.sh            # existing outputs are skipped; --overwrite to redo
cd ../compute_labels
bash launch_limma_celllist.sh crispr prodavg regress_g
bash launch_limma_celllist.sh shrna prodavg regress_g
cd ../mc_genepert_assoc
```
Per well, the mean of the producer genes' rank penalties (the penalties MetChange
starts from) for each metabolite row, then the same limma pipeline as MetChange.
Outputs: `<scratch>/results/producer_average/<set>/<CELL>/rank_concat/` and
`<scratch>/results/labels/<set>/<CELL>/prodavg/rank_gresid_qcpass/`. The limma
jobs ask for 128 cores / 200 GB, so they need aion.

### 4. Permutation tests

```bash
sbatch launch_positive_control_test.sh
```
Runs every analysis of the specification. Without step 3 it runs everything
except the comparator and says so in the log; rerun once the baseline labels
exist. Permutations are seeded, so a rerun gives the same numbers.
Output: `<scratch>/results/mc_genepert_assoc/positive_control/`.

Start with `tests.tsv`:
- `role`: `primary` (4 tests: signed / unsigned × hop 0 / hop 1–2, CRISPR
  non-landmark), `replication` (the same on shRNA non-landmark),
  `replication_sensitivity`, `comparator`, `comparator_replication`, `secondary`;
- `D` (pooled statistic), `null_mean`, `null_sd`, `z_vs_null`, `p` (one-sided,
  permutation);
- `p_holm` (primaries only), `tested`, `alpha`, `passed`: the decision rules
  of the specification. Replication and comparator are marked `tested` only for
  the primary tests that pass.

Then the other outputs:
- `per_line.tsv`: one row per line; check `n_knockouts` and `n_dropped_no_set_or_small`;
- `per_knockout.tsv`: own-set ranks, primary and replication only;
- `sig_share.tsv`;
- `line_info.tsv`: NA columns and clipped p values;
- `null_primary.png`.

Interpretation tables (signed × unsigned, hop 0 × hop 1–2) are in the
specification.

### 5. Power of the primary test (planted signal)

```bash
sbatch launch_power_check.sh
```
Adds a known shift delta (z units) to the knockouts' own sets in the real CRISPR
primary matrices and reruns the primary statistic. Two scenarios: same sign, or a
random sign per knockout. A fraction 1.0 / 0.25 / 0.1 of the knockouts is affected,
20 replicates each, 1,000 permutations. Power = share with p < 0.0125. This gives
the effect size a null primary rules out. Added 2026-12-14, after the smoke test
had shown the primaries; it changes no decision rule. About 30 min on 8 cores.
Output: `<scratch>/results/mc_genepert_assoc/power_check/` (`power.tsv`,
`replicates.tsv`, `scale.tsv`, `power.png`).

## Scripts

| script | launcher | what it does |
|---|---|---|
| `target_efficacy.py` | `launch_target_efficacy.sh` | step 1 |
| `build_target_sets.py` | `launch_build_target_sets.sh` | step 2 |
| `build_producer_average.py` | `launch_build_producer_average.sh` | step 3 (matrix; limma via `scripts/compute_labels/`) |
| `positive_control_test.py` | `launch_positive_control_test.sh` | step 4 |
| `power_check.py` | `launch_power_check.sh` | step 5 |

## Implementation choices not spelled out in the specification

These were fixed in `positive_control_test.py` before the full run:
- **Rows:** Z uses the usable label rows (`target_sets/universe.tsv`, excluded
  names removed: 4,712 of 5,707). For the comparator, both arms use the rows
  present in both.
- **One row per gene:** the columns of one gene (several timepoints in some
  shRNA lines, e.g. 399 genes in MCF7) are averaged into one knockout row.
  Columns whose target isn't a mapped GEM gene stay as their own rows. They
  help estimate the metabolite means but never get a set.
- **Double-centring:** over all knockout rows of the line, not only the
  stratum. The metabolite means come from the whole line, and the
  permutations are within the stratum.
- **Minimum knockouts:** lines with fewer than 10 stratum knockouts are left out
  (`--min_knockouts`).
- **Seeds:** permutations are seeded per (analysis family, set, line), so the
  two comparator arms are permuted identically.
- **Efficacy analyses:** a gene counts as "own target significantly down" if
  any of its columns has `sig_down` in `target_efficacy/per_target.tsv`.

## Results so far

### target_efficacy.py (2026-12-14)

Where the target's own log2FC falls among its log2FC under the line's other
knockdowns (`pct`, 0.5 = no effect):
- CRISPR landmark targets drop weakly but specifically: median `pct` 0.37,
  log2FC −0.033.
- CRISPR non-landmark targets don't move at all (`pct` 0.50).
- shRNA landmark targets drop modestly (`pct` 0.41, log2FC −0.055).
- shRNA non-landmark targets barely move.

This supports the landmark exclusion and the shRNA replication cohort.
Details are in STATUS item l.

### build_target_sets.py (2026-12-14)

**Universe:** the 5,707 label rows are identical in all 21 lines. 995 of them
carry an excluded name, leaving 4,712 usable rows (2,327 names).

**CRISPR non-landmark targets with GEM reactions:** 1,024.

| set | median size | IQR | max | below 2 |
|---|---|---|---|---|
| hop 0 | 6 rows | 2–15 | | 247 |
| hop 1–2 | 114 rows | 0–592 | 1,973 | 296 |

Names that act as near-currency without being on the exclusion lists (for
example FMNH2 in DHODH's hop 0) widen hop 1–2. They are kept as specified.

### build_producer_average.py (2026-12-14)

CRISPR A375: 4,513 of 5,707 rows scored, with a median of 3 producer genes. The
remaining 1,194 rows are produced only by reactions without a GPR.

### power_check.py (2026-12-15)

Smallest planted shift (z units; the SD of Z is about 1) detected with power 1
at p < 0.0125:

| scenario, share of knockouts affected | hop 0 signed | hop 0 unsigned | hop 1–2 signed | hop 1–2 unsigned |
|---|---|---|---|---|
| same sign, 100% | 0.03 | 0.15 | 0.01 | 0.15 |
| same sign, 25% | 0.15 | 0.3 (power 0.75) | 0.05 | 0.3 |
| same sign, 10% | 0.3 | > 0.3 | 0.1 | > 0.3 |
| random sign, 100% | — | 0.15 | — | 0.15 |
| random sign, 25% | — | 0.3 (power 0.8) | — | 0.3 |

What this means:
- The signed test detects a consistent shift of a few hundredths of an SD.
- The unsigned test needs about 5 times more.
- Effects confined to about 10% of knockouts, or of random sign below about
  0.15 SD, could be missed.

Caveat: the planted shift is uniform over S_E; real effects would vary across
the set.


### positive_control_test.py (full run 2026-12-15)

**Primaries:** all four null (CRISPR non-landmark, 10 lines, Holm p ≥ 0.44).

**Replication:** not tested, since no primary passed. Descriptively, shRNA
non-landmark hop 0 signed gives p 0.053.

**Comparator:** the producer-average baseline is also null, and MetChange does
not beat it.

**Diagnostic secondary:** CRISPR landmark targets, hop 0 signed, give z 3.5
(p 0.0006), positive in 9 of 10 lines. These are the targets whose measured
transcript drops slightly, and MetChange carries that change to their products.
It is uncorrected, one of about 100 secondaries, and shRNA landmark targets are
weaker (p 0.15).

Full numbers and the reading are in STATUS item l.
