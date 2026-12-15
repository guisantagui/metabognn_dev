# Instructions for launching training scripts

All commands are run from this folder, on the cluster login node. Each run writes to
`/scratch/users/gsantamaria/test_large_files/metabognn_dev/results/predict_targets/A549/<out_dir>`
(`${project_dir_scratch}` in the launchers; runs before 2026-11-15 wrote to
`/home/users/gsantamaria/projects/metabognn_dev/results/predict_targets/A549/`). Pull the repository on the
cluster before submitting, so that the jobs (and the comparison jobs) use the current scripts.

## Training scripts with shuffle controls

`submit_with_shuffle_control.sh` submits, for each variant, a training run on the real signatures
(`launch_predict_targets_A549_<variant>.sh`) and its control with the signatures shuffled among perturbations
(`launch_predict_targets_A549_<variant>_shuff.sh`, `--shuffle-signatures`) in parallel. It then submits a
`compare_runs.py` job (`launch_compare_runs.sh`) that starts when both have ended. The comparison starts even if one of
the runs failed, and then compares the folds finished in both. It is written to
`<real out_dir>/compare_real_vs_shuffled/` and `compare_runs_<jobid>.out`.

The model learns a target prior per protein, so a run must be compared with its shuffled control, not with chance.

```bash
bash submit_with_shuffle_control.sh tf                                # real + shuffled + comparison (TF data)
bash submit_with_shuffle_control.sh mc_noGlobals mc_matched_auprc     # several variants in one call
bash submit_with_shuffle_control.sh all                               # tf, expr and mc
bash submit_with_shuffle_control.sh expr --real-job <id>              # shuffled + comparison only: the real run is
                                                                      # already queued/running as <id> (0: finished)
```

Every variant name is checked before anything is submitted, so a typo submits nothing. Use `--real-job` when the
real run is already queued, running or finished: resubmitting its launcher would overwrite its out_dir. The script needs
bash ≥ 4 (`declare -A`), which the cluster has and macOS does not.

### Metabolic coverage check

`check_metabolic_coverage.py` measures, per perturbation, how much metabolic change it has, and splits each run's
leak-free `spec_prob_timedose_heldout` and its shuffled control's by it (drugs as units, paired gap, Wilcoxon). It
reuses `compare_runs.py`'s own spec code. Coverage variables: from the expression labels, DE genes (q < 0.05) overall
(`n_de`), among the Human-GEM genes (`n_de_gem`) and their share (`frac_gem`); from MetChange's own labels, significant
features (`n_sig_mc`) and how many of the top-100 features the model reads are significant (`n_sig_topn`). Run it
with the labels the runs used (on the cluster; the laptop copies are an old partial set):

```
python check_metabolic_coverage.py \
    --qvals <scratch>/results/labels/A549/expr/qvals.csv \
    --gem-genes <project>/data/GEMs/Human-GEM/model/genes.tsv \
    --mc-qvals <project>/results/labels/A549/metchange/rank/qvals.csv \
    --mc-log2fc <project>/results/labels/A549/metchange/rank/log2FC.csv \
    --mc-nodes <project>/data/networks/combined/nodes.tsv \
    --run mc=<results>/metchange_rank_noGlobals_lr1e-3_min15 --run expr=<results>/expr_noGlobals_lr1e-3_min15
```

For A549 with the `_min15` runs of both seeds: `sbatch launch_check_metabolic_coverage_A549.sh [runs_dir] [out_dir]`
(defaults: home results dir, `<runs_dir>/metabolic_coverage_full`; runs without a `_shuff` pair are skipped).

`--coverage <dir>/coverage.tsv` reuses the counts of an earlier run instead of reading the labels (e.g. to split a
retrained run; runs locally). `n_sig_topn` is binned 0 / 1–99 / 100 (it is all-or-nothing); other variables by quantile.

### Schuhknecht benchmark (`benchmark_schuhknecht.py`)

Queries the fold models of a cross-validated MetChange run with the measured intracellular metabolome change of
each drug (Schuhknecht et al., 10 µM, 48 h; inputs in `data/validation/schuhknecht/`): ions → intracellular GEM
nodes (±1/n over the compartment copies, `e` excluded; by default only nodes that were MetChange training sources,
`--restrict-nodes all` for every one; ambiguous ions dropped, `--ambiguous spread` to keep them), selection and
`--signature-scale` as the run. A drug held out in fold i is queried with fold i's model, a never-trained drug with
the mean of the folds. Metrics (percentiles, 0 = best): `spec` (own query vs the other queries on the drug's
targets), `rankc` (drug among candidates after standardising each candidate over queries), `rank` (raw, among
untrained candidates); permutation null over the query → drug assignment. Before scoring it rebuilds `--check-n`
held-out LINCS perturbations of the first fold from the run's own inputs and stops if they do not reproduce
`test_scores_heldout.npz` (inputs differ from training; locally they do: run it on the cluster).
`sbatch launch_benchmark_schuhknecht_A549.sh [run ...] [-- options]` runs each run and its `_shuff` control
(default: MetChange `_min15`, seeds 0 and 1); output `<run>/schuhknecht_benchmark[_<tag>]/`.

Either source can be given alone. Output: `coverage.tsv`, `spec_by_coverage.tsv`, `spearman.tsv` in `--out-dir`
(default `<results>/metabolic_coverage`).

### Signature-similarity baseline (`baseline_signature_knn.py`)

Does the network add anything over plain signature similarity? For each held-out perturbation of a run (its own
folds, queries and held-out candidates), the k most similar **training** drugs vote their targets (similarity-
weighted, encoded like the model's prior), and the protein scores go through the model's own `DrugRanker`,
`signature_specificity` and `centered_ranks`, so `rank_prob` / `rank_probc` / `spec_prob` mean exactly what they
mean for the model. `--representation sources`: the model's own input (selected features, signs, on network
nodes; cosine): network vs no network on the same input. `--representation profile`: the full continuous
signature (Spearman): is there more in the data than the model reads? Held-out drugs never serve as references
(ranking a drug by similarity to its own other doses would be the same-drug ceiling, not a baseline). One call
scores a run and its `_shuff` (the shuffle is replayed, so baseline-real vs baseline-shuffled is the model's
contrast), both representations and every `--k`, reading the label files once. The
output is run-shaped (`<runs_dir>/<run>__knn_<rep>_k<k>{,_shuff}/`), so `compare_runs.py` and
`plot_performance_panels.py --extra` read it unchanged. Each fold is checked against the run (held-out drugs and
test perturbations rebuilt from the run's inputs); locally they differ, so run it on the cluster:
`sbatch launch_baseline_signature_knn_A549.sh [run ...]` (default: the three `_qsigtop` runs, both
representations, dense weighting `--beta 2 5 10`: every training drug votes with weight softmax(beta x z-scored
similarity), so no candidate scores 0 except "orphans" no training drug shares a target with, flagged per query in
`target_shared_with_references`; `K=25` adds the sparse top-k version, whose ties pin `spec` at 0.5 and push the
`rank_prob` control to ~0.63, leaving only `rank_probc` comparable), which also runs the comparisons and draws
`performance_figure/vs_baseline/`.

**Summary table of the baselines against the model (report 06, section 6.3).** Once the baseline runs exist:

```bash
python summarize_knn_baseline.py \
    --runs-dir /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/predict_targets/A549
```

It reads the rank tables only (no labels), so it takes a few minutes on a login node, in the
`metabolic_drug_repurposing` environment. For each signature type (`_qsigtop` runs), metric (`rank_probc`,
`rank_prob`, `spec_prob_timedose`) and method (model, `sources` / `profile` × `k25` / `soft2` / `soft5` /
`soft10`) it writes the per-drug gap over the method's own control with its bootstrap interval and Wilcoxon p
(the functions of `plot_performance_panels.py`, so the numbers match the figure), and the paired comparison with
the model on the same drugs: `model_minus_knn_gap_points` (negative: the baseline is better) and the share of
drugs each ranks better. Every row is given for all drugs, with the orphans left out, and for the orphans alone (`subset`).
Output: `<runs-dir>/performance_figure/vs_baseline/knn_summary/knn_summary.tsv` and `README.txt`.

### Variants

| variant | what changes (vs `mc` unless stated) | out_dir (real; control adds `_shuff`) | wrapper |
|---|---|---|---|
| `tf` | TF-activity signatures | `tf_active200` | |
| `expr` | expression signatures | `expr` | |
| `mc` | MetChange signatures, random negatives, epochs selected on validation AUPRC | `metchange_rank` | |
| `mc_noStatic` | `--no-static`: no per-protein features (baseline activity and its propagation, degree, strength) | `metchange_rank_noStatic` | not in the submit script (launch both by hand) |
| `mc_noGlobals` | `--no-globals`: no per-perturbation features (relative dose, time, signature size) | `metchange_rank_noGlobals` | `submit_train_w_shuff_mc_noGlobals_matched_auprc.sh` |
| `mc_matched` | `--matched-negatives 4 --matched-weight 0.5 --select-metric spec` | `metchange_rank_matched` | `submit_train_w_shuff_mc_matched.sh` |
| `mc_matched_auprc` | as `mc_matched` but `--select-metric auprc` | `metchange_rank_matched_auprc` | `submit_train_w_shuff_mc_noGlobals_matched_auprc.sh` |
| `mc_matched_noGlobals` | as `mc_matched` plus `--no-globals` | `metchange_rank_matched_noGlobals` | `submit_train_w_shuff_mc_matched_noGlobals.sh` |
| `mc_noGlobals_lr1e-3` | as `mc_noGlobals` plus `--lr 0.001 --patience 10 --ffn-epochs 60`; array job | `metchange_rank_noGlobals_lr1e-3` | `submit_train_w_shuff_mc_noGlobals_lr1e-3.sh` |
| `mc_matched_noGlobals_lr1e-3` | as `mc_matched_noGlobals` plus the same training settings; array job | `metchange_rank_matched_noGlobals_lr1e-3` | `submit_train_w_shuff_mc_noGlobals_lr1e-3.sh` |
| `mc_noGlobals_lr1e-3_ep100` | as `mc_noGlobals_lr1e-3` but `--ffn-epochs 100`; array job, 6 h per task | `metchange_rank_noGlobals_lr1e-3_ep100` | `submit_train_w_shuff_mc_noGlobals_lr1e-3_ep100_seed1.sh` |
| `mc_noGlobals_lr1e-3_seed1` | as `mc_noGlobals_lr1e-3` plus `--seed 1` (new folds, init and permutation: a full replicate); array job | `metchange_rank_noGlobals_lr1e-3_seed1` | `submit_train_w_shuff_mc_noGlobals_lr1e-3_ep100_seed1.sh` |
| `tf_noGlobals_lr1e-3` | as `tf` plus the reference recipe (`--no-globals --lr 0.001 --patience 10 --ffn-epochs 60`); array job, 6 h per task | `tf_active200_noGlobals_lr1e-3` | `submit_train_w_shuff_tf_expr_noGlobals_lr1e-3.sh` |
| `expr_noGlobals_lr1e-3` | as `expr` plus the reference recipe; array job, 6 h per task | `expr_noGlobals_lr1e-3` | `submit_train_w_shuff_tf_expr_noGlobals_lr1e-3.sh` |
| `tf_noGlobals_lr1e-3_min15` | as `tf_noGlobals_lr1e-3` but `--min-epochs 15 --patience 15 --ffn-epochs 80`; array job, 8 h per task | `tf_active200_noGlobals_lr1e-3_min15` | `submit_train_w_shuff_noGlobals_lr1e-3_min15.sh` |
| `expr_noGlobals_lr1e-3_min15` | as `expr_noGlobals_lr1e-3` with the same training settings | `expr_noGlobals_lr1e-3_min15` | `submit_train_w_shuff_noGlobals_lr1e-3_min15.sh` |
| `mc_noGlobals_lr1e-3_min15` | as `mc_noGlobals_lr1e-3` with the same training settings | `metchange_rank_noGlobals_lr1e-3_min15` | `submit_train_w_shuff_noGlobals_lr1e-3_min15.sh` |
| `mc_noGlobals_lr1e-3_min15_pat25` | as `mc_noGlobals_lr1e-3_min15` but `--patience 25`; array job, 8 h per task | `metchange_rank_noGlobals_lr1e-3_min15_pat25` | `submit_train_w_shuff_mc_noGlobals_lr1e-3_pat25_plateau.sh` |
| `mc_noGlobals_lr1e-3_plateau` | as `mc_noGlobals_lr1e-3` but `--lr-schedule plateau --plateau-patience 3 --patience 20 --min-epochs 15 --ffn-epochs 80`; array job, 8 h per task | `metchange_rank_noGlobals_lr1e-3_plateau` | `submit_train_w_shuff_mc_noGlobals_lr1e-3_pat25_plateau.sh` |
| `tf_noGlobals_lr1e-3_plateau` | as `tf_noGlobals_lr1e-3` with the same plateau settings | `tf_active200_noGlobals_lr1e-3_plateau` | `submit_train_w_shuff_tf_expr_noGlobals_lr1e-3_plateau.sh` |
| `expr_noGlobals_lr1e-3_plateau` | as `expr_noGlobals_lr1e-3` with the same plateau settings | `expr_noGlobals_lr1e-3_plateau` | `submit_train_w_shuff_tf_expr_noGlobals_lr1e-3_plateau.sh` |
| `{mc,expr,tf}_noGlobals_lr1e-3_min15_seed1` | the current recipe (`_min15`) with `--seed 1` (new folds, init and permutation: a full replicate); array job, 8 h per task | `{metchange_rank,expr,tf_active200}_noGlobals_lr1e-3_min15_seed1` | `submit_train_w_shuff_noGlobals_lr1e-3_min15_seed1.sh` |
| `expr_combined_noGlobals_lr1e-3_min15` | as `expr_noGlobals_lr1e-3_min15` but on `networks/combined` (the MetChange network); array job, 8 h per task | `expr_combined_noGlobals_lr1e-3_min15` | `submit_train_w_shuff_expr_combined_noGlobals_lr1e-3_min15.sh` |
| `{mc,tf,expr}_noGlobals_lr1e-3_min15_qsig` | as the `_min15` run but signatures = features with q < 0.05, random cap 100 (`--qvalue 0.05 --max-sources 100` instead of `--ignore-qvalue --top-n 100`; the published setting); perturbations with < 3 significant features are dropped; array job, 8 h per task | `{metchange_rank,tf_active200,expr}_noGlobals_lr1e-3_min15_qsig` | `submit_train_w_shuff_noGlobals_lr1e-3_min15_qsig.sh` |
| `mc_noGlobals_lr1e-3_min15_sdscale` | as `mc_noGlobals_lr1e-3_min15` plus `--signature-scale sd`: each metabolite divided by its SD across perturbations (not centred, floored at the 5th percentile) before the top-100 selection; array job, 8 h per task | `metchange_rank_noGlobals_lr1e-3_min15_sdscale` | `submit_train_w_shuff_mc_noGlobals_lr1e-3_min15_sdscale.sh` |
| `{mc,tf,expr}_noGlobals_lr1e-3_min15_qsigtop` | as `_qsig` but the top 100 of the significant features by \|log2FC\| instead of a random 100 (`--qvalue 0.05 --qvalue-top-n --top-n 100`); perturbations with < 3 significant features are dropped; array job, 8 h per task | `{metchange_rank,tf_active200,expr}_noGlobals_lr1e-3_min15_qsigtop` | `submit_train_w_shuff_noGlobals_lr1e-3_min15_qsigtop.sh` |
| `mc_noGlobals_lr1e-3_min15_qsigtop_sdscale` | as `mc_noGlobals_lr1e-3_min15_qsigtop` plus `--signature-scale sd`: top 100 of the significant metabolites by SD-scaled \|log2FC\| | `metchange_rank_noGlobals_lr1e-3_min15_qsigtop_sdscale` | `submit_train_w_shuff_noGlobals_lr1e-3_min15_qsigtop.sh` |

**Learning-rate schedule** (defaults reproduce every earlier run): `--lr-schedule step` multiplies the lr by
`--lr-gamma` (0.5) every `--lr-step-size` (10) epochs (`StepLR`); `--lr-schedule plateau` multiplies it by `--lr-gamma`
when the validation selection score has not improved for `--plateau-patience` (3) epochs (`ReduceLROnPlateau`, from
epoch 1, independent of `--min-epochs`, floor `--min-lr` 1e-6); it needs `--plateau-patience` < `--patience`. Each
epoch's lr is recorded in the `history` of `metrics.json`. Why: under `StepLR`, 29/60 MetChange FNNs kept the first
epoch after a halving and 52/60 stopped by patience, so the schedule rather than convergence decided when validation
improved and when training stopped (report 03, section 8).

**`--min-epochs N`** (default 1 = plain early stopping, so older launchers behave exactly as before): epochs before N
are trained and logged but can neither be kept nor stop training; `--patience` counts from epoch N. Why: validation
AUPRC often peaks at epoch 1, dips, and recovers after the first learning-rate halvings (`StepLR` halves the lr every
10 epochs), so with patience 10 about half of the `tf` / `expr` FNNs kept epoch 1–2. Raising `--ffn-epochs` alone does
nothing for those (and little in general: after 60 epochs the lr is 1/64 of its start value).

Note: `--no-static` and `--no-globals` are different ablations. `noStatic` keeps dose, time and signature size.

**Array jobs.** The `_lr1e-3` launchers run one fold per task (`#SBATCH --array=0-4`, `--fold "$SLURM_ARRAY_TASK_ID"`, 4 h each instead of 12 h for all folds; 6 h for `_ep100` and the `tf` / `expr` ones, 8 h for `_min15`, `_min15_pat25` and `_plateau`). Each task uses the same split and seed as the sequential run. Short GPU requests usually start sooner through backfill; check with `sbatch --test-only <launcher>`, which prints the estimated start time without submitting. Logs are `<job name>_<task>.out/.err`. The task that finishes last pools the folds (`cv_*`); if one task failed and was resubmitted alone (`sbatch --array=<i> <launcher>`), pool with `--aggregate-only --n-folds 5 --out-dir <out_dir>` (the comparison does not need it). A comparison submitted by the submit script waits for all tasks of both arrays.

### Why the `mc_noGlobals`, `mc_matched_auprc` and `mc_matched_noGlobals` pairs

Results so far are in `reports/2026-11-13_A549_matched_negatives.md`.

- **`mc_noGlobals`**: the unmatched model's shuffled control scores better than chance on `spec` (≈0.45 instead of 0.5),
  and a predictor that only knows dose and time does about as well. The unmatched model's apparent specificity
  therefore comes mostly from dose and time. Without these features the shuffled control should sit at 0.5 even
  without stratifying. Dose and time can still reach the model through the signature itself (its size and strength),
  so the stratified `spec` (below) is still the number to read.
- **`mc_matched_auprc`**: `mc_matched` changes two things at once compared with `mc`: the sampling (matched negatives)
  and the epoch selection (`spec` instead of AUPRC). This run has the same epoch selection as `mc`, so:
  - `mc_matched_auprc` vs `mc`: effect of the matched sampling alone;
  - `mc_matched` vs `mc_matched_auprc`: effect of selecting epochs on `spec`.

  Compare each run with its own shuffled control first. A direct comparison between two real runs can mislead,
  because their controls differ.
- **`mc_matched_noGlobals`**: `mc_noGlobals` showed that the dose/time shortcut goes through the dose/time inputs
  (without them the shuffled control's `spec` is 0.50 unstratified; report section 5.5). This pair measures the
  matched model's specificity without that shortcut, so its plain `spec` is leak-free. It also makes the
  validation `spec` used for epoch selection unable to reward dose / time through the inputs.
- **`mc_noGlobals_lr1e-3`, `mc_matched_noGlobals_lr1e-3`**: in `mc_noGlobals` training stopped after 1–3 epochs in several folds, and the signature effect appeared only in the folds that trained longer (report section 5.5). A lower learning rate with more patience and a higher epoch cap tests whether stable training gives a larger, more consistent effect.

## Matched negatives (`--matched-negatives`, `--matched-weight`, `--select-metric`)

(a) Plain (implemented): same loss, different sampling. Fold the matched rows in as ordinary negatives. Rows stay
independent; only the training distribution changes. What it buys you is decorrelation: without it a protein like
EGFR appears almost only as a positive, so protein identity predicts the label. Per chunk you have roughly

┌─────────────────────────────────────────────┬───────────┐
│                                             │   rows    │
├─────────────────────────────────────────────┼───────────┤
│ positives                                   │ ~100–300  │
├─────────────────────────────────────────────┼───────────┤
│ random negatives (--neg-per-pert 200, P=32) │ 6400      │
├─────────────────────────────────────────────┼───────────┤
│ matched negatives at K=4                    │ ~400–1200 │
└─────────────────────────────────────────────┴───────────┘

After adding them, P(target | protein = EGFR) in the training set drops from ~1 to ~1/5. That's a substantial change
for a small number of rows — but it also means they're easily swamped, so they need their own sample weight
(--matched-weight), not just to be dumped into class 0.

- `--matched-negatives K` (default 0 = off): for each target row (p, g), up to K rows (q, g) of the same protein g in
  perturbations q of other drugs in the chunk, with label 0. Excluded: other doses of the same drug, drugs that also
  target g, and unknown-direction labels. Only the signature can separate these rows from the positive. With K > 0,
  the train/validation perturbations are shuffled before chunking, so a chunk mixes drugs.
- `--matched-weight` (default 0.5, in [0, 1]): the share of the class-0 weight given to the matched rows.
- `--select-metric {auprc, macro_f1, spec, auprc_matched}`: the validation metric that picks the epoch kept.
  `spec` = mean over validation drugs of the spec percentile (lower is better; it ranks each drug among the other
  drugs for its own targets, so it is insensitive to the per-protein prior). `auprc_matched` = AUPRC on the matched
  validation rows only (needs `--matched-negatives`). `auprc` rewards the per-protein prior. Note: this `spec` is not
  stratified by dose/time, so it can still reward them.

`metrics.json` records `epoch_selection` (metric, best epoch, score, history per epoch) and the validation metrics.
The pooled CV summary adds `per_fold_spec_val`, `per_fold_auprc_matched` and `per_fold_best_epoch`.

(b) Grouped (not implemented): keep each group {(p,g), (q₁,g), …, (q_K,g)} together as a unit and put a loss on the
group: a softmax over the group (which of these K+1 perturbations targets g?) or a pairwise ranking loss on the positive
against each matched negative. Here the batch becomes (n_groups, K+1, F) instead of (n_rows, F). The group loss is
blind to per-protein offsets, so it would be added to the cross-entropy (not replace it):
L = CE + λ·L_spec, with CE on the original sampling. Check it against the shuffled control and `--no-globals`, because
dose and time do not cancel within a group.

## Checks after a run

- **`compare_runs.py`** (run automatically by the submit script; by hand:
  `python compare_runs.py --run real=<out_dir> --run shuffled=<out_dir_shuff> --control shuffled`): percentiles per
  drug and per perturbation, and paired tests of each run against `--control` per drug (drugs are the independent
  units; a drug's doses are not independent evidence). Besides the unstratified `spec`, it reports `spec` stratified by
  dose/time: `spec_<prob|logreg>_time_heldout` ranks each perturbation only among other drugs' perturbations at the
  same time, and `spec_<prob|logreg>_timedose_heldout` at the same time and relative dose. This removes the dose/time
  shortcut. These use mid-rank percentiles, which average exactly 0.5 under chance even with the ~5 competitors of a
  small stratum (the plain formula averages (1 + n/2)/(n + 1), i.e. 0.58 at n = 5).
- **`check_dose_time_leak.py`**: `python check_dose_time_leak.py <results/predict_targets/A549> <run> [<run> ...]`.
  Per fold: `spec` of the model, `spec` of a predictor that knows only (time, relative dose), and the share of score
  variance explained by (time, relative dose). If the dose/time-only predictor matches the model, the model's
  specificity is dose/time. Reads `fold*/test_scores_heldout.npz` and parses `<drug>_<dose>_<time>` perturbation names.
