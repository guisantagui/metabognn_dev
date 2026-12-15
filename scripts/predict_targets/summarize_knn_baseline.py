#!/usr/bin/env python3
"""Summary table of the signature-similarity (kNN) baselines against the trained model (report 06, 6.3).

Reads the run-shaped outputs of `baseline_signature_knn.py` (`<run>__knn_<rep>_<weighting>{,_shuff}`) and the
model runs they were scored against, and writes one table with, for every signature type, metric and method:

  - the per-drug gap over the method's own shuffled control (points), its bootstrap interval and Wilcoxon p,
    computed with the functions of `plot_performance_panels.py`, so the numbers match the performance figure;
  - the median percentile of the true drug, real and control;
  - the paired comparison with the model on the same drugs: model gap minus baseline gap (median, Wilcoxon p)
    and the share of drugs the model ranks better (real percentile lower than the baseline's).

Every row is given for all drugs, without orphans, and for the orphans alone. An orphan is a held-out drug none of whose target tokens
is carried by a training drug (`target_shared_with_references` False in the baseline's rank table), so no
similarity baseline can vote for it.

Nothing is recomputed from labels: this only reads rank tables, so it runs in a few minutes on a login node.

Usage:
  python summarize_knn_baseline.py \
      --runs-dir /scratch/users/gsantamaria/test_large_files/metabognn_dev/results/predict_targets/A549
Output (default `<runs-dir>/performance_figure/vs_baseline/knn_summary/`):
  knn_summary.tsv   one row per signature x metric x method x drug subset
  README.txt        command, date
"""
import argparse
import datetime
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_performance_panels as ppp  # noqa: E402

RUNS = {"mc": "metchange_rank_noGlobals_lr1e-3_min15_qsigtop",
        "expr": "expr_noGlobals_lr1e-3_min15_qsigtop",
        "tf": "tf_active200_noGlobals_lr1e-3_min15_qsigtop"}
METRICS = ["rank_probc_heldout", "rank_prob_heldout", "spec_prob_timedose_heldout"]


def memoised(fn):
    """`stratified_spec` reads every fold's score file; keep its result per run directory."""
    cache = {}

    def wrapped(run_dir, ranks):
        if run_dir not in cache:
            cache[run_dir] = fn(run_dir, ranks)
        return cache[run_dir].copy()
    return wrapped


def orphan_drugs(run_dir):
    """Drugs with no target token shared with any reference drug, from a baseline's rank table."""
    t = ppp.load_ranks(run_dir)
    shared = t.target_shared_with_references.astype(str).str.upper() == "TRUE"
    by_drug = shared.groupby(t.drug.astype(str).str.lower()).any()
    return set(by_drug.index[~by_drug])


def describe(j, gap):
    med, lo, hi = ppp.boot_ci(gap)
    return {"n_drugs": len(gap), "median_pct_real": j.real.median(), "median_pct_control": j.ctrl.median(),
            "gap_points": med, "ci_low": lo, "ci_high": hi, "wilcoxon_p": ppp.gap_test(gap),
            "frac_drugs_better_than_control": float((gap > 0).mean())}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs-dir", required=True)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--representations", nargs="+", default=["sources", "profile"])
    ap.add_argument("--weightings", nargs="+", default=["k25", "soft2", "soft5", "soft10"])
    args = ap.parse_args()
    out_dir = args.out_dir or os.path.join(args.runs_dir, "performance_figure", "vs_baseline", "knn_summary")
    os.makedirs(out_dir, exist_ok=True)

    import check_metabolic_coverage as cmc
    from scipy.stats import wilcoxon
    stratified_spec = memoised(cmc.compare_runs_functions()["stratified_spec"])

    rows = []
    for sig, run in RUNS.items():
        methods = [("model", run)]
        for rep in args.representations:
            for w in args.weightings:
                b = f"{run}__knn_{rep}_{w}"
                if os.path.isdir(os.path.join(args.runs_dir, b)) and \
                        os.path.isdir(os.path.join(args.runs_dir, b + "_shuff")):
                    methods.append((f"knn_{rep}_{w}", b))
                else:
                    print(f"[skip] {b}: run or control missing")
        # Orphans are a property of the fold's reference drugs, so any dense baseline of the run gives them.
        dense = [b for m, b in methods if "soft" in m]
        orphans = orphan_drugs(os.path.join(args.runs_dir, dense[0])) if dense else set()
        print(f"{sig}: {len(methods) - 1} baselines, {len(orphans)} orphan drugs")
        for metric in METRICS:
            jm, gm, _ = ppp.gaps(args.runs_dir, run, stratified_spec, metric)
            for method, b in methods:
                j, g, folds = ppp.gaps(args.runs_dir, b, stratified_spec, metric)
                for subset in ("all", "no_orphans", "orphans_only"):
                    keep = [d for d in g.index if subset == "all" or (d in orphans) == (subset == "orphans_only")]
                    row = {"signature": sig, "metric": metric, "method": method, "subset": subset,
                           "folds": len(folds)}
                    row.update(describe(j.loc[keep], g.loc[keep]))
                    if method != "model":
                        common = [d for d in keep if d in gm.index]
                        d_gap = (gm.loc[common] - g.loc[common]).to_numpy()
                        row["n_common"] = len(common)
                        row["model_minus_knn_gap_points"] = float(np.median(d_gap))
                        row["model_vs_knn_wilcoxon_p"] = float(wilcoxon(d_gap[d_gap != 0]).pvalue)
                        row["frac_drugs_model_better"] = float((jm.real.loc[common] < j.real.loc[common]).mean())
                        row["frac_drugs_knn_better"] = float((jm.real.loc[common] > j.real.loc[common]).mean())
                    rows.append(row)

    out = pd.DataFrame(rows)
    f = os.path.join(out_dir, "knn_summary.tsv")
    out.to_csv(f, sep="\t", index=False, float_format="%.6g")
    with open(os.path.join(out_dir, "README.txt"), "w") as fh:
        fh.write(f"summarize_knn_baseline.py, run {datetime.date.today()}\ncommand: {' '.join(sys.argv)}\n\n"
                 "Per-drug gaps of the kNN signature baselines and of the model over their own shuffled controls,\n"
                 "and the paired model-vs-baseline comparison. See the script's docstring for the columns.\n")
    print(f"saved {f}")


if __name__ == "__main__":
    main()
