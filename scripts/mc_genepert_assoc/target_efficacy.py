#!/usr/bin/env python3
"""Does a CRISPR / shRNA knockdown lower its own target's transcript in the LINCS
predicted RNA-seq, and does that depend on whether the target is a measured L1000
landmark gene or an inferred one?

Why (STATUS item l, specification of 2026-12-14): the primary stratum of the
genetic positive control excludes CRISPR landmark targets, on the grounds that
nonsense-mediated decay can lower their MEASURED transcript, which would let
MetChange read the knockout through the target's own penalty (as with shRNA). This
script checks that assumption on the expression labels only (no MetChange), before
the main test is run:
  - if the target's own transcript drops for CRISPR landmark targets but not for
    inferred ones, the exclusion is justified;
  - if neither drops, there is little reason to exclude landmark targets.
shRNA is the reference: its landmark targets should drop clearly (LINCS validates
knockdowns that way).

Per knockdown of gene E in a cell line, from expr_qcpass/ (limma, QC-passing wells):
  own_lfc, own_p, own_q   E's own log2FC, p and q under its own knockdown
  pct                     where own_lfc falls among E's log2FC under every other
                          knockdown of the line (0 = lowest; uniform under no effect)
  z_vs_others             (own_lfc - mean of others) / sd of others
Grouped by perturbation set x L1000 feature space (landmark, best inferred, inferred,
not in L1000), per cell line and pooled.

Outputs (--out_dir): per_target.tsv, summary_by_space.tsv, summary_by_cell.tsv,
tests.tsv, pct_ecdf.png, README.txt
"""
import argparse
import os
import sys
from datetime import date

import numpy as np
import pandas as pd
from scipy import stats

DEFAULT_PROJ = "/home/users/gsantamaria/projects/metabognn_dev"
DEFAULT_SCRATCH = "/scratch/users/gsantamaria/test_large_files/metabognn_dev"
SPACES = ["landmark", "best inferred", "inferred", "not in L1000"]

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--proj_dir", default=DEFAULT_PROJ)
ap.add_argument("--scratch_dir", default=DEFAULT_SCRATCH)
ap.add_argument("--sets", default="crispr,shrna")
ap.add_argument("--labels_subdir", default="expr_qcpass")
ap.add_argument("--q", type=float, default=0.05, help="q threshold for 'significantly down'")
ap.add_argument("--out_dir", default=None,
                help="default: <scratch_dir>/results/mc_genepert_assoc/target_efficacy")
args = ap.parse_args()
out_dir = args.out_dir or os.path.join(args.scratch_dir, "results/mc_genepert_assoc/target_efficacy")
os.makedirs(out_dir, exist_ok=True)


def pert_name(col):
    """'PIK3CB_nan_96 h' -> 'PIK3CB' (perturbation = pertname_dose_timepoint)."""
    return col.rsplit("_", 2)[0]


rows = []
for s in args.sets.split(","):
    sel = os.path.join(args.proj_dir, "data/LINCS/selection", s)
    tm = pd.read_csv(os.path.join(sel, "target_mapping.tsv"), sep="\t", dtype=str, keep_default_na=False)
    tm = tm.set_index("pert")
    cells = open(os.path.join(sel, "cells.tsv")).read().split()
    for cell in cells:
        d = os.path.join(args.scratch_dir, "results/labels", s, cell, args.labels_subdir)
        if not os.path.exists(os.path.join(d, "log2FC.csv")):
            print(f"[skip] {s} {cell}: no {d}/log2FC.csv", file=sys.stderr)
            continue
        lfc = pd.read_csv(os.path.join(d, "log2FC.csv"), index_col=0)
        pv = pd.read_csv(os.path.join(d, "pvals.csv"), index_col=0)
        qv = pd.read_csv(os.path.join(d, "qvals.csv"), index_col=0)
        names = pd.Series([pert_name(c) for c in lfc.columns], index=lfc.columns)
        n_miss_gene = 0
        for col, nm in names.items():
            ens = tm["ensembl_gene_id"].get(nm, "")
            space = tm["feature_space"].get(nm, "unmapped")
            r = dict(set=s, cell=cell, perturbation=col, target=nm, ensembl=ens, feature_space=space,
                     n_wells=np.nan)
            if ens and ens in lfc.index:
                row = lfc.loc[ens]
                own = row[col]
                others = row.drop(col).dropna()
                if np.isfinite(own) and len(others) > 10:
                    r.update(own_lfc=own, own_p=pv.at[ens, col], own_q=qv.at[ens, col],
                             pct=(others < own).mean() + 0.5 * (others == own).mean(),
                             z_vs_others=(own - others.mean()) / others.std(ddof=1),
                             n_others=len(others))
            else:
                n_miss_gene += 1
            rows.append(r)
        print(f"{s} {cell}: {len(names)} knockdowns, {n_miss_gene} targets not among the label genes",
              file=sys.stderr)

df = pd.DataFrame(rows)
df["sig_down"] = (df.own_q < args.q) & (df.own_lfc < 0)
df["scored"] = df.own_lfc.notna()
df.to_csv(os.path.join(out_dir, "per_target.tsv"), sep="\t", index=False)


def summarise(g):
    sc = g[g.scored]
    return pd.Series(dict(
        n=len(g), n_scored=len(sc),
        median_own_lfc=sc.own_lfc.median(),
        frac_sig_down=sc.sig_down.mean(),
        median_pct=sc.pct.median(),
        frac_pct_below_0_05=(sc.pct < 0.05).mean(),
        median_z=sc.z_vs_others.median(),
    ))


by_space = df.groupby(["set", "feature_space"]).apply(summarise).reset_index()
by_cell = df.groupby(["set", "cell", "feature_space"]).apply(summarise).reset_index()
by_space.to_csv(os.path.join(out_dir, "summary_by_space.tsv"), sep="\t", index=False)
by_cell.to_csv(os.path.join(out_dir, "summary_by_cell.tsv"), sep="\t", index=False)

# Tests: each group against no effect (pct uniform: median 0.5; one-sided, lower),
# and landmark vs each non-landmark space within a set (Mann-Whitney on pct, landmark lower)
tests = []
for s, gs in df[df.scored].groupby("set"):
    for sp, g in gs.groupby("feature_space"):
        w = stats.wilcoxon(g.pct - 0.5, alternative="less") if len(g) > 10 else None
        b = stats.binomtest(int((g.pct < 0.05).sum()), len(g), 0.05, alternative="greater")
        tests.append(dict(set=s, test=f"{sp}: pct < 0.5 (Wilcoxon signed-rank)", n=len(g),
                          stat=w.statistic if w else np.nan, p=w.pvalue if w else np.nan))
        tests.append(dict(set=s, test=f"{sp}: excess of pct < 0.05 (binomial vs 5%)", n=len(g),
                          stat=(g.pct < 0.05).mean(), p=b.pvalue))
    lm = gs[gs.feature_space == "landmark"].pct
    for sp in SPACES[1:]:
        o = gs[gs.feature_space == sp].pct
        if len(lm) > 5 and len(o) > 5:
            u = stats.mannwhitneyu(lm, o, alternative="less")
            tests.append(dict(set=s, test=f"landmark < {sp} (Mann-Whitney on pct)", n=len(lm) + len(o),
                              stat=u.statistic, p=u.pvalue))
pd.DataFrame(tests).to_csv(os.path.join(out_dir, "tests.tsv"), sep="\t", index=False)

# ECDF of pct per set and feature space
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sets = list(df.set.unique())
    fig, axes = plt.subplots(1, len(sets), figsize=(5 * len(sets), 4), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, s in zip(axes, sets):
        for sp in SPACES:
            x = np.sort(df[(df.set == s) & (df.feature_space == sp) & df.scored].pct.values)
            if len(x):
                ax.step(x, np.arange(1, len(x) + 1) / len(x), where="post", label=f"{sp} (n={len(x)})")
        ax.plot([0, 1], [0, 1], color="grey", lw=0.8, ls="--")
        ax.set_title(s)
        ax.set_xlabel("rank of own log2FC among other knockdowns (0 = lowest)")
        ax.legend(fontsize=8)
    axes[0].set_ylabel("cumulative fraction of knockdowns")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "pct_ecdf.png"), dpi=150)
except Exception as e:  # the tables are the result; the plot is a convenience
    print(f"[plot skipped] {e}", file=sys.stderr)

with open(os.path.join(out_dir, "README.txt"), "w") as fh:
    fh.write(f"Written by scripts/mc_genepert_assoc/target_efficacy.py on {date.today()}\n"
             f"labels: results/labels/<set>/<CELL>/{args.labels_subdir}/; sets: {args.sets}; q < {args.q}\n")

pd.set_option("display.width", 200)
print(by_space.to_string(index=False))
print()
print(pd.DataFrame(tests).to_string(index=False))
