#!/usr/bin/env python3
"""MMP-group contrasts of energy-metabolism sets, adjusted for timepoint and responsiveness (report 14).

Report 13 found that the MMP_down vs inactive contrast of finding A was carried by the
inactive group's non-responsive, mostly 6 h perturbations, and that MMP_up vs inactive gave
the same AUROC. This script asks, per set and statistic, whether any group difference
survives once those two are held fixed.

Per perturbation, the set score is rebuilt from mc_phenotype_assoc.py's
set_member_values.npz exactly as score_sets() computes it (member mean, or median for
median_raw; `z` then standardised by the perturbation's own mean/SD over all features).
Then, for each contrast A vs B:

    score ~ 1 + [group == A] + timepoint dummies + log1p(n_sig_expr) + [n_sig_expr > 0]

weighted 1/(perturbations of the drug), so every drug counts once. The coefficient of
[group == A] is the adjusted difference, in the statistic's units, positive = A HIGHER
(harder to produce, for MetChange). Its p-value is a permutation p: group labels shuffled
between DRUGS (a drug's perturbations keep one label), the model refitted.

Responsiveness is n_sig from the EXPRESSION labels (--nsig-ref), not from the arm being
tested, so it is defined independently of the metabolic score. The unadjusted coefficient
(same weights, no covariates, same permutation scheme) is reported alongside.

If --g-labels is given (g_labels.csv from limma_DE.R --regress_g), g's own change per
perturbation (dg) goes through the same models as one extra row.

  python mmp_energy_stratified.py --arm-dir <assoc out dir> --sets <sets tsv> \
      --phenotype <attene_ramos_mmp.tsv> --nsig-ref <expr fit_info_nsig.csv> --out <tsv>
"""

import argparse
import re
import sys

import numpy as np
import pandas as pd

ENERGY_METABOLITE = [
    ("tca_endpoints", "all_nohub"), ("tca", "all_nohub"), ("pyruvate", "all_nohub"),
    ("glycolysis", "cyto_nohub"), ("glycolysis_endpoints", "all"), ("ppp", "cyto_nohub"),
    ("oxphos", "mito"), ("etc_endpoints", "all_nohub"), ("energy_currency", "all"),
    ("adenylates", "all"), ("redox_couples", "all"), ("amino_acid_endpoints", "all"),
]
ENERGY_GENE = ["tca", "pyruvate", "glycolysis", "ppp", "oxphos", "amino_acid"]
HOW = {"z": "z", "sign_dev": "dev"}          # every other statistic has a raw baseline
MEDIAN = {"median_raw"}
CONTRASTS = [("MMP_down", "inactive"), ("MMP_up", "inactive"), ("MMP_down", "MMP_up")]


def set_scores(npz, sets, stats):
    feats = {f: i for i, f in enumerate(npz["features"])}
    out = {}
    for name, variant, members in sets:
        rows = [feats[m] for m in members if m in feats]
        if len(rows) < 3:
            print(f"  {name}/{variant}: {len(rows)} members in the matrix, skipped")
            continue
        for st in stats:
            m = npz["cells_" + st][rows].astype(np.float64)
            with np.errstate(invalid="ignore"):
                v = np.nanmedian(m, 0) if st in MEDIAN else np.nanmean(m, 0)
            how = HOW.get(st, "raw")
            if how == "z":
                sd = npz["colsd_" + st]
                v = (v - npz["colmean_" + st]) / np.where(sd > 0, sd, np.nan)
            elif how == "dev":
                v = v - npz["colmean_" + st]
            out[(name, variant, st)] = v
    return out


def wls(y, X, w):
    sw = np.sqrt(w)
    beta, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    return beta[1]


def contrast_test(y, is_a, covars, drug, w, n_perm, rng):
    """Adjusted and unadjusted coefficient of is_a, with drug-level permutation p-values."""
    ok = np.isfinite(y)
    y, is_a, covars, drug, w = y[ok], is_a[ok], covars[ok], drug[ok], w[ok]
    ones = np.ones((len(y), 1))
    X_adj = np.hstack([ones, is_a[:, None], covars])
    X_raw = np.hstack([ones, is_a[:, None]])
    b_adj, b_raw = wls(y, X_adj, w), wls(y, X_raw, w)
    drugs, inv = np.unique(drug, return_inverse=True)
    drug_a = np.zeros(len(drugs))
    drug_a[inv] = is_a
    null_adj, null_raw = np.empty(n_perm), np.empty(n_perm)
    for k in range(n_perm):
        pa = rng.permutation(drug_a)[inv]
        X_adj[:, 1] = pa
        X_raw[:, 1] = pa
        null_adj[k], null_raw[k] = wls(y, X_adj, w), wls(y, X_raw, w)
    p_adj = (1 + np.sum(np.abs(null_adj) >= abs(b_adj))) / (n_perm + 1)
    p_raw = (1 + np.sum(np.abs(null_raw) >= abs(b_raw))) / (n_perm + 1)
    return b_raw, p_raw, b_adj, p_adj, int(drug_a.sum()), int(len(drugs) - drug_a.sum())


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm-dir", required=True, help="mc_phenotype_assoc.py output dir (set_member_values.npz)")
    ap.add_argument("--sets", required=True)
    ap.add_argument("--gene-sets", action="store_true", help="--sets is gene_sets.tsv (variant 'gene')")
    ap.add_argument("--phenotype", required=True)
    ap.add_argument("--nsig-ref", required=True, help="fit_info_nsig.csv of the expression labels")
    ap.add_argument("--g-labels", default=None, help="g_labels.csv from limma_DE.R --regress_g")
    ap.add_argument("--stats", nargs="+", default=["z", "median_raw", "sign_mean", "tz_mean"])
    ap.add_argument("--n-perm", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    npz = np.load(f"{args.arm_dir}/set_member_values.npz", allow_pickle=True)
    stats = [s for s in args.stats if "cells_" + s in npz.files]
    if len(stats) < len(args.stats):
        print(f"statistics absent from this arm: {sorted(set(args.stats) - set(stats))}")

    sets_df = pd.read_csv(args.sets, sep="\t")
    wanted = ([(s, "gene") for s in ENERGY_GENE] if args.gene_sets else ENERGY_METABOLITE)
    sets = []
    for name, variant in wanted:
        r = sets_df[(sets_df.set == name) & (sets_df.variant == variant)]
        if len(r):
            sets.append((name, variant, str(r.members.iloc[0]).split(",")))
    scores = set_scores(npz, sets, stats)

    cols = pd.Index(npz["columns"])
    ph = pd.read_csv(args.phenotype, sep="\t").drop_duplicates("drug").set_index("drug")
    meta = pd.DataFrame({"perturbation": cols, "drug": npz["col_drug"]})
    meta["group"] = meta.drug.map(ph.group)
    meta["time"] = meta.perturbation.str.extract(r"_([\d.]+) ?h$")[0].astype(float)
    nsig = pd.read_csv(args.nsig_ref, index_col=0)["n_sig"]
    meta["nsig_expr"] = meta.perturbation.map(nsig)
    if meta.nsig_expr.isna().any():
        print(f"{meta.nsig_expr.isna().sum()} perturbations without expression n_sig: dropped")
    if args.g_labels:
        g = pd.read_csv(args.g_labels, index_col=0)["dg"]
        scores[("g", "global_axis", "dg")] = meta.perturbation.map(g).to_numpy(float)

    keep = meta.group.isin(["MMP_down", "MMP_up", "inactive"]) & meta.nsig_expr.notna()
    meta = meta[keep].reset_index(drop=True)
    idx = np.flatnonzero(keep.to_numpy())
    meta["w"] = 1.0 / meta.groupby("drug").drug.transform("size")
    times = sorted(meta.time.dropna().unique())
    tdum = np.column_stack([(meta.time == t).to_numpy(float) for t in times[1:]])
    covars = np.column_stack([tdum, np.log1p(meta.nsig_expr), (meta.nsig_expr > 0).astype(float)])

    print("\nperturbations per group x timepoint (responsive = expression n_sig > 0):")
    tab = meta.assign(resp=np.where(meta.nsig_expr > 0, "resp", "non")).pivot_table(
        index="group", columns=["time", "resp"], values="drug", aggfunc="size", fill_value=0)
    print(tab.to_string())

    rows = []
    for (name, variant, st), v in scores.items():
        y_all = v[idx]
        for a, b in CONTRASTS:
            sel = meta.group.isin([a, b]).to_numpy()
            res = contrast_test(y_all[sel], (meta.group[sel] == a).to_numpy(float), covars[sel],
                                meta.drug[sel].to_numpy(), meta.w[sel].to_numpy(), args.n_perm, rng)
            ga, gb = y_all[sel & (meta.group == a).to_numpy()], y_all[sel & (meta.group == b).to_numpy()]
            rows.append({"contrast": f"{a}_vs_{b}", "set": name, "variant": variant, "statistic": st,
                         "n_drugs_a": res[4], "n_drugs_b": res[5],
                         "median_a": np.nanmedian(ga), "median_b": np.nanmedian(gb),
                         "diff_unadj": res[0], "p_unadj": res[1], "diff_adj": res[2], "p_adj": res[3]})
    out = pd.DataFrame(rows)
    out["q_adj"] = np.nan
    for c, d in out.groupby("contrast"):
        out.loc[d.index, "q_adj"] = bh(d.p_adj)
    out.to_csv(args.out, sep="\t", index=False, float_format="%.5g")

    pd.set_option("display.width", 250)
    for c in [f"{a}_vs_{b}" for a, b in CONTRASTS]:
        d = out[out.contrast == c].sort_values("p_adj")
        print(f"\n=== {c} (drugs {d.n_drugs_a.iloc[0]} vs {d.n_drugs_b.iloc[0]}); diff > 0 = first group higher ===")
        print(d[["set", "variant", "statistic", "median_a", "median_b", "diff_unadj", "p_unadj",
                 "diff_adj", "p_adj", "q_adj"]].round(4).to_string(index=False))
    print(f"\nwritten {args.out}")


if __name__ == "__main__":
    sys.exit(main())
