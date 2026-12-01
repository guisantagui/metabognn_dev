#!/usr/bin/env python3
"""Effective dimensionality of NCI-60 MetChange, along the chain expression -> rank penalty -> MetChange.

The NCI-60 run is absolute MetChange: one profile per cell line (60 lines), no perturbations
and no controls. Question: is it one-dimensional, as HEPG2/A549 are (report 11 section 8,
report 12: PC1 ~95%, participation ratio ~1.10)?

Same metrics as feature_dimensionality.py / report 12, all from the feature x feature
correlation matrix (features standardised across cell lines; never centred across
features, see the double-centring note in feature_dimensionality.py):

  PC1        share of variance on the first component
  PR         participation ratio (sum l)^2 / sum l^2 of the eigenvalues
  eig@90%    components needed for 90% of the variance
  median r   median correlation over random feature pairs

With 60 samples there are at most 59 dimensions, so every matrix is compared with two
references of the same shape: iid Gaussian, and the matrix itself with each feature
permuted independently across lines (real marginals, no shared structure).

Then the global axis, as in reports 12 and 13:
  g = per-line mean of the standardised features; corr(PC1, g); share of variance g
  explains; PR after regressing g out; and where g comes from: the line's mean GEM
  penalty (report 12's mechanism) and tissue of origin.

Usage (minutes, login node is fine):
  python nci60_dimensionality.py                  # defaults below
  python nci60_dimensionality.py --out_dir DIR    # where the tables go
"""

import argparse
import os

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
SCRATCH = "/scratch/users/gsantamaria/test_large_files/metabognn_dev"
DEF_MC = f"{SCRATCH}/results/mc_phenotype_assoc/NCI60_CORE/metchange/rank/nci60_expr_ensembl_rank_metChange_rpmi_medium.csv"
DEF_EXPR = f"{REPO}/data/validation/human1_nci60/nci60_expr_ensembl.csv"
DEF_PEN = f"{REPO}/data/validation/human1_nci60/nci60_expr_ensembl_rank.csv"
DEF_OUT = f"{SCRATCH}/results/mc_phenotype_assoc/NCI60_CORE/dimensionality"


def load(path):
    df = pd.read_csv(path, index_col=0)
    return df.apply(pd.to_numeric, errors="coerce")


def clean(df, name):
    """Drop features that are missing anywhere or constant across lines; report degenerate ones."""
    X = df.to_numpy(float)
    finite = np.isfinite(X).all(1)
    sd = np.nanstd(X, 1)
    var_ok = sd > 1e-9 * np.maximum(1.0, np.nanmean(np.abs(X), 1))
    keep = finite & var_ok
    kept = df[keep]
    # identical profiles across distinct features (e.g. medium components scored by import alone)
    dup = kept.round(10).duplicated(keep=False).sum()
    print(f"{name:12s} {df.shape[0]:6d} features x {df.shape[1]} lines: dropped {(~finite).sum()} with missing "
          f"values, {(finite & ~var_ok).sum()} constant; {dup} kept features share an identical profile with another")
    return kept


def standardise(X):
    """Each feature (row) to mean 0, SD 1 across lines. Not centred across features."""
    Z = X - X.mean(1, keepdims=True)
    return Z / Z.std(1, keepdims=True)


def spectrum(Z, rng, n_pairs=20000):
    """Eigenvalues of the feature correlation matrix, via the SVD of Z (features x lines)."""
    s = np.linalg.svd(Z, compute_uv=False)
    lam = s**2 / Z.shape[1]
    lam = lam[lam > 1e-12 * lam.sum()]
    frac = lam / lam.sum()
    i = rng.integers(0, Z.shape[0], n_pairs)
    j = rng.integers(0, Z.shape[0], n_pairs)
    m = i != j
    r = (Z[i[m]] * Z[j[m]]).mean(1)
    return {
        "PC1": frac[0],
        "PR": lam.sum() ** 2 / (lam**2).sum(),
        "eig90": int(np.searchsorted(np.cumsum(frac), 0.90) + 1),
        "median_r": float(np.median(r)),
        "median_abs_r": float(np.median(np.abs(r))),
    }


def permuted(Z, rng):
    """Each feature shuffled independently across lines: same marginals, no shared structure."""
    return np.array([rng.permutation(z) for z in Z])


def remove_g(Z):
    """Regress every feature on g (per-line mean of Z) with its own slope."""
    g = Z.mean(0)
    gc = g - g.mean()
    b = Z @ gc / (gc @ gc)
    R = Z - np.outer(b, gc)
    return R, g, b


def remove_pc1(Z):
    u, s, vt = np.linalg.svd(Z, full_matrices=False)
    return Z - s[0] * np.outer(u[:, 0], vt[0])


def r2_groups(y, groups):
    y = pd.Series(y)
    m = y.groupby(np.asarray(groups)).transform("mean")
    return 1 - ((y - m) ** 2).sum() / ((y - y.mean()) ** 2).sum()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mc", default=DEF_MC, help="MetChange matrix (metabolites x lines)")
    ap.add_argument("--expr", default=DEF_EXPR, help="expression matrix (Ensembl genes x lines, log2)")
    ap.add_argument("--pen", default=DEF_PEN, help="rank penalty matrix (GEM genes x lines)")
    ap.add_argument("--out_dir", default=DEF_OUT)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    os.makedirs(args.out_dir, exist_ok=True)

    raw = {"expr_all": load(args.expr), "penalty": load(args.pen), "metchange": load(args.mc)}
    lines = raw["metchange"].columns
    for k, df in raw.items():
        missing = set(lines) - set(df.columns)
        if missing:
            raise SystemExit(f"{k}: {len(missing)} MetChange lines absent, e.g. {sorted(missing)[:3]}")
        raw[k] = df[lines]
    raw["expr_gem"] = raw["expr_all"].loc[raw["expr_all"].index.intersection(raw["penalty"].index)]

    print("== features ==")
    mats = {k: clean(raw[k], k) for k in ["expr_all", "expr_gem", "penalty", "metchange"]}

    print(f"\n== spectrum ({len(lines)} lines: at most {len(lines) - 1} dimensions) ==")
    hdr = f"{'matrix':28s} {'shape':>12s} {'PC1':>7s} {'PR':>7s} {'eig@90%':>8s} {'median r':>9s} {'med |r|':>8s}"
    print(hdr)
    rows = []

    def show(name, Z):
        st = spectrum(Z, rng)
        rows.append({"matrix": name, "n_features": Z.shape[0], "n_lines": Z.shape[1], **st})
        print(f"{name:28s} {Z.shape[0]:6d}x{Z.shape[1]:<5d} {st['PC1']:7.1%} {st['PR']:7.2f} "
              f"{st['eig90']:8d} {st['median_r']:+9.4f} {st['median_abs_r']:8.4f}")
        return st

    Zs = {k: standardise(m.to_numpy(float)) for k, m in mats.items()}
    for k in ["expr_all", "expr_gem", "penalty", "metchange"]:
        show(k, Zs[k])
    p = Zs["metchange"].shape[0]
    show("iid Gaussian, MetChange shape", standardise(rng.standard_normal((p, len(lines)))))
    for k in ["penalty", "metchange"]:
        show(f"{k}, permuted per feature", standardise(permuted(Zs[k], rng)))

    print("\n== the global axis g (per-line mean of the standardised features) ==")
    Z = Zs["metchange"]
    R, g, b = remove_g(Z)
    u, s, vt = np.linalg.svd(Z, full_matrices=False)
    r_pc1 = np.corrcoef(vt[0] * s[0], g)[0, 1]
    ve = 1 - (R**2).sum() / (Z**2).sum()
    print(f"corr(PC1 scores, g) {r_pc1:+.4f}; variance explained by g (per-feature slopes) {ve:.1%}; "
          f"slopes mean {b.mean():.3f} SD {b.std():.3f}")
    show("metchange minus g", R)
    show("metchange minus PC1", remove_pc1(Z))
    for k in ["penalty", "expr_gem"]:
        Rk, gk, _ = remove_g(Zs[k])
        show(f"{k} minus g", Rk)

    # where g comes from
    pen = mats["penalty"].to_numpy(float)
    mean_pen = pen.mean(0)
    tissue = np.array([c.split(":")[0] for c in lines])
    g_pen = remove_g(Zs["penalty"])[1]
    print(f"\ncorr(g, mean GEM penalty of the line) {np.corrcoef(g, mean_pen)[0, 1]:+.4f} "
          f"(r^2 {np.corrcoef(g, mean_pen)[0, 1] ** 2:.1%}); mean GEM penalty median {np.median(mean_pen):.4f}, "
          f"SD {mean_pen.std():.5f}, range {mean_pen.min():.4f}-{mean_pen.max():.4f}")
    print(f"corr(g, g of the penalty matrix) {np.corrcoef(g, g_pen)[0, 1]:+.4f}")
    print(f"tissue explains {r2_groups(g, tissue):.1%} of var(g) ({len(set(tissue))} tissues); "
          f"chance level with {len(set(tissue))} groups of 60 is ~{(len(set(tissue)) - 1) / (len(lines) - 1):.0%}")
    per_line = pd.DataFrame({"line": lines, "tissue": tissue, "g": g, "mean_gem_penalty": mean_pen,
                             "pc1_score": vt[0] * s[0] * np.sign(r_pc1)})
    print("\ng by tissue (median, sorted):")
    print(per_line.groupby("tissue").g.agg(["median", "count"]).sort_values("median").round(3).to_string())
    print("\nmost extreme lines on g:")
    print(per_line.sort_values("g").iloc[np.r_[0:4, -4:0]][["line", "g", "mean_gem_penalty"]].round(4).to_string(index=False))

    # does one tissue carry the axis? drop leukaemia (non-adherent, distinct metabolism)
    keep = tissue != "LE"
    show("metchange, leukaemia removed", standardise(mats["metchange"].to_numpy(float)[:, keep]))

    pd.DataFrame(rows).to_csv(os.path.join(args.out_dir, "nci60_dimensionality.tsv"), sep="\t", index=False)
    per_line.to_csv(os.path.join(args.out_dir, "nci60_global_axis_per_line.tsv"), sep="\t", index=False)
    print(f"\ntables written to {args.out_dir}")


if __name__ == "__main__":
    main()
