#!/usr/bin/env python3
"""Which gene penalties does the NCI-60 MetChange global axis g track?

g is the per-line mean of the standardised MetChange scores (nci60_dimensionality.py,
nci60_global_axis_per_line.tsv). In NCI-60 the line's MEAN GEM penalty explains only 14% of g
with all-genes ranks, and ~0% with GEM-only ranks, yet g keeps 76-88% of the variance and is
the same axis in both (r 0.89). So the LP turns some PATTERN of penalties into a shift of
every metabolite. This script looks for it:

  1. per gene: Pearson r(g, penalty) across the 60 lines, analytic p and BH q, and a
     family-wise threshold: g permuted across lines, max |r| over all genes per permutation,
     95th percentile. (Spearman is reported alongside.)
  2. per GEM subsystem (>= 5 genes): mean r of its genes, against the same permutations, so
     subsystems are tested as units and correlated genes do not inflate the count.
  3. structure: does |r| grow with the number of reactions a gene is in (a gene on many
     routes reaches many metabolites)? Does g line up with one of the penalty matrix's own
     principal components?

Sign: MetChange scores are costs (higher = harder to produce), penalties are high for LOW
expression. r > 0: the line's cost rises with this gene's penalty, i.e. low expression of the
gene makes everything costlier.

  python nci60_g_gene_penalty.py --g <per-line tsv> --pen <penalty csv> --out_dir <dir>
"""

import argparse
import os
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
SCRATCH = "/scratch/users/gsantamaria/test_large_files/metabognn_dev"


def gem_tables(gem_f):
    from cobra.io import read_sbml_model
    m = read_sbml_model(gem_f)
    n_rxn, subs = {}, defaultdict(set)
    for g in m.genes:
        n_rxn[g.id] = len(g.reactions)
        for r in g.reactions:
            if r.subsystem:
                subs[g.id].add(r.subsystem)
    return n_rxn, subs


def symbols(hgnc_f):
    h = pd.read_csv(hgnc_f, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    return dict(zip(h.ensembl_gene_id, h.symbol))


def corr_rows(P, g):
    """Pearson r of every row of P with g."""
    Pc = P - P.mean(1, keepdims=True)
    gc = g - g.mean()
    den = np.sqrt((Pc**2).sum(1) * (gc @ gc))
    with np.errstate(invalid="ignore", divide="ignore"):
        return (Pc @ gc) / den


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--g", required=True, help="nci60_global_axis_per_line.tsv (columns line, g)")
    ap.add_argument("--pen", required=True, help="penalty matrix (GEM genes x lines)")
    ap.add_argument("--gem", default=f"{REPO}/data/GEMs/Human-GEM/model/Human-GEM.xml")
    ap.add_argument("--hgnc", default=f"{REPO}/data/utilities/hgnc_complete_set.txt")
    ap.add_argument("--label", default="", help="tag for the printout, e.g. all-genes ranks")
    ap.add_argument("--n-perm", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out_dir", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    os.makedirs(args.out_dir, exist_ok=True)

    gl = pd.read_csv(args.g, sep="\t").set_index("line")
    pen = pd.read_csv(args.pen, index_col=0)[gl.index]
    pen = pen[pen.std(1) > 0]
    P, g = pen.to_numpy(float), gl.g.to_numpy(float)
    n = len(g)
    print(f"== {args.label}: {P.shape[0]} genes with variable penalty x {n} lines ==")

    r = corr_rows(P, g)
    rho = np.array([stats.spearmanr(p, g)[0] for p in P])
    t = r * np.sqrt((n - 2) / (1 - r**2))
    p = 2 * stats.t.sf(np.abs(t), n - 2)
    q = stats.false_discovery_control(p)

    # family-wise threshold and subsystem null from the same permutations
    n_rxn, subs = gem_tables(args.gem)
    genes = pen.index.to_numpy()
    sub_members = defaultdict(list)
    for i, gid in enumerate(genes):
        for s in subs.get(gid, ()):
            sub_members[s].append(i)
    sub_members = {s: np.array(ix) for s, ix in sub_members.items() if len(ix) >= 5}
    sub_obs = {s: r[ix].mean() for s, ix in sub_members.items()}
    max_null = np.empty(args.n_perm)
    sub_null = {s: np.empty(args.n_perm) for s in sub_members}
    for k in range(args.n_perm):
        rp = corr_rows(P, rng.permutation(g))
        max_null[k] = np.nanmax(np.abs(rp))
        for s, ix in sub_members.items():
            sub_null[s][k] = rp[ix].mean()
    thr = np.quantile(max_null, 0.95)

    sym = symbols(args.hgnc)
    tab = pd.DataFrame({"gene": genes, "symbol": [sym.get(x, x) for x in genes], "r": r, "spearman": rho,
                        "p": p, "q": q, "n_reactions": [n_rxn.get(x, 0) for x in genes],
                        "subsystems": ["; ".join(sorted(subs.get(x, ()))) for x in genes]})
    tab["fwer_sig"] = np.abs(tab.r) >= thr
    tab = tab.sort_values("r")
    tab.to_csv(os.path.join(args.out_dir, "g_vs_gene_penalty.tsv"), sep="\t", index=False, float_format="%.5g")

    print(f"family-wise 95% threshold |r| >= {thr:.3f} (max |r| over genes, {args.n_perm} permutations of g)")
    print(f"genes past it: {tab.fwer_sig.sum()} ({(tab.fwer_sig & (tab.r > 0)).sum()} positive, "
          f"{(tab.fwer_sig & (tab.r < 0)).sum()} negative); BH q < 0.05: {(tab.q < 0.05).sum()}; "
          f"q < 0.20: {(tab.q < 0.2).sum()}")
    print(f"distribution of r: median {np.nanmedian(r):+.3f}, 5th/95th pct {np.nanpercentile(r, 5):+.3f}/"
          f"{np.nanpercentile(r, 95):+.3f}; |r| > 0.4: {(np.abs(r) > 0.4).sum()} genes")
    cols = ["symbol", "r", "spearman", "q", "n_reactions", "subsystems"]
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 70)
    print("\nstrongest positive (low expression -> everything costlier):")
    print(tab.tail(15).iloc[::-1][cols].round(3).to_string(index=False))
    print("\nstrongest negative:")
    print(tab.head(15)[cols].round(3).to_string(index=False))

    srows = []
    for s, ix in sub_members.items():
        nul = sub_null[s]
        srows.append({"subsystem": s, "n_genes": len(ix), "mean_r": sub_obs[s],
                      "p_perm": (1 + np.sum(np.abs(nul) >= abs(sub_obs[s]))) / (args.n_perm + 1)})
    st = pd.DataFrame(srows)
    st["q"] = stats.false_discovery_control(st.p_perm)
    st = st.sort_values("p_perm")
    st.to_csv(os.path.join(args.out_dir, "g_vs_subsystem_penalty.tsv"), sep="\t", index=False, float_format="%.5g")
    print(f"\nsubsystems (>= 5 genes, {len(st)} tested), mean r of their genes vs permuted g; top 15:")
    print(st.head(15).round(4).to_string(index=False))

    rr = stats.spearmanr(np.abs(r), tab.set_index("gene").loc[genes, "n_reactions"])
    print(f"\nspearman(|r|, number of reactions of the gene) {rr[0]:+.3f} (p {rr[1]:.2g})")
    Pz = (P - P.mean(1, keepdims=True)) / P.std(1, keepdims=True)
    u, sv, vt = np.linalg.svd(Pz, full_matrices=False)
    pcs = [abs(np.corrcoef(vt[k], g)[0, 1]) for k in range(10)]
    frac = sv[:10] ** 2 / (sv**2).sum()
    print("|corr(g, penalty PC k)|, k = 1..10 (variance share of the PC):")
    print("  " + "  ".join(f"PC{k + 1} {c:.2f} ({f:.0%})" for k, (c, f) in enumerate(zip(pcs, frac))))
    print(f"\nwritten {args.out_dir}/g_vs_gene_penalty.tsv and g_vs_subsystem_penalty.tsv")


if __name__ == "__main__":
    main()
