#!/usr/bin/env python3
"""Do MetChange and METAFlux agree with themselves across two RNA-seq datasets of the same cell lines?

CellMiner (NCI) and DepMap (Broad CCLE) are two independent RNA-seq measurements of the NCI-60 lines. A
method's output that reflects the cells' biology should come out similar whichever measurement it is computed
from; a part that changes between the two is measurement noise amplified by the method. This is criterion 2
of STATUS open item k, and it needs no flux data, so it is not limited by S5's 11 lines.

For every feature (a metabolite for MetChange, a reaction for METAFlux, a gene for expression), the Spearman
correlation ACROSS THE SHARED CELL LINES between the CellMiner-based and the DepMap-based value. Reported per
comparison: the median over features, its quartiles, and the fraction of features above 0.5 and below 0.

Comparisons:
  expression (GEM genes)                 the ceiling: how well the two measurements themselves agree
  MetChange, rank / GEM-only rank        raw, and after removing the global axis g (each source's own g,
                                         fitted on the shared lines) - g is ~88% of each metabolite's
                                         variance, so the raw agreement is mostly g's agreement
  g itself, and METAFlux's biomass       one number each: the agreement of the per-line global quantity
  METAFlux (R package, cell_medium)      all reactions that vary in both sources
and, for the two methods, the 26 S5 exchange features (MetChange [e] species, METAFlux exchange reactions),
on all shared lines and on the 11 flux lines (report 13 §16: METAFlux 0.09 there).

  python nci60_source_agreement.py [--out_dir DIR]
"""

import argparse
import os

import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
DATA = os.path.join(REPO, "data", "validation", "human1_nci60")
RES = "/scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_phenotype_assoc/NCI60_CORE"
FLUX_LINES = ["CO:HT29", "LC:HOP-62", "RE:786-0", "ME:MALME-3M", "RE:UO-31", "BR:HS 578T", "LC:HOP-92",
              "LC:NCI-H226", "BR:MDA-MB-231", "LE:RPMI-8226", "LE:SR"]


def load(path):
    m = pd.read_csv(path, index_col=0)
    return m.apply(pd.to_numeric, errors="coerce")


def usable(a, b, lines):
    """Rows finite and non-constant on `lines` in both matrices."""
    rows = a.index.intersection(b.index)
    A, B = a.loc[rows, lines], b.loc[rows, lines]
    ok = np.isfinite(A).all(1) & np.isfinite(B).all(1) & (A.std(1) > 1e-12) & (B.std(1) > 1e-12)
    return A[ok], B[ok]


def row_spearman(A, B):
    ra = A.rank(axis=1).to_numpy(float)
    rb = B.rank(axis=1).to_numpy(float)
    ra -= ra.mean(1, keepdims=True)
    rb -= rb.mean(1, keepdims=True)
    return pd.Series((ra * rb).sum(1) / np.sqrt((ra**2).sum(1) * (rb**2).sum(1)), index=A.index)


def remove_g(M):
    """Standardise each feature across the given lines, g = per-line mean, regress every feature on g."""
    X = M.to_numpy(float)
    Z = (X - X.mean(1, keepdims=True)) / X.std(1, keepdims=True)
    g = Z.mean(0)
    gc = g - g.mean()
    b = Z @ gc / (gc @ gc)
    return pd.DataFrame(Z - np.outer(b, gc), index=M.index, columns=M.columns), pd.Series(g, index=M.columns)


def summary(name, r, lines):
    r = r.dropna()
    return {"comparison": name, "n_lines": len(lines), "n_features": len(r), "median_r": r.median(),
            "q25": r.quantile(0.25), "q75": r.quantile(0.75), "frac_above_0.5": (r > 0.5).mean(),
            "frac_below_0": (r < 0).mean()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mc_cellminer", default=f"{RES}/metchange/rank/nci60_expr_ensembl_rank_metChange_rpmi_medium.csv")
    ap.add_argument("--mc_depmap", default=f"{RES}/metchange/rank_depmap/nci60_depmap_expr_ensembl_rank_metChange_rpmi_medium.csv")
    ap.add_argument("--mcg_cellminer", default=f"{RES}/metchange/rank_gemonly/nci60_expr_ensembl_rank_gemonly_metChange_rpmi_medium.csv")
    ap.add_argument("--mcg_depmap", default=f"{RES}/metchange/rank_gemonly_depmap/nci60_depmap_expr_ensembl_rank_gemonly_metChange_rpmi_medium.csv")
    ap.add_argument("--mf_cellminer", default=f"{RES}/metaflux_R/nci60_metaflux_R_cell_medium_flux.csv")
    ap.add_argument("--mf_depmap", default=f"{RES}/metaflux_R_depmap/nci60_depmap_metaflux_R_cell_medium_flux.csv")
    ap.add_argument("--expr_cellminer", default=f"{DATA}/nci60_expr_ensembl.csv")
    ap.add_argument("--expr_depmap", default=f"{DATA}/nci60_depmap_expr_ensembl.csv")
    ap.add_argument("--gem_genes", default=os.path.join(REPO, "data", "GEMs", "Human-GEM", "model", "genes.tsv"))
    ap.add_argument("--exchange_map", default=f"{DATA}/s5_exchange_map.tsv")
    ap.add_argument("--out_dir", default=f"{RES}/source_agreement")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    for f in [args.mc_cellminer, args.mc_depmap, args.mcg_cellminer, args.mcg_depmap]:
        print(f"{os.path.basename(f)}: modified {pd.Timestamp(os.path.getmtime(f), unit='s'):%Y-%m-%d %H:%M}")
    qars_cm = "ENSG00000172053" in set(pd.read_csv(args.expr_cellminer, usecols=[0]).iloc[:, 0])
    print("NOTE: the CellMiner MetChange runs predate the QARS1 fix (2026-12-01 20:29) if modified before it; "
          "QARS1 is one gene of ~2,800, and the comparison is rerun after the fix.\n" if qars_cm else "")

    mc = {"rank": (load(args.mc_cellminer), load(args.mc_depmap)),
          "rank_gemonly": (load(args.mcg_cellminer), load(args.mcg_depmap))}
    mf_c, mf_d = load(args.mf_cellminer), load(args.mf_depmap)
    ex_c, ex_d = load(args.expr_cellminer), load(args.expr_depmap)
    lines = [l for l in mc["rank"][1].columns if l in mc["rank"][0].columns and l in mf_c.columns
             and l in mf_d.columns and l in ex_c.columns]
    flux_lines = [l for l in FLUX_LINES if l in lines]
    print(f"shared lines: {len(lines)} (flux lines among them: {len(flux_lines)})")
    xmap = pd.read_csv(args.exchange_map, sep="\t").dropna(subset=["mam_id_e"])

    rows, per_feature = [], {}

    gem = set(pd.read_csv(args.gem_genes, sep="\t", dtype=str, on_bad_lines="skip").genes)
    A, B = usable(ex_c.loc[ex_c.index.isin(gem)], ex_d, lines)
    r = row_spearman(A, B)
    rows.append(summary("expression, GEM genes (the ceiling)", r, lines))
    expressed = (A.mean(1) > 1) & (B.mean(1) > 1)
    rows.append(summary("expression, GEM genes expressed in both (mean log > 1)", r[expressed], lines))
    per_feature["expression_gem"] = r

    g_rows = []
    for tag, (c, d) in mc.items():
        A, B = usable(c, d, lines)
        r = row_spearman(A, B)
        rows.append(summary(f"MetChange {tag}, raw", r, lines))
        Ar, gA = remove_g(A)
        Br, gB = remove_g(B)
        rr = row_spearman(Ar, Br)
        rows.append(summary(f"MetChange {tag}, g removed", rr, lines))
        per_feature[f"metchange_{tag}_raw"], per_feature[f"metchange_{tag}_g_removed"] = r, rr
        g_rows.append({"quantity": f"MetChange {tag}: g (per-line global axis)",
                       "spearman": stats.spearmanr(gA, gB)[0], "n_lines": len(lines)})
        ex_e = [m for m in xmap.mam_id_e if m in A.index]
        rows.append(summary(f"MetChange {tag}, g removed, 26 exchange [e] species", rr.loc[ex_e], lines))
        Af, Bf = usable(c, d, flux_lines)
        rows.append(summary(f"MetChange {tag}, g removed (fitted on 49 lines), 26 [e] species, 11 flux lines",
                            row_spearman(Ar.loc[ex_e, flux_lines], Br.loc[ex_e, flux_lines]), flux_lines))

    A, B = usable(mf_c, mf_d, lines)
    r = row_spearman(A, B)
    rows.append(summary("METAFlux, all varying reactions", r, lines))
    per_feature["metaflux"] = r
    ex_r = [x for x in xmap.s5_id if x in A.index]
    rows.append(summary("METAFlux, 26 S5 exchange reactions", r.loc[ex_r], lines))
    Af, Bf = usable(mf_c.loc[ex_r], mf_d.loc[ex_r], flux_lines)
    rows.append(summary("METAFlux, 26 S5 exchange reactions, 11 flux lines (report 13: 0.09)",
                        row_spearman(Af, Bf), flux_lines))
    g_rows.append({"quantity": "METAFlux: biomass flux", "n_lines": len(lines),
                   "spearman": stats.spearmanr(mf_c.loc["biomass_human", lines], mf_d.loc["biomass_human", lines])[0]})

    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(args.out_dir, "source_agreement.tsv"), sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(g_rows).to_csv(os.path.join(args.out_dir, "source_agreement_global.tsv"), sep="\t", index=False,
                                float_format="%.4g")
    pd.DataFrame(per_feature).to_csv(os.path.join(args.out_dir, "source_agreement_per_feature.tsv"), sep="\t",
                                     float_format="%.4g")
    pd.set_option("display.width", 220)
    pd.set_option("display.max_colwidth", 80)
    print(res.round(3).to_string(index=False))
    print("\n" + pd.DataFrame(g_rows).round(3).to_string(index=False))
    print(f"\nwritten {args.out_dir}/source_agreement*.tsv")


if __name__ == "__main__":
    main()
