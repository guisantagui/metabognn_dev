#!/usr/bin/env python3
"""Re-audit of the Naia ATP result (report 09 section 9) with the checks that undid finding A (report 13).

Report 09 section 9: HepG2 MetChange labels separate the drugs that lower ATP in SH-SY5Y cells
(ATP_down, 25) from inactive ones (226) through glycolysis (`glycolysis cyto` z, AUROC 0.265).
Report 13 then showed that the analogous MMP result was a property of the INACTIVE reference
group. This script asks the same questions of the Naia result, on one arm at a time (an
mc_phenotype_assoc.py output directory run with --mode value --mode sign --mode abs and the
contrasts ATP_down:inactive, ATP_up:inactive, ATP_down:ATP_up).

CRITERIA, written 2026-12-15 before any of this was run. The headline is `glycolysis cyto`,
statistic z, on the g-removed labels (metchange/rank_gresid). The result stands only if all hold:
  R1  which group deviates: in the one-sample tests ATP_down differs from zero, and the inactive
      group does not carry the contrast alone.
  R2  reference-group test: ATP_up vs inactive does NOT give the same shift as ATP_down vs
      inactive, and ATP_down vs ATP_up differs (permutation p < 0.05, adjusted model).
  R3  the ATP_down vs inactive difference survives adjustment for timepoint, expression
      responsiveness and the measured cytotoxicity z-score (permutation p < 0.05).
  R4  the contrast beats size-matched random metabolite sets (random_set_p < 0.05).
The other audited sets are reported for context, with BH q within each contrast and model.

Three outputs, all restricted to the audited sets:

  <prefix>_drug_level.tsv   per-group one-sample tests against the null value and the three
                            contrasts, copied from the arm's onesample_results.tsv and
                            set_results.tsv (drug level, as reports 09 and 13 section 3-4).
  <prefix>_strata.tsv       perturbation level: per group and stratum (all, responsive,
                            non-responsive, each timepoint, and timepoint x responsiveness;
                            the last added 2026-12-15 after the first run), the median set score and a
                            Wilcoxon test against zero (report 13 section 5, there ad hoc).
  <prefix>_adjusted.tsv     per contrast A vs B, the weighted regression of
                            mmp_energy_stratified.py (every drug counts once, drug-level
                            permutation p), with three covariate sets:
                              unadj    none
                              adj      timepoint dummies + log1p(n_sig_expr) + [n_sig_expr > 0]
                              adj_cyt  the same + the drug's measured cytotoxicity z-score
                            diff > 0 = A higher (harder to produce, for MetChange).

Responsiveness is n_sig of the EXPRESSION labels, so it is defined independently of the arm.

  python naia_reaudit.py --arm-dir <assoc out dir> --sets <sets tsv> [--gene-sets] \
      --phenotype <naia_atp.tsv> --nsig-ref <expr fit_info_nsig.csv> \
      [--g-labels <g_labels.csv>] --out-prefix <dir/name>
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mmp_energy_stratified import bh, contrast_test, set_scores  # noqa: E402

# Fixed before the run: the sets and variants report 09 section 9 quoted, plus the endpoint,
# TCA-endpoint and adenylate sets of report 13 section 20.
AUDIT_METABOLITE = [
    ("glycolysis", "cyto"), ("glycolysis_endpoints", "all"), ("ppp", "all"), ("pyruvate", "cyto"),
    ("tca", "cyto"), ("tca_endpoints", "all_nohub"), ("oxphos", "mito"), ("energy_currency", "all"),
    ("adenylates", "all"), ("redox_couples", "all"),
]
AUDIT_GENE = ["glycolysis", "ppp", "pyruvate", "tca", "oxphos"]
GROUPS = ["ATP_down", "ATP_up", "inactive"]
CONTRASTS = [("ATP_down", "inactive"), ("ATP_up", "inactive"), ("ATP_down", "ATP_up")]
STATS = ["z", "median_raw", "sign_mean", "tz_mean"]


def drug_level(arm_dir, wanted, stats):
    """One-sample rows and contrast rows of the audited sets, side by side in long format."""
    keys = pd.DataFrame(wanted, columns=["set", "variant"])
    one = pd.read_csv(f"{arm_dir}/onesample_results.tsv", sep="\t")
    one = one[one.statistic.isin(stats) & one.group.isin(GROUPS)].merge(keys, on=["set", "variant"])
    one = one[["set", "variant", "statistic", "group", "n_drugs", "median", "wilcoxon_p", "random_set_p"]]
    one.insert(0, "kind", "onesample")
    one = one.rename(columns={"group": "group_or_contrast", "n_drugs": "n", "median": "value",
                              "wilcoxon_p": "p"})
    con = pd.read_csv(f"{arm_dir}/set_results.tsv", sep="\t")
    con = con[con.statistic.isin(stats)].merge(keys, on=["set", "variant"])
    con = con.assign(n=con.n_case.astype(str) + "/" + con.n_control.astype(str))
    con = con[["set", "variant", "statistic", "contrast", "n", "group_auroc", "mannwhitney_p", "random_set_p"]]
    con.insert(0, "kind", "contrast_auroc")
    con = con.rename(columns={"contrast": "group_or_contrast", "group_auroc": "value", "mannwhitney_p": "p"})
    return pd.concat([one, con], ignore_index=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm-dir", required=True)
    ap.add_argument("--sets", required=True)
    ap.add_argument("--gene-sets", action="store_true", help="--sets is gene_sets.tsv (variant 'gene')")
    ap.add_argument("--phenotype", required=True)
    ap.add_argument("--nsig-ref", required=True, help="fit_info_nsig.csv of the expression labels")
    ap.add_argument("--g-labels", default=None, help="g_labels.csv from limma_DE.R --regress_g")
    ap.add_argument("--n-perm", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_prefix)), exist_ok=True)

    npz = np.load(f"{args.arm_dir}/set_member_values.npz", allow_pickle=True)
    stats = [s for s in STATS if "cells_" + s in npz.files]
    wanted = [(s, "gene") for s in AUDIT_GENE] if args.gene_sets else AUDIT_METABOLITE

    # 1. drug level
    dl = drug_level(args.arm_dir, wanted, stats)
    dl.to_csv(args.out_prefix + "_drug_level.tsv", sep="\t", index=False, float_format="%.5g")

    # perturbation-level scores and metadata
    sets_df = pd.read_csv(args.sets, sep="\t")
    sets = []
    for name, variant in wanted:
        r = sets_df[(sets_df.set == name) & (sets_df.variant == variant)]
        if len(r):
            sets.append((name, variant, str(r.members.iloc[0]).split(",")))
        else:
            print(f"  {name}/{variant}: not in the sets file")
    scores = set_scores(npz, sets, stats)

    ph = pd.read_csv(args.phenotype, sep="\t").drop_duplicates("drug").set_index("drug")
    meta = pd.DataFrame({"perturbation": npz["columns"], "drug": npz["col_drug"]})
    meta["group"] = meta.drug.map(ph.group)
    meta["z_cytotox"] = meta.drug.map(ph.z_cytotox).astype(float)
    meta["time"] = meta.perturbation.str.extract(r"_([\d.]+) ?h$")[0].astype(float)
    meta["nsig_expr"] = meta.perturbation.map(pd.read_csv(args.nsig_ref, index_col=0)["n_sig"])
    if args.g_labels:
        g = pd.read_csv(args.g_labels, index_col=0)["dg"]
        scores[("g", "global_axis", "dg")] = meta.perturbation.map(g).to_numpy(float)

    keep = meta.group.isin(GROUPS) & meta.nsig_expr.notna() & meta.time.notna()
    print(f"{int(keep.sum())} perturbations of {meta[keep].drug.nunique()} drugs kept "
          f"({int((meta.group.isin(GROUPS) & ~keep).sum())} dropped: no expression n_sig or timepoint)")
    idx = np.flatnonzero(keep.to_numpy())
    meta = meta[keep].reset_index(drop=True)
    meta["resp"] = meta.nsig_expr > 0
    meta["w"] = 1.0 / meta.groupby("drug").drug.transform("size")
    times = sorted(meta.time.unique())

    print("\ndrugs / perturbations / share responsive / cytotoxicity z (median), per group:")
    for gname in GROUPS:
        m = meta[meta.group == gname]
        d = m.drop_duplicates("drug")
        print(f"  {gname:9s} {len(d):4d} drugs  {len(m):5d} perturbations  responsive {m.resp.mean():.2f}  "
              f"z_cytotox {d.z_cytotox.median():+.2f}  " +
              "  ".join(f"{t:g}h:{int((m.time == t).sum())}" for t in times))

    # 2. strata
    strata = [("all", np.ones(len(meta), bool)), ("responsive", meta.resp.to_numpy()),
              ("non_responsive", (~meta.resp).to_numpy())] + \
             [(f"{t:g}h", (meta.time == t).to_numpy()) for t in times] + \
             [(f"{t:g}h_{r}", ((meta.time == t) & (meta.resp == (r == "responsive"))).to_numpy())
              for t in times for r in ("responsive", "non_responsive")]
    rows = []
    for (name, variant, st), v in scores.items():
        y = v[idx]
        for gname in GROUPS:
            in_g = (meta.group == gname).to_numpy()
            for sname, smask in strata:
                sel = in_g & smask & np.isfinite(y)
                x = y[sel]
                p = wilcoxon(x).pvalue if (len(x) >= 6 and np.any(x != 0)) else np.nan
                rows.append({"set": name, "variant": variant, "statistic": st, "group": gname,
                             "stratum": sname, "n_perturbations": int(sel.sum()),
                             "n_drugs": int(meta.drug[sel].nunique()),
                             "median": np.median(x) if len(x) else np.nan, "wilcoxon_p": p})
    pd.DataFrame(rows).to_csv(args.out_prefix + "_strata.tsv", sep="\t", index=False, float_format="%.5g")

    # 3. adjusted contrasts
    tdum = np.column_stack([(meta.time == t).to_numpy(float) for t in times[1:]]) if len(times) > 1 \
        else np.empty((len(meta), 0))
    base = np.column_stack([tdum, np.log1p(meta.nsig_expr), meta.resp.astype(float)])
    cyt = meta.z_cytotox.to_numpy(float)
    rows = []
    for (name, variant, st), v in scores.items():
        y_all = v[idx]
        for a, b in CONTRASTS:
            sel = meta.group.isin([a, b]).to_numpy() & np.isfinite(cyt)
            is_a = (meta.group[sel] == a).to_numpy(float)
            drug, w = meta.drug[sel].to_numpy(), meta.w[sel].to_numpy()
            r1 = contrast_test(y_all[sel], is_a, base[sel], drug, w, args.n_perm, rng)
            r2 = contrast_test(y_all[sel], is_a, np.column_stack([base[sel], cyt[sel]]), drug, w,
                               args.n_perm, rng)
            rows.append({"contrast": f"{a}_vs_{b}", "set": name, "variant": variant, "statistic": st,
                         "n_drugs_a": r1[4], "n_drugs_b": r1[5],
                         "diff_unadj": r1[0], "p_unadj": r1[1], "diff_adj": r1[2], "p_adj": r1[3],
                         "diff_adj_cyt": r2[2], "p_adj_cyt": r2[3]})
    out = pd.DataFrame(rows)
    for col in ("p_unadj", "p_adj", "p_adj_cyt"):
        q = col.replace("p_", "q_")
        out[q] = np.nan
        for (c, st), d in out.groupby(["contrast", "statistic"]):
            out.loc[d.index, q] = bh(d[col])
    out.to_csv(args.out_prefix + "_adjusted.tsv", sep="\t", index=False, float_format="%.5g")

    pd.set_option("display.width", 250)
    z = out[out.statistic.isin(["z", "dg"])]
    for c in [f"{a}_vs_{b}" for a, b in CONTRASTS]:
        d = z[z.contrast == c]
        print(f"\n=== {c} (drugs {d.n_drugs_a.iloc[0]} vs {d.n_drugs_b.iloc[0]}), statistic z; "
              "diff > 0 = first group higher ===")
        print(d[["set", "variant", "diff_unadj", "p_unadj", "diff_adj", "p_adj", "q_adj",
                 "diff_adj_cyt", "p_adj_cyt", "q_adj_cyt"]].round(4).to_string(index=False))
    print(f"\nwritten {args.out_prefix}_{{drug_level,strata,adjusted}}.tsv")


if __name__ == "__main__":
    sys.exit(main())
