#!/usr/bin/env python3
"""Audit of finding B (report 10, sections 11.4 and 12) with the checks that undid finding A (report 13).

Finding B, as frozen in report 10, 11.4: for the 28 PRISM compounds with an inhibited target in a Human-GEM
nucleotide / purine / pyrimidine / folate subsystem (excluding ^PDE|^TXNRD|^XDH|^GCK$|^HK1$|^EEF2$), the
between-cell difference in the MetChange `dntp_endpoints` (`all`) score tracks the between-cell difference in
PRISM AUC: per cell pair, Spearman across drugs; reported mean r +0.291, 10/10 pairs positive, complement about
-0.05, expression carries none of it (retention 104%).

Finding A fell because the relative statistic was carried by something other than the named pathway. The same
questions here, for the matched drugs:

  0. reconstruction   the per-drug `dntp_endpoints` score rebuilt from set_member_values.npz must reproduce the
                      reported numbers, or nothing below means anything;
  1. random sets      does ANY metabolite set of the same size give the same association for these 28 drugs?
                      Null: random sets drawn from the 1,138 features stored in the npz (every member of a
                      curated set; the npz keeps no others), scored exactly like dntp_endpoints;
  2. the global axis  does the drug's g (per-perturbation mean over ALL features, colmean_z) carry it? Both g
                      alone as the predictor, and dntp partial on g;
  3. responsiveness   partial on the between-cell difference in log1p(max n_sig): a sensitive line may simply
                      respond more, transcriptionally;
  4. absolute         the same test on sign_mean (uncentred) instead of z (relative to each perturbation's mean).

Prediction direction throughout: POSITIVE (report 10, 7.4).

  python scripts/mc_phenotype_assoc/prism_b_audit.py [--scores-root DIR] [--n-random 1000]
"""

import argparse
import itertools
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import prism_differential as pdiff  # noqa: E402

SCRATCH = "/scratch/users/gsantamaria/test_large_files/metabognn_dev/results/mc_phenotype_assoc"
CELLS = ["A375", "A549", "HT29", "MCF7", "PC3"]
NUC = "nucleotide|purine|pyrimidine|folate"
EXC = r"^PDE|^TXNRD|^XDH|^GCK$|^HK1$|^EEF2$"


def select_28(pheno, targets_f, nodes_f):
    """Exactly prism_differential.py's target selection with the report 10, 11.4 flags."""
    import re
    g2s = pdiff.gem_gene_subsystems(nodes_f)
    dte = pdiff.drug_target_effects(targets_f)
    sub_re, exc_re = re.compile(NUC, re.I), re.compile(EXC)
    sel = set()
    for d in pheno:
        for gene, eff in dte.get(d.lower(), {}).items():
            subs = g2s.get(gene)
            if subs and any(sub_re.search(x) for x in subs) and eff == "inh" and not exc_re.search(gene):
                sel.add(d)
                break
    return sel


class Cell:
    """Per-perturbation values of one cell line, with drug-level averaging."""

    def __init__(self, path):
        z = np.load(path, allow_pickle=True)
        self.feat = {f: i for i, f in enumerate(z["features"])}
        self.col_drug = z["col_drug"]
        self.drugs = np.array(sorted(set(self.col_drug) - {""}))
        di = {d: i for i, d in enumerate(self.drugs)}
        rows = np.array([di.get(d, -1) for d in self.col_drug])
        ok = rows >= 0
        A = np.zeros((len(self.drugs), len(self.col_drug)))
        A[rows[ok], np.flatnonzero(ok)] = 1.0
        self.avg = A / A.sum(1, keepdims=True)              # drug x perturbation, mean over a drug's columns
        self.cells_z = z["cells_z"].astype(np.float64)
        self.mean_z, self.sd_z = z["colmean_z"].astype(np.float64), z["colsd_z"].astype(np.float64)
        self.cells_sign = z["cells_sign_mean"].astype(np.float64)
        nsig = pd.Series(z["col_nsig"]).groupby(self.col_drug).max()
        self.nsig = nsig.reindex(self.drugs).to_numpy(float)

    def drug_mean(self, per_pert):
        v = np.where(np.isfinite(per_pert), per_pert, 0.0)
        w = np.isfinite(per_pert).astype(float)
        num, den = self.avg @ v, self.avg @ w
        with np.errstate(invalid="ignore", divide="ignore"):
            return num / den

    def score(self, rows, stat="z"):
        """Set score per drug, as mc_phenotype_assoc.score_sets + per_drug: member mean, z-standardised per
        perturbation for `z`, raw for sign_mean, then the mean over the drug's perturbations."""
        if stat == "z":
            v = np.nanmean(self.cells_z[rows], 0)
            v = (v - self.mean_z) / np.where(self.sd_z > 0, self.sd_z, np.nan)
        else:
            v = np.nanmean(self.cells_sign[rows], 0)
        return pd.Series(self.drug_mean(v), index=self.drugs)

    def g(self):
        return pd.Series(self.drug_mean(self.mean_z), index=self.drugs)


def partial_spearman(x, y, z):
    """Spearman of x and y with z (one or more columns) partialled out, on ranks."""
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    Z = np.column_stack([np.ones(len(x))] + [stats.rankdata(c) for c in np.atleast_2d(z).reshape(-1, len(x))])
    res = lambda a: a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0]
    return np.corrcoef(res(rx), res(ry))[0, 1]


def pair_stats(scores, auc, drugs, cond=None):
    """Per cell pair, Spearman across `drugs` of (score_X - score_Y) vs (AUC_X - AUC_Y); cond: dict cell ->
    Series, partialled out as its own between-cell difference."""
    out = {}
    for a, b in itertools.combinations(CELLS, 2):
        d = [x for x in drugs if all(np.isfinite(v) for v in (scores[a].get(x, np.nan), scores[b].get(x, np.nan),
                                                                 auc[a].get(x, np.nan), auc[b].get(x, np.nan)))]
        dS = np.array([scores[a][x] - scores[b][x] for x in d])
        dP = np.array([auc[a][x] - auc[b][x] for x in d])
        if cond is None:
            out[(a, b)] = stats.spearmanr(dS, dP)[0]
        else:
            C = np.vstack([np.array([c[a][x] - c[b][x] for x in d]) for c in cond])
            out[(a, b)] = partial_spearman(dS, dP, C)
    return pd.Series(out)


def summarise(name, matched, comp):
    diff = matched - comp
    w = stats.wilcoxon(diff, alternative="greater")[1] if np.any(diff != 0) else np.nan
    return {"test": name, "mean_r_matched": matched.mean(), "pairs_matched_pos": int((matched > 0).sum()),
            "mean_r_complement": comp.mean(), "pairs_matched_gt_comp": int((diff > 0).sum()),
            "wilcoxon_p": w}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores-root", default=SCRATCH)
    ap.add_argument("--phenotype", default=os.path.join(SCRATCH, "phenotypes_ALL", "prism_viability.tsv"))
    ap.add_argument("--targets", default=os.path.join(REPO, "data", "drug_targets", "combined", "drug_targets.tsv"))
    ap.add_argument("--nodes", default=os.path.join(REPO, "data", "networks", "combined", "nodes.tsv"))
    ap.add_argument("--sets", default=os.path.join(SCRATCH, "metabolite_sets", "metabolite_sets.tsv"))
    ap.add_argument("--n-random", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default=os.path.join(SCRATCH, "cross_cell", "prism_b_audit.tsv"))
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    pheno, _ = pdiff.read_phenotype(args.phenotype, "auc")
    auc = {c: pd.Series({d: v[c] for d, v in pheno.items() if c in v}) for c in CELLS}
    matched = select_28(pheno, args.targets, args.nodes)
    print(f"matched drugs: {len(matched)}")

    cells = {c: Cell(os.path.join(args.scores_root, c, "prism_viability", "set_member_values.npz")) for c in CELLS}
    common = set.intersection(*[set(cells[c].drugs) for c in CELLS]) & set(pheno)
    match = sorted(matched & common)
    comp = sorted(common - matched)
    print(f"with scores in all five cells: matched {len(match)}, complement {len(comp)}")

    sets = pd.read_csv(args.sets, sep="\t")
    members = sets[(sets.set == "dntp_endpoints") & (sets.variant == "all")].members.iloc[0].split(",")
    rows = [cells["A549"].feat[m] for m in members if m in cells["A549"].feat]
    assert all(all(m in cells[c].feat for m in members if m in cells["A549"].feat) for c in CELLS)
    print(f"dntp_endpoints/all: {len(rows)} members in the matrix")

    rows_out = []
    # 0. reconstruction, against per_drug_scores.tsv
    dntp = {c: cells[c].score(rows, "z") for c in CELLS}
    ref = {}
    for c in CELLS:
        p = pd.read_csv(os.path.join(args.scores_root, c, "prism_viability", "per_drug_scores.tsv"), sep="\t")
        ref[c] = p[(p.set == "dntp_endpoints") & (p.variant == "all")].set_index("drug").z
    dev = max(float((dntp[c].reindex(ref[c].index) - ref[c]).abs().max()) for c in CELLS)
    print(f"reconstruction vs per_drug_scores.tsv: max |difference| {dev:.2e}")
    m0, c0 = pair_stats(dntp, auc, match), pair_stats(dntp, auc, comp)
    rows_out.append(summarise("0. dntp_endpoints z (reported: +0.291, 10/10)", m0, c0))
    print("\nper cell pair, matched:", m0.round(3).to_dict())

    # 2. the global axis
    g = {c: cells[c].g() for c in CELLS}
    rows_out.append(summarise("2a. g alone (drug's mean over ALL features)", pair_stats(g, auc, match), pair_stats(g, auc, comp)))
    rows_out.append(summarise("2b. dntp_endpoints z | g", pair_stats(dntp, auc, match, [g]), pair_stats(dntp, auc, comp, [g])))

    # 3. responsiveness
    ns = {c: pd.Series(np.log1p(cells[c].nsig), index=cells[c].drugs) for c in CELLS}
    rows_out.append(summarise("3a. log1p(n_sig) alone", pair_stats(ns, auc, match), pair_stats(ns, auc, comp)))
    rows_out.append(summarise("3b. dntp_endpoints z | log1p(n_sig)", pair_stats(dntp, auc, match, [ns]), pair_stats(dntp, auc, comp, [ns])))
    rows_out.append(summarise("3c. dntp_endpoints z | g, log1p(n_sig)", pair_stats(dntp, auc, match, [g, ns]), pair_stats(dntp, auc, comp, [g, ns])))

    # 4. absolute statistic
    dntp_sign = {c: cells[c].score(rows, "sign") for c in CELLS}
    rows_out.append(summarise("4. dntp_endpoints sign_mean (uncentred)", pair_stats(dntp_sign, auc, match), pair_stats(dntp_sign, auc, comp)))

    res = pd.DataFrame(rows_out)
    pd.set_option("display.width", 200)
    print("\n" + res.round(4).to_string(index=False))

    # 1. random sets of the same size, scored identically, matched drugs only (the observed value is m0.mean())
    pool = np.arange(len(cells["A549"].feat))
    null_m, null_diff = [], []
    for k in range(args.n_random):
        rs = rng.choice(pool, len(rows), replace=False)
        sc = {c: cells[c].score(rs, "z") for c in CELLS}
        mm, cc = pair_stats(sc, auc, match), pair_stats(sc, auc, comp)
        null_m.append(mm.mean()); null_diff.append((mm - cc).mean())
    null_m, null_diff = np.array(null_m), np.array(null_diff)
    obs_m, obs_d = m0.mean(), (m0 - c0).mean()
    print(f"\n1. random metabolite sets of size {len(rows)} (n = {args.n_random}), matched drugs:")
    print(f"   mean r over pairs: observed {obs_m:+.3f}; random median {np.median(null_m):+.3f}, "
          f"90th pct {np.percentile(null_m, 90):+.3f}, 99th {np.percentile(null_m, 99):+.3f}; "
          f"fraction of random sets >= observed: {np.mean(null_m >= obs_m):.3f}")
    print(f"   matched minus complement: observed {obs_d:+.3f}; random median {np.median(null_diff):+.3f}; "
          f"fraction >= observed: {np.mean(null_diff >= obs_d):.3f}")
    print(f"   random sets with mean r > 0 for the matched drugs: {np.mean(null_m > 0):.1%}")

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    res.to_csv(args.out, sep="\t", index=False, float_format="%.5g")
    pd.DataFrame({"random_mean_r_matched": null_m, "random_matched_minus_complement": null_diff}).to_csv(
        args.out.replace(".tsv", "_random_null.tsv"), sep="\t", index=False, float_format="%.5g")
    print(f"\nwritten {args.out}")


if __name__ == "__main__":
    main()
