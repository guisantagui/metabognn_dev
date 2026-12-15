#!/usr/bin/env python3
"""Planted-signal power check of the primary test of the genetic positive control
(STATUS item l). Added 2026-12-14 AFTER the code smoke test had shown the primary
statistics (see the disclosure in STATUS); it changes no decision rule, it only
measures what effect size the primary test can detect.

Uses the real primary data (CRISPR non-landmark knockouts, labels
metchange/rank_gresid_qcpass, sets hop 0 and hop 1-2) and the same statistic as
positive_control_test.py (z from p, gene-averaged rows, usable rows, double-centring
over all knockout rows of the line, D = mean_E mean(Z'[E, S_E]), pooled over lines,
null by permuting set assignment within each line).

Planting: in each replicate a random fraction `frac` of each line's stratum
knockouts is "affected", and delta (z units) is added to Z[E, S_E] for those E,
before |.| and centring:
  same_sign    +delta for every affected knockout (the expected direction)
  random_sign  +delta or -delta at random per affected knockout (compensation in
               some knockouts, loss in others: the case the unsigned test is for)
Each replicate is tested with both statistics. Power = share of replicates with
pooled p < --alpha (default 0.0125: the first Holm step over 4 tests, i.e. what the
best primary must reach). delta = 0 is the observed data itself (no randomness, so every
replicate is identical); the permutation test is exact by construction, so no separate
false-positive check is needed.

For scale, the output also reports per line the SD of Z over all cells and the SD
of the knockout-level own-set means mean(Z'[E, S_E]) under no planting.

Outputs (--out_dir, default <scratch>/results/mc_genepert_assoc/power_check/):
  power.tsv        hop, scenario, frac, delta, stat, n_rep, power, median p, mean D
  replicates.tsv   one row per replicate
  scale.tsv        per line and hop: knockouts, SD of Z, SD of own-set means
  power.png        power curves
  README.txt
"""
import argparse
import os
import sys
import zlib
from datetime import date

import numpy as np
import pandas as pd
from scipy import stats

DEFAULT_PROJ = "/home/users/gsantamaria/projects/metabognn_dev"
DEFAULT_SCRATCH = "/scratch/users/gsantamaria/test_large_files/metabognn_dev"

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--proj_dir", default=DEFAULT_PROJ)
ap.add_argument("--scratch_dir", default=DEFAULT_SCRATCH)
ap.add_argument("--set", default="crispr")
ap.add_argument("--labels", default="metchange/rank_gresid_qcpass")
ap.add_argument("--hops", default="0,12")
ap.add_argument("--deltas", default="0,0.01,0.02,0.03,0.05,0.075,0.1,0.15,0.2,0.3")
ap.add_argument("--fracs", default="1.0,0.25,0.1")
ap.add_argument("--n_rep", type=int, default=20)
ap.add_argument("--n_perm", type=int, default=1000)
ap.add_argument("--alpha", type=float, default=0.0125)
ap.add_argument("--p_floor", type=float, default=1e-300)
ap.add_argument("--min_set", type=int, default=2)
ap.add_argument("--min_knockouts", type=int, default=10)
ap.add_argument("--seed", type=int, default=20261214)
ap.add_argument("--out_dir", default=None)
args = ap.parse_args()
out_dir = args.out_dir or os.path.join(args.scratch_dir, "results/mc_genepert_assoc/power_check")
os.makedirs(out_dir, exist_ok=True)
SETS_DIR = os.path.join(args.scratch_dir, "results/mc_genepert_assoc/target_sets")
log = []


def say(m):
    print(m, flush=True)
    log.append(m)


# ------------------------------------------------------------------ inputs (as in positive_control_test.py)
uni = pd.read_csv(os.path.join(SETS_DIR, "universe.tsv"), sep="\t")
usable = set(uni.met_id[~uni.excluded.astype(bool)])
sl = pd.read_csv(os.path.join(SETS_DIR, "sets_long.tsv"), sep="\t")
sl = sl[sl.variant == "all"]
SETS = {"0": sl[sl.hop == 0].groupby("ensembl_gene_id").met_id.apply(set).to_dict(),
        "12": sl[sl.hop.isin([1, 2])].groupby("ensembl_gene_id").met_id.apply(set).to_dict()}
tm = pd.read_csv(os.path.join(args.proj_dir, f"data/LINCS/selection/{args.set}/target_mapping.tsv"), sep="\t")
tm = tm[tm.kept.astype(str) == "True"].set_index("pert")[["ensembl_gene_id", "feature_space"]].to_dict("index")
cells = pd.read_csv(os.path.join(args.proj_dir, f"data/LINCS/selection/{args.set}/cells.tsv"),
                    sep="\t", header=None)[0].astype(str).tolist()


def load(cell):
    d = os.path.join(args.scratch_dir, "results/labels", args.set, cell, args.labels)
    lfc, pv = pd.read_csv(os.path.join(d, "log2FC.csv"), index_col=0), pd.read_csv(os.path.join(d, "pvals.csv"), index_col=0)
    pv = pv.loc[lfc.index, lfc.columns]
    keep = [c for c in lfc.columns if not (lfc[c].isna().any() or pv[c].isna().any())]
    rows = sorted(usable & set(lfc.index))
    Z = np.sign(lfc.loc[rows, keep].values) * stats.norm.isf(np.clip(pv.loc[rows, keep].values, args.p_floor, 1) / 2)
    keys, ensg, fs = [], {}, {}
    for c in keep:
        info = tm.get(c.rsplit("_", 2)[0])
        k = info["ensembl_gene_id"] if info else c
        keys.append(k)
        if info:
            ensg[k], fs[k] = info["ensembl_gene_id"], info["feature_space"]
    df = pd.DataFrame(Z.T, index=keys).groupby(level=0, sort=True).mean()
    return df.index.tolist(), df.values, rows, ensg, fs


def centre(M):
    return M - M.mean(1, keepdims=True) - M.mean(0, keepdims=True) + M.mean()


# ------------------------------------------------------------------ per line: stratum, sets, baseline
lines = {}
scale = []
for cell in cells:
    keys, Z, rows, ensg, fs = load(cell)
    pos = {r: i for i, r in enumerate(rows)}
    for h in args.hops.split(","):
        sel, masks = [], []
        for i, k in enumerate(keys):
            if k in ensg and fs[k] != "landmark":
                s = [pos[m] for m in SETS[h].get(ensg[k], ()) if m in pos]
                if len(s) >= args.min_set:
                    sel.append(i)
                    masks.append(np.array(s))
        if len(sel) < args.min_knockouts:
            say(f"[{cell} hop {h}] {len(sel)} knockouts, left out")
            continue
        B = np.zeros((len(sel), len(rows)), np.float32)
        for j, s in enumerate(masks):
            B[j, s] = 1.0 / len(s)
        own0 = (centre(Z)[sel] * B).sum(1)
        scale.append(dict(cell=cell, hop=h, n_knockouts=len(sel), sd_Z=float(Z.std()),
                          sd_own_set_mean=float(own0.std()), median_set_size=float(np.median([len(m) for m in masks]))))
        lines[(cell, h)] = dict(Z=Z.astype(np.float32), sel=np.array(sel), masks=masks, B=B)
    say(f"[load] {cell}: {len(keys)} knockout rows, {len(rows)} rows")
pd.DataFrame(scale).to_csv(os.path.join(out_dir, "scale.tsv"), sep="\t", index=False)


def perms(n, key):
    rng = np.random.default_rng([args.seed, zlib.crc32(key.encode())])
    return rng.permuted(np.tile(np.arange(n, dtype=np.int32), (args.n_perm, 1)), axis=1)


PERMS = {k: perms(len(v["sel"]), f"power|{k[0]}|{k[1]}") for k, v in lines.items()}

# ------------------------------------------------------------------ simulation
reps = []
deltas = [float(x) for x in args.deltas.split(",")]
fracs = [float(x) for x in args.fracs.split(",")]
for h in args.hops.split(","):
    keys_h = [k for k in lines if k[1] == h]
    for scen in ("same_sign", "random_sign"):
        for frac in fracs:
            for delta in deltas:
                if delta == 0 and (scen == "random_sign" or frac != fracs[0]):
                    continue  # the observed data, once per hop
                for rep in range(1 if delta == 0 else args.n_rep):
                    rng = np.random.default_rng([args.seed, zlib.crc32(f"{h}|{scen}|{frac}|{delta}|{rep}".encode())])
                    D = {"signed": [], "unsigned": []}
                    N = {"signed": [], "unsigned": []}
                    for k in keys_h:
                        L = lines[k]
                        n = len(L["sel"])
                        Zp = L["Z"].copy()
                        aff = rng.random(n) < frac
                        sign = np.where(rng.random(n) < 0.5, -1.0, 1.0) if scen == "random_sign" else np.ones(n)
                        for j in np.where(aff)[0]:
                            Zp[L["sel"][j], L["masks"][j]] += delta * sign[j]
                        for stat in ("signed", "unsigned"):
                            M = centre(np.abs(Zp) if stat == "unsigned" else Zp)
                            C = M[L["sel"]] @ L["B"].T
                            D[stat].append(np.mean(np.diag(C)))
                            N[stat].append(C[np.arange(n)[None, :], PERMS[k]].mean(1))
                    for stat in ("signed", "unsigned"):
                        d, null = float(np.mean(D[stat])), np.mean(np.vstack(N[stat]), axis=0)
                        p = (1 + (null >= d).sum()) / (1 + len(null))
                        reps.append(dict(hop=h, scenario=scen, frac=frac, delta=delta, rep=rep, stat=stat, D=d, p=p))
                say(f"[sim] hop {h} {scen} frac {frac} delta {delta}: done")

R = pd.DataFrame(reps)
R.to_csv(os.path.join(out_dir, "replicates.tsv"), sep="\t", index=False)
P = (R.assign(hit=R.p < args.alpha).groupby(["hop", "scenario", "frac", "delta", "stat"])
     .agg(n_rep=("p", "size"), power=("hit", "mean"), median_p=("p", "median"), mean_D=("D", "mean")).reset_index())
P.to_csv(os.path.join(out_dir, "power.tsv"), sep="\t", index=False)

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    hops = args.hops.split(",")
    fig, axes = plt.subplots(len(hops), 2, figsize=(10, 3.4 * len(hops)), squeeze=False)
    for i, h in enumerate(hops):
        for j, scen in enumerate(("same_sign", "random_sign")):
            ax = axes[i, j]
            for frac in fracs:
                for stat, ls in (("signed", "-"), ("unsigned", "--")):
                    d = P[(P.hop == h) & (P.stat == stat) & (P.frac == frac) &
                          ((P.scenario == scen) | (P.delta == 0))].sort_values("delta")
                    ax.plot(d.delta, d.power, ls, marker="o", ms=3, label=f"{stat}, frac {frac}")
            ax.axhline(0.8, color="grey", lw=0.6)
            ax.set_title(f"hop {h}, {scen}", fontsize=9)
            ax.set_xlabel("planted delta (z units)")
            ax.set_ylabel(f"power (p < {args.alpha})")
            ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "power.png"), dpi=130)
except Exception as exc:
    say(f"[warn] figure not written: {exc}")

say("\n" + P.to_string(index=False))
with open(os.path.join(out_dir, "README.txt"), "w") as fh:
    fh.write(f"power_check.py, run {date.today()}\ncommand: {' '.join(sys.argv)}\nparameters: {vars(args)}\n\n")
    fh.write(__doc__ + "\n" + "\n".join(log) + "\n")
say(f"[done] {out_dir}")
