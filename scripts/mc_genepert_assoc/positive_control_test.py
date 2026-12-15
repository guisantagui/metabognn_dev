#!/usr/bin/env python3
"""Genetic positive control of MetChange: permutation test of whether a CRISPR / shRNA
knockout of enzyme E reads as a specific change in the metabolites of E's reactions.

Implements the specification in STATUS item l (fixed 2026-12-14). Every analysis of
the specification is computed in one run; which ones are tested, and at what level,
follows the specification and is written to tests.tsv (`role`, `tested`, `alpha`).

Per cell line and analysis
--------------------------
  Z      knockouts x metabolite rows, z = sign(log2FC) * Phi^-1(1 - p/2) from
         <labels>/log2FC.csv and pvals.csv, p clipped at 1e-300. Columns that are
         NA (fewer than 3 wells or no controls) are dropped. Unsigned: |Z|.
         Significant-call secondary: H = 1{q < 0.05 and z > 0} (signed) or
         1{q < 0.05} (unsigned), from qvals.csv.
  Knockouts  a gene's columns (several timepoints in some shRNA lines) are averaged
         into one row; columns whose target is not a mapped GEM gene stay as their
         own rows (they help estimate the metabolite means, never get a set).
  Rows   the usable label rows of target_sets/universe.tsv (excluded names removed);
         for the paired comparator, the rows present in both arms.
  Z'     double-centred over ALL knockout rows of the line and all rows in use:
         Z - row mean - column mean + grand mean.
  S_E    target_sets/sets_long.tsv (hop 0, hop 1-2 = hop 1 u hop 2, or hop 1 / hop 2
         alone; variant all or no_transport) restricted to the rows in use.
         Stratum knockouts with |S_E| < 2 are dropped (counted).
  C      C[i, j] = mean of Z'[i] over S_j, for the stratum knockouts i, j.
  D_line = mean_i C[i, i];  null: D_line,b = mean_i C[i, pi_b(i)], pi_b a random
         permutation of the stratum knockouts (set assignment permuted within the
         line; set sizes, overlaps and each knockout's row are kept).
  Pooled D = mean of D_line over the lines; the null permutes every line in each
         permutation b. p = (1 + #{D_b >= D}) / (1 + B), one-sided (greater) for
         both statistics (signed: sign agreement, D > 0 = harder to produce).
  Lines with fewer than --min_knockouts stratum knockouts are left out (counted).
  Paired comparator: MetChange and producer-average restricted to the same rows and
         knockouts, the same permutations; D_mc - D_prodavg against its null.
Permutations are seeded per (analysis family, set, cell) so the two arms of the
comparator, and reruns, use identical permutations.

Outputs (--out_dir, default <scratch>/results/mc_genepert_assoc/positive_control/)
  tests.tsv          one row per analysis x statistic: D, null mean / sd, p, Holm p
                     (primaries), tested / alpha / passed
  per_line.tsv       D_line, one-line p, knockouts used and dropped
  per_knockout.tsv   primary and replication analyses: E's own C[E, E], its rank in
                     E's row (rank of S_E among all sets for knockout E) and in S_E's
                     column (rank of E among all knockouts for set S_E), as fractions
  sig_share.tsv      significant-call secondary, uncentred: share of S_E cells with
                     H = 1 against the share outside S_E
  line_info.tsv      per label folder: columns, NA columns dropped, clipped p
  null_primary.png   null distributions of the primary and replication tests
  README.txt         command, parameters, date, log
"""
import argparse
import os
import sys
import zlib
from collections import defaultdict
from datetime import date

import numpy as np
import pandas as pd
from scipy import stats

DEFAULT_PROJ = "/home/users/gsantamaria/projects/metabognn_dev"
DEFAULT_SCRATCH = "/scratch/users/gsantamaria/test_large_files/metabognn_dev"

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--proj_dir", default=DEFAULT_PROJ)
ap.add_argument("--scratch_dir", default=DEFAULT_SCRATCH)
ap.add_argument("--n_perm", type=int, default=10000)
ap.add_argument("--seed", type=int, default=20261214)
ap.add_argument("--q", type=float, default=0.05)
ap.add_argument("--p_floor", type=float, default=1e-300)
ap.add_argument("--min_set", type=int, default=2)
ap.add_argument("--min_knockouts", type=int, default=10)
ap.add_argument("--alpha", type=float, default=0.05, help="family-wise alpha of the primaries (Holm)")
ap.add_argument("--only", default="", help="comma-separated analysis names to run (debugging)")
ap.add_argument("--out_dir", default=None)
args = ap.parse_args()
out_dir = args.out_dir or os.path.join(args.scratch_dir, "results/mc_genepert_assoc/positive_control")
os.makedirs(out_dir, exist_ok=True)
LAB = os.path.join(args.scratch_dir, "results/labels")
SETS_DIR = os.path.join(args.scratch_dir, "results/mc_genepert_assoc/target_sets")
EFF_F = os.path.join(args.scratch_dir, "results/mc_genepert_assoc/target_efficacy/per_target.tsv")

log = []


def say(msg):
    print(msg, flush=True)
    log.append(msg)


def pert_name(col):
    return col.rsplit("_", 2)[0]


# ------------------------------------------------------------------ static inputs
uni = pd.read_csv(os.path.join(SETS_DIR, "universe.tsv"), sep="\t")
usable_rows = set(uni.met_id[~uni.excluded.astype(bool)])
sl = pd.read_csv(os.path.join(SETS_DIR, "sets_long.tsv"), sep="\t")
SETS = defaultdict(dict)  # (variant, hop) -> {ensg: frozenset(met_id)}
for (v, h, g), d in sl.groupby(["variant", "hop", "ensembl_gene_id"]):
    SETS[(v, str(h))][g] = frozenset(d.met_id)
for v in ("all", "no_transport"):
    h12 = defaultdict(set)
    for h in ("1", "2"):
        for g, s in SETS[(v, h)].items():
            h12[g] |= s
    SETS[(v, "12")] = {g: frozenset(s) for g, s in h12.items()}
    for h in ("0", "1", "2"):  # genes with an empty hop still have reactions: give them an empty set
        for g in SETS[(v, "12")]:
            SETS[(v, h)].setdefault(g, frozenset())

TM, CELLS = {}, {}
for s in ("crispr", "shrna"):
    tm = pd.read_csv(os.path.join(args.proj_dir, f"data/LINCS/selection/{s}/target_mapping.tsv"), sep="\t")
    tm = tm[tm.kept.astype(str) == "True"]
    TM[s] = tm.set_index("pert")[["ensembl_gene_id", "feature_space"]].to_dict("index")
    CELLS[s] = pd.read_csv(os.path.join(args.proj_dir, f"data/LINCS/selection/{s}/cells.tsv"),
                           sep="\t", header=None)[0].astype(str).tolist()

EFF = None
if os.path.exists(EFF_F):
    e = pd.read_csv(EFF_F, sep="\t")
    EFF = (e[e.sig_down.astype(str) == "True"].groupby(["set", "cell"]).ensembl
           .apply(lambda x: set(x)).to_dict())
else:
    say(f"[warn] {EFF_F} missing: efficacy analyses skipped")

# ------------------------------------------------------------------ label loading
_cache = {}
line_info = []


def load_line(pset, cell, labels):
    """-> dict(keys, ensg_of_key, fs_of_key, rows, Z, H_signed, H_unsigned) or None.
    Rows of the matrices are knockouts (gene-averaged), columns metabolite rows."""
    key = (pset, cell, labels)
    if key in _cache:
        return _cache[key]
    d = os.path.join(LAB, pset, cell, labels)
    fs = [os.path.join(d, f) for f in ("log2FC.csv", "pvals.csv", "qvals.csv")]
    if not all(os.path.exists(f) for f in fs):
        _cache[key] = None
        return None
    lfc, pv, qv = (pd.read_csv(f, index_col=0) for f in fs)
    pv, qv = pv.loc[lfc.index, lfc.columns], qv.loc[lfc.index, lfc.columns]
    na_cols = lfc.columns[lfc.isna().any() | pv.isna().any()]
    keep = [c for c in lfc.columns if c not in set(na_cols)]
    P = pv[keep].values.astype(np.float64)
    n_clip = int((P < args.p_floor).sum())
    Z = np.sign(lfc[keep].values) * stats.norm.isf(np.clip(P, args.p_floor, 1.0) / 2)
    Qm = qv[keep].values
    Hs = ((Qm < args.q) & (Z > 0)).astype(np.float64)
    Hu = (Qm < args.q).astype(np.float64)
    # gene-average: key = Ensembl id if the target maps to a kept GEM gene, else the column name
    tm = TM[pset]
    col_key, ensg_of, fs_of = [], {}, {}
    for c in keep:
        info = tm.get(pert_name(c))
        k = info["ensembl_gene_id"] if info else c
        col_key.append(k)
        if info:
            ensg_of[k], fs_of[k] = info["ensembl_gene_id"], info["feature_space"]
    ck = pd.Index(col_key)
    keys = list(dict.fromkeys(col_key))
    grp = pd.Series(range(len(keep)), index=ck)

    def agg(M):  # metabolites x columns -> knockouts x metabolites
        df = pd.DataFrame(M.T, index=ck)
        return df.groupby(level=0, sort=False).mean().loc[keys].values.astype(np.float32)

    out = dict(keys=keys, ensg=ensg_of, fs=fs_of, rows=list(lfc.index),
               Z=agg(Z), Hs=agg(Hs), Hu=agg(Hu))
    n_multi = int((grp.groupby(level=0).size() > 1).sum())
    line_info.append(dict(set=pset, cell=cell, labels=labels, n_rows=len(lfc.index), n_cols=lfc.shape[1],
                          n_na_cols_dropped=len(na_cols), n_clipped_p=n_clip, n_knockout_rows=len(keys),
                          n_genes_multi_columns=n_multi))
    _cache[key] = out
    return out


# ------------------------------------------------------------------ core
def double_centre(M):
    return M - M.mean(1, keepdims=True) - M.mean(0, keepdims=True) + M.mean()


def perms(n, key):
    """n_perm random permutations of range(n), seeded by key (identical across arms and reruns)."""
    rng = np.random.default_rng([args.seed, zlib.crc32(key.encode())])
    return rng.permuted(np.tile(np.arange(n, dtype=np.int32), (args.n_perm, 1)), axis=1)


def line_matrix(L, value, stat, rows):
    """Centred knockouts x rows matrix for one statistic."""
    idx = L["_rowidx"](rows)
    if value == "z":
        M = L["Z"][:, idx]
        M = np.abs(M) if stat == "unsigned" else M
    else:
        M = (L["Hs"] if stat == "signed" else L["Hu"])[:, idx]
    return double_centre(M), M


def attach_rowidx(L):
    if "_rowidx" not in L:
        pos = {r: i for i, r in enumerate(L["rows"])}
        L["_rowidx"] = lambda rows: np.array([pos[r] for r in rows])
    return L


def stratum_knockouts(L, A, pset, cell, rows_pos, setdict):
    """Indices (rows of L's matrices) of stratum knockouts with |S| >= min_set, and their set masks."""
    sel, masks, n_small = [], [], 0
    eff = EFF.get((pset, cell), set()) if EFF is not None else set()
    for i, k in enumerate(L["keys"]):
        if k not in L["ensg"]:
            continue
        fs = L["fs"][k]
        if A["stratum"] == "nonlandmark" and fs == "landmark":
            continue
        if A["stratum"] == "landmark" and fs != "landmark":
            continue
        g = L["ensg"][k]
        if A.get("eff") == "drop_sig_down" and g in eff:
            continue
        if A.get("eff") == "only_sig_down" and g not in eff:
            continue
        s = [rows_pos[m] for m in setdict.get(g, ()) if m in rows_pos]
        if len(s) < args.min_set:
            n_small += 1
            continue
        sel.append(i)
        masks.append(s)
    order = sorted(range(len(sel)), key=lambda j: L["keys"][sel[j]])  # same order in both comparator arms
    return [sel[j] for j in order], [masks[j] for j in order], n_small


def c_matrix(Mc, sel, masks, n_rows):
    B = np.zeros((len(sel), n_rows))
    for j, s in enumerate(masks):
        B[j, s] = 1.0 / len(s)
    return Mc[sel] @ B.T  # C[i, j] = mean of row i over S_j


def run_analysis(A, rows_override=None):
    """-> dict(stat -> dict(D, null(B,), per_line rows, per_knockout rows, sig_share rows))"""
    setdict = SETS[(A["variant"], A["hop"])]
    res = {}
    for stat in ("signed", "unsigned"):
        res[stat] = dict(D_lines=[], null_lines=[], per_line=[], per_ko=[], share=[], C=[])
    for cell in CELLS[A["set"]]:
        L = load_line(A["set"], cell, A["labels"])
        if L is None:
            for stat in res:
                res[stat]["per_line"].append(dict(cell=cell, status="labels missing"))
            continue
        attach_rowidx(L)
        rows = sorted(usable_rows & set(L["rows"]))
        if rows_override is not None:
            rows = sorted(set(rows) & rows_override[cell])
        rows_pos = {r: i for i, r in enumerate(rows)}
        sel, masks, n_small = stratum_knockouts(L, A, A["set"], cell, rows_pos, setdict)
        sel_keys = [L["keys"][i] for i in sel]
        if A.get("ko_override") is not None:
            allowed = A["ko_override"][cell]
            keep = [j for j, k in enumerate(sel_keys) if k in allowed]
            sel, masks, sel_keys = [sel[j] for j in keep], [masks[j] for j in keep], [sel_keys[j] for j in keep]
        base = dict(cell=cell, n_rows=len(rows), n_knockouts=len(sel), n_dropped_no_set_or_small=n_small)
        if len(sel) < args.min_knockouts:
            for stat in res:
                res[stat]["per_line"].append(dict(base, status=f"fewer than {args.min_knockouts} knockouts"))
            continue
        P = perms(len(sel), f"{A['perm_key']}|{A['set']}|{cell}")
        for stat in ("signed", "unsigned"):
            Mc, Mraw = line_matrix(L, A["value"], stat, rows)
            C = c_matrix(Mc, sel, masks, len(rows))
            d = float(np.mean(np.diag(C)))
            null = C[np.arange(len(sel))[None, :], P].mean(1)
            r = res[stat]
            r["D_lines"].append(d)
            r["null_lines"].append(null)
            r["C"].append((cell, sel_keys, C))
            r["per_line"].append(dict(base, status="ok", D_line=d, null_mean=null.mean(), null_sd=null.std(),
                                      p_line=(1 + (null >= d).sum()) / (1 + len(null)),
                                      median_set_size=float(np.median([len(m) for m in masks]))))
            if A.get("per_knockout"):
                diag = np.diag(C)
                row_pct = (C < diag[:, None]).mean(1) + 0.5 * (C == diag[:, None]).mean(1)
                col_pct = (C < diag[None, :]).mean(0) + 0.5 * (C == diag[None, :]).mean(0)
                for j, k in enumerate(sel_keys):
                    r["per_ko"].append(dict(cell=cell, ensembl_gene_id=L["ensg"][k], set_size=len(masks[j]),
                                            own=diag[j], row_pct=row_pct[j], col_pct=col_pct[j]))
            if A["value"] == "sig":
                inside = np.zeros_like(Mraw[sel], dtype=bool)
                for j, s in enumerate(masks):
                    inside[j, s] = True
                Ms = Mraw[sel]
                r["share"].append(dict(cell=cell, share_in_set=Ms[inside].mean(), share_outside=Ms[~inside].mean()))
    for stat, r in res.items():
        if r["D_lines"]:
            r["D"] = float(np.mean(r["D_lines"]))
            r["null"] = np.mean(np.vstack(r["null_lines"]), axis=0)
        else:
            r["D"], r["null"] = np.nan, None
    return res


def pval(D, null):
    if null is None or not np.isfinite(D):
        return np.nan
    return (1 + (null >= D).sum()) / (1 + len(null))


# ------------------------------------------------------------------ analyses
GR, RAW = "metchange/rank_gresid_qcpass", "metchange/rank_qcpass"
PA = "prodavg/rank_gresid_qcpass"


def A(name, role, pset, stratum, hop, labels=GR, variant="all", value="z", eff=None, per_knockout=False,
      family=None):
    return dict(name=name, role=role, set=pset, stratum=stratum, hop=hop, labels=labels, variant=variant,
                value=value, eff=eff, per_knockout=per_knockout,
                perm_key=family or f"{stratum}|hop{hop}|{variant}|{eff}")


HOPS = {"0": "hop0", "12": "hop12"}
analyses = []
for h, hn in HOPS.items():
    analyses.append(A(f"primary_crispr_nonlandmark_{hn}", "primary", "crispr", "nonlandmark", h, per_knockout=True))
for h, hn in HOPS.items():
    analyses.append(A(f"replication_shrna_nonlandmark_{hn}", "replication", "shrna", "nonlandmark", h,
                      per_knockout=True))
    analyses.append(A(f"replication_shrna_nonlandmark_{hn}_drop_sig_down", "replication_sensitivity", "shrna",
                      "nonlandmark", h, eff="drop_sig_down"))
for s in ("crispr", "shrna"):
    for h in ("1", "2"):
        analyses.append(A(f"secondary_{s}_nonlandmark_hop{h}", "secondary", s, "nonlandmark", h))
    for h, hn in HOPS.items():
        analyses.append(A(f"secondary_{s}_landmark_{hn}", "secondary", s, "landmark", h))
        analyses.append(A(f"secondary_{s}_nonlandmark_{hn}_raw", "secondary", s, "nonlandmark", h, labels=RAW))
        analyses.append(A(f"secondary_{s}_nonlandmark_{hn}_sigcount", "secondary", s, "nonlandmark", h,
                          value="sig"))
        analyses.append(A(f"secondary_{s}_nonlandmark_{hn}_no_transport", "secondary", s, "nonlandmark", h,
                          variant="no_transport"))
        for strat in ("landmark", "nonlandmark"):
            for eff in ("only_sig_down", "drop_sig_down"):
                if s == "shrna" and strat == "nonlandmark" and eff == "drop_sig_down":
                    continue  # = the replication sensitivity above
                analyses.append(A(f"secondary_{s}_{strat}_{hn}_efficacy_{eff}", "secondary", s, strat, h,
                                  eff=eff))
if args.only:
    want = set(args.only.split(","))
    analyses = [a for a in analyses if a["name"] in want or a["name"].startswith("primary")]
if EFF is None:
    analyses = [a for a in analyses if a["eff"] is None]

# ------------------------------------------------------------------ run
tests, per_line, per_ko, shares = [], [], [], []
results = {}
for a in analyses:
    say(f"[run] {a['name']}")
    res = run_analysis(a)
    results[a["name"]] = res
    for stat, r in res.items():
        null = r["null"]
        tests.append(dict(analysis=a["name"], role=a["role"], set=a["set"], stratum=a["stratum"], hop=a["hop"],
                          labels=a["labels"], variant=a["variant"], value=a["value"], efficacy=a["eff"] or "",
                          stat=stat, n_lines=len(r["D_lines"]),
                          n_knockouts=sum(x.get("n_knockouts", 0) for x in r["per_line"] if x.get("status") == "ok"),
                          D=r["D"], null_mean=np.nan if null is None else null.mean(),
                          null_sd=np.nan if null is None else null.std(),
                          p=pval(r["D"], null)))
        for x in r["per_line"]:
            per_line.append(dict(analysis=a["name"], stat=stat, **x))
        for x in r["per_ko"]:
            per_ko.append(dict(analysis=a["name"], stat=stat, **x))
        for x in r["share"]:
            shares.append(dict(analysis=a["name"], stat=stat, **x))

# ------------------------------------------------------------------ comparator (paired, same rows and knockouts)
comp_rows = []
for a in [x for x in analyses if x["role"] in ("primary", "replication")]:
    pa_ok = all(os.path.exists(os.path.join(LAB, a["set"], c, PA, "pvals.csv")) for c in CELLS[a["set"]])
    if not pa_ok:
        say(f"[comparator] {a['name']}: producer-average labels ({PA}) missing for some lines; skipped")
        continue
    rows_ov, ko_ov = {}, {}
    for c in CELLS[a["set"]]:
        Lm, Lp = load_line(a["set"], c, a["labels"]), load_line(a["set"], c, PA)
        rows_ov[c] = set(Lm["rows"]) & set(Lp["rows"])
        ko_ov[c] = set(Lm["keys"]) & set(Lp["keys"])
    am = dict(a, ko_override=ko_ov, per_knockout=False)
    ap_ = dict(a, labels=PA, ko_override=ko_ov, per_knockout=False)
    rm, rp = run_analysis(am, rows_ov), run_analysis(ap_, rows_ov)
    for stat in ("signed", "unsigned"):
        if rm[stat]["null"] is None or rp[stat]["null"] is None:
            continue
        diff, null = rm[stat]["D"] - rp[stat]["D"], rm[stat]["null"] - rp[stat]["null"]
        role = "comparator" if a["role"] == "primary" else "comparator_replication"
        for nm, D, nl in ((f"{a['name']}|metchange_common_rows", rm[stat]["D"], rm[stat]["null"]),
                          (f"{a['name']}|prodavg", rp[stat]["D"], rp[stat]["null"]),
                          (f"{a['name']}|metchange_minus_prodavg", diff, null)):
            comp_rows.append(dict(analysis=nm, role=role, set=a["set"], stratum=a["stratum"], hop=a["hop"],
                                  labels=f"{a['labels']} vs {PA}", variant=a["variant"], value="z", efficacy="",
                                  stat=stat, n_lines=len(rm[stat]["D_lines"]), n_knockouts=np.nan, D=D,
                                  null_mean=nl.mean(), null_sd=nl.std(), p=pval(D, nl)))
        for x in rp[stat]["per_line"]:
            per_line.append(dict(analysis=f"{a['name']}|prodavg", stat=stat, **x))
tests += comp_rows

T = pd.DataFrame(tests)
T["z_vs_null"] = (T.D - T.null_mean) / T.null_sd

# Decision rules of the specification
T["p_holm"], T["tested"], T["alpha"], T["passed"] = np.nan, False, np.nan, False
prim = T.role == "primary"
order = T[prim].sort_values("p").index
m, running = len(order), 0.0
for i, ix in enumerate(order):
    running = max(running, min(1.0, (m - i) * T.at[ix, "p"]))
    T.at[ix, "p_holm"] = running
T.loc[prim, "tested"], T.loc[prim, "alpha"] = True, args.alpha
T.loc[prim, "passed"] = T.loc[prim, "p_holm"] < args.alpha
passed = {(r.hop, r.stat) for r in T[prim & T.passed].itertuples()}
for ix, r in T[T.role == "replication"].iterrows():
    if (r.hop, r.stat) in passed:
        T.at[ix, "tested"], T.at[ix, "alpha"] = True, 0.05
        T.at[ix, "passed"] = r.p < 0.05
for ix, r in T[(T.role == "comparator") & T.analysis.str.endswith("metchange_minus_prodavg")].iterrows():
    if (r.hop, r.stat) in passed:
        T.at[ix, "tested"], T.at[ix, "alpha"] = True, 0.05
        T.at[ix, "passed"] = r.p < 0.05
T.to_csv(os.path.join(out_dir, "tests.tsv"), sep="\t", index=False)
pd.DataFrame(per_line).to_csv(os.path.join(out_dir, "per_line.tsv"), sep="\t", index=False)
pk = pd.DataFrame(per_ko)
if len(pk):
    sym = sl.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id").symbol
    pk.insert(3, "symbol", pk.ensembl_gene_id.map(sym))
pk.to_csv(os.path.join(out_dir, "per_knockout.tsv"), sep="\t", index=False)
pd.DataFrame(shares).to_csv(os.path.join(out_dir, "sig_share.tsv"), sep="\t", index=False)
pd.DataFrame(line_info).to_csv(os.path.join(out_dir, "line_info.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ figure
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    show = [a["name"] for a in analyses if a["role"] in ("primary", "replication")]
    fig, axes = plt.subplots(len(show), 2, figsize=(9, 2.3 * len(show)), squeeze=False)
    for i, nm in enumerate(show):
        for j, stat in enumerate(("signed", "unsigned")):
            r, ax = results[nm][stat], axes[i, j]
            if r["null"] is None:
                ax.set_axis_off()
                continue
            ax.hist(r["null"], bins=60, color="#9aa5b1")
            ax.axvline(r["D"], color="#c0392b")
            ax.set_title(f"{nm}\n{stat}: D={r['D']:.4f}, p={pval(r['D'], r['null']):.4f}", fontsize=8)
            ax.tick_params(labelsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "null_primary.png"), dpi=130)
except Exception as exc:  # the figure is a convenience; tables are the output
    say(f"[warn] figure not written: {exc}")

cols = ["analysis", "stat", "n_lines", "n_knockouts", "D", "z_vs_null", "p", "p_holm", "tested", "passed"]
say("\n" + T[T.role.isin(["primary", "replication", "comparator"])][cols].to_string(index=False))
with open(os.path.join(out_dir, "README.txt"), "w") as fh:
    fh.write(f"positive_control_test.py, run {date.today()}\ncommand: {' '.join(sys.argv)}\n")
    fh.write(f"parameters: {vars(args)}\n\n{__doc__}\n" + "\n".join(log) + "\n")
say(f"[done] {out_dir}")
