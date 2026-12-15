#!/usr/bin/env python3
"""Target metabolite sets of each GEM gene for the genetic positive control
(STATUS item l, specification of 2026-12-14): hop 0 and hop 1-2, each with and
without transport reactions.

Definitions (fixed in the specification; do not change without recording a deviation):
  Exclusions   build_network.gem_exclusions(gem, formula_filter=True,
               producer_only={ATP, NAD+, NADPH}): currency, bookkeeping, macromolecular,
               lipid pools, formula pseudo-species. Excluded names are removed
               everywhere. Reactions containing a bookkeeping metabolite are dropped,
               as in the network. ATP, NAD+, NADPH can be set members (products) but
               are never consumed by the walk (terminal).
  Products     of a reaction: its products if irreversible; both sides if reversible
               (lower_bound < 0 < upper_bound).
  Consumed     by a reaction: its reactants if irreversible; both sides if reversible.
  Hop 0        names produced by the reactions whose GPR contains E (any role).
  Hop 1        names produced by reactions that consume a hop-0 name, minus hop 0.
  Hop 2        names produced by reactions that consume a hop-1 name, minus hop 0-1.
  Names, not compartments: the walk runs on metabolite names, and a name is mapped
  to every label row (compartmentalised Human-GEM id, e.g. MAM00003c) carrying it.
  Universe     label rows present in every cell line's MetChange labels (the
               producible metabolites, 5,707 rows), minus excluded names.
  no_transport variant: transport reactions are removed from both E's reactions and
               the walk. Transport = subsystem containing "transport", or a metabolite
               name on both sides of the reaction.
The |S| >= 2 rule is applied in the test, not here; counts are reported.

Outputs (--out_dir):
  sets_long.tsv       ensembl_gene_id, symbol, variant, hop, met_id, met_name
  gene_summary.tsv    per gene and variant: n_reactions, n_hop0/1/2/12 (label rows),
                      and the CRISPR / shRNA target status (feature_space, kept)
  universe.tsv        met_id, met_name, excluded (label rows and their status)
  README.txt          parameters, counts, date
"""
import argparse
import os
import re
import sys
from collections import defaultdict
from datetime import date

import pandas as pd

DEFAULT_PROJ = "/home/users/gsantamaria/projects/metabognn_dev"
DEFAULT_SCRATCH = "/scratch/users/gsantamaria/test_large_files/metabognn_dev"

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--proj_dir", default=DEFAULT_PROJ)
ap.add_argument("--scratch_dir", default=DEFAULT_SCRATCH)
ap.add_argument("--gem", default=None, help="default: <proj_dir>/data/GEMs/Human-GEM/model/Human-GEM.xml")
ap.add_argument("--sets", default="crispr,shrna", help="perturbation sets whose labels define the universe")
ap.add_argument("--labels_subdir", default="metchange/rank_gresid_qcpass")
ap.add_argument("--out_dir", default=None,
                help="default: <scratch_dir>/results/mc_genepert_assoc/target_sets")
args = ap.parse_args()
gem_f = args.gem or os.path.join(args.proj_dir, "data/GEMs/Human-GEM/model/Human-GEM.xml")
out_dir = args.out_dir or os.path.join(args.scratch_dir, "results/mc_genepert_assoc/target_sets")
os.makedirs(out_dir, exist_ok=True)

sys.path.insert(0, os.path.join(args.proj_dir, "scripts/build_network"))
from build_network import CURRENCY_PRODUCER_ONLY, gem_exclusions, load_gem  # noqa: E402

log = []


def say(msg):
    print(msg, flush=True)
    log.append(msg)


# ---------------------------------------------------------------- universe (label rows)
set_names = [s.strip() for s in args.sets.split(",") if s.strip()]
rowsets = {}
for s in set_names:
    sel = pd.read_csv(os.path.join(args.proj_dir, f"data/LINCS/selection/{s}/cells.tsv"), sep="\t", header=None)
    cells = sel.iloc[:, 0].astype(str).tolist()
    for c in cells:
        f = os.path.join(args.scratch_dir, f"results/labels/{s}/{c}/{args.labels_subdir}/pvals.csv")
        if not os.path.exists(f):
            say(f"[universe] missing, skipped: {f}")
            continue
        rowsets[(s, c)] = set(pd.read_csv(f, usecols=[0]).iloc[:, 0].astype(str))
if not rowsets:
    sys.exit("no label files found")
sizes = {k: len(v) for k, v in rowsets.items()}
universe_ids = set.intersection(*rowsets.values())
say(f"[universe] {len(rowsets)} label folders; rows per folder {min(sizes.values())}-{max(sizes.values())}; "
    f"intersection {len(universe_ids)}; union {len(set.union(*rowsets.values()))}")

# ---------------------------------------------------------------- GEM
gem = load_gem(gem_f)
excluded, bookkeeping = gem_exclusions(gem, formula_filter=True, producer_only=CURRENCY_PRODUCER_ONLY)
producer_only = set(CURRENCY_PRODUCER_ONLY)
say(f"[gem] {gem_f}: {len(gem.reactions)} reactions, {len(gem.metabolites)} metabolites, {len(gem.genes)} genes")
say(f"[gem] excluded names {len(excluded)}; producer-only (terminal) {sorted(producer_only)}")

met_name = {m.id: m.name for m in gem.metabolites}
unknown = [i for i in universe_ids if i not in met_name]
if unknown:
    say(f"[universe] {len(unknown)} label rows not in the GEM, dropped (e.g. {unknown[:3]})")
uni = pd.DataFrame({"met_id": sorted(i for i in universe_ids if i in met_name)})
uni["met_name"] = uni.met_id.map(met_name)
uni["excluded"] = uni.met_name.isin(excluded)
uni.to_csv(os.path.join(out_dir, "universe.tsv"), sep="\t", index=False)
uni_ok = uni[~uni.excluded]
rows_of_name = uni_ok.groupby("met_name").met_id.apply(list).to_dict()
say(f"[universe] {len(uni)} rows in the GEM; {int(uni.excluded.sum())} excluded; {len(uni_ok)} usable rows, "
    f"{len(rows_of_name)} distinct names")


def is_transport(rxn):
    if "transport" in str(rxn.subsystem or "").lower():
        return True
    return bool({m.name for m in rxn.reactants} & {m.name for m in rxn.products})


# Per reaction: names produced / consumed, after exclusions
rxn_info = {}
n_book = 0
for rxn in gem.reactions:
    if any(m.name in bookkeeping for m in rxn.metabolites):
        n_book += 1
        continue
    rev = rxn.lower_bound < 0 < rxn.upper_bound
    reac = {m.name for m in rxn.reactants} - excluded
    prod = {m.name for m in rxn.products} - excluded
    produced = prod | reac if rev else prod
    consumed = (reac | prod if rev else reac) - producer_only
    rxn_info[rxn.id] = dict(produced=produced, consumed=consumed, transport=is_transport(rxn),
                            genes={g.id for g in rxn.genes})
say(f"[gem] {n_book} reactions dropped for bookkeeping metabolites; "
    f"{sum(v['transport'] for v in rxn_info.values())} of {len(rxn_info)} kept reactions are transport")


def build(variant):
    use = {r: v for r, v in rxn_info.items() if not (variant == "no_transport" and v["transport"])}
    consumers = defaultdict(set)
    gene_rxns = defaultdict(set)
    for r, v in use.items():
        for n in v["consumed"]:
            consumers[n].add(r)
        for g in v["genes"]:
            gene_rxns[g].add(r)

    def step(names):
        out = set()
        for n in names:
            for r in consumers.get(n, ()):
                out |= use[r]["produced"]
        return out

    long, summ = [], []
    for g in sorted(gene_rxns):
        h0 = set().union(*(use[r]["produced"] for r in gene_rxns[g]))
        h1 = step(h0) - h0
        h2 = step(h1) - h0 - h1
        counts = {}
        for hop, names in ((0, h0), (1, h1), (2, h2)):
            ids = [(i, n) for n in names for i in rows_of_name.get(n, ())]
            counts[hop] = len(ids)
            long += [(g, variant, hop, i, n) for i, n in ids]
        summ.append(dict(ensembl_gene_id=g, variant=variant, n_reactions=len(gene_rxns[g]),
                         n_hop0=counts[0], n_hop1=counts[1], n_hop2=counts[2], n_hop12=counts[1] + counts[2]))
    return long, summ


long, summ = [], []
for variant in ("all", "no_transport"):
    l, s = build(variant)
    long += l
    summ += s
    say(f"[sets] {variant}: {len(s)} genes with reactions")

sym = {g.id: (g.annotation.get("hgnc.symbol") or g.name or "") for g in gem.genes}
long = pd.DataFrame(long, columns=["ensembl_gene_id", "variant", "hop", "met_id", "met_name"])
long.insert(1, "symbol", long.ensembl_gene_id.map(sym))
long.to_csv(os.path.join(out_dir, "sets_long.tsv"), sep="\t", index=False)

summ = pd.DataFrame(summ)
summ.insert(1, "symbol", summ.ensembl_gene_id.map(sym))
for s in set_names:
    tm = pd.read_csv(os.path.join(args.proj_dir, f"data/LINCS/selection/{s}/target_mapping.tsv"), sep="\t")
    tm = tm[tm.kept.astype(str) == "True"].drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    summ[f"{s}_target"] = summ.ensembl_gene_id.isin(tm.index)
    summ[f"{s}_feature_space"] = summ.ensembl_gene_id.map(tm.feature_space)
summ.to_csv(os.path.join(out_dir, "gene_summary.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------- report
for s in set_names:
    for variant in ("all", "no_transport"):
        t = summ[(summ.variant == variant) & summ[f"{s}_target"]]
        nl = t[t[f"{s}_feature_space"] != "landmark"]
        for name, d in (("all targets", t), ("non-landmark", nl)):
            say(f"[{s} | {variant} | {name}] n={len(d)}; |hop0| median {d.n_hop0.median():.0f} "
                f"(IQR {d.n_hop0.quantile(.25):.0f}-{d.n_hop0.quantile(.75):.0f}), <2: {(d.n_hop0 < 2).sum()}; "
                f"|hop1-2| median {d.n_hop12.median():.0f} "
                f"(IQR {d.n_hop12.quantile(.25):.0f}-{d.n_hop12.quantile(.75):.0f}, max {d.n_hop12.max()}), "
                f"<2: {(d.n_hop12 < 2).sum()}")

with open(os.path.join(out_dir, "README.txt"), "w") as fh:
    fh.write(f"build_target_sets.py, run {date.today()}\n")
    fh.write(f"command: {' '.join(sys.argv)}\n")
    fh.write(f"gem: {gem_f}\nlabels: {args.labels_subdir} for {set_names}\n\n")
    fh.write(__doc__ + "\n")
    fh.write("\n".join(log) + "\n")
say(f"[done] {out_dir}")
