#!/usr/bin/env python3
"""Tahoe-100M step 0 (STATUS item i): is its drug panel usable for validating MetChange and
training the FNN, and how much does it overlap LINCS?

Counts
  1. Drugs: annotated targets; targets in the FNN network (data/networks/combined/nodes.tsv,
     protein symbols); drugs with >= 1 target that is a Human-GEM enzyme (a symbol in some
     reaction's GPR in the same nodes table). Any annotated target counts for the FNN; the
     enzyme count only sizes the direct-metabolic subset.
  2. Coverage: cells per drug x dose x cell line, from obs_metadata (pass_filter == "full"
     if that column has that level; otherwise all cells), and the cell lines actually used.
  3. Overlap with LINCS: cell lines matched by Cellosaurus id (Tahoe cell_line_metadata vs
     LINCS cellinfo_beta); drugs matched by normalised name, LINCS compound aliases, exact
     canonical SMILES, then name without a salt suffix (flagged). LINCS coverage =
     instinfo_beta trt_cp wells with qc_pass == 1 (the rule of the label pipeline); also the
     subset in cell lines with MetChange labels (results/labels/drugs/<CELL>/metchange).

Outputs (--out_dir, default <scratch>/results/tahoe/panel_check/):
  drugs.tsv          per Tahoe drug: targets, n in network, n enzymes, moa, LINCS match and how
  cell_lines.tsv     Tahoe lines used, cells, LINCS match
  coverage.tsv       drug x dose x cell line: cells
  overlap_pairs.tsv  drug x cell line present in both (LINCS wells, timepoints, MetChange labels)
  summary.txt        the counts above
"""
import argparse
import os
import re
import sys
from datetime import date

import pandas as pd  # import before pyarrow (pyarrow's lazy pandas import fails on this system)
import pyarrow.parquet as pq

DEFAULT_PROJ = "/home/users/gsantamaria/projects/metabognn_dev"
DEFAULT_SCRATCH = "/scratch/users/gsantamaria/test_large_files/metabognn_dev"
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--proj_dir", default=DEFAULT_PROJ)
ap.add_argument("--scratch_dir", default=DEFAULT_SCRATCH)
ap.add_argument("--out_dir", default=None)
args = ap.parse_args()
P, S = args.proj_dir, args.scratch_dir
out_dir = args.out_dir or os.path.join(S, "results/tahoe/panel_check")
os.makedirs(out_dir, exist_ok=True)
MD = os.path.join(P, "data/tahoe/metadata")
lines_out = []


def say(m=""):
    print(m, flush=True)
    lines_out.append(m)


def norm(x):
    return re.sub(r"[^a-z0-9]", "", str(x).lower())


SALTS = ["hydrochloride", "dihydrochloride", "hcl", "citrate", "mesylate", "dimesylate", "maleate", "sulfate",
         "sodium", "disodium", "potassium", "phosphate", "tartrate", "fumarate", "acetate", "tosylate", "besylate",
         "succinate", "malate", "bromide", "hydrobromide", "lactate", "gluconate", "dihydrate", "monohydrate",
         "hydrate", "trihydrate", "calcium", "magnesium", "chloride", "nitrate", "oxalate", "trifluoroacetate"]


def strip_salt(x):
    w = str(x).lower().replace("(", " ").replace(")", " ").split()
    while w and re.sub(r"[^a-z]", "", w[-1]) in SALTS:
        w = w[:-1]
    return norm(" ".join(w))


# ------------------------------------------------------------------ 1. drugs and targets
drugs = pd.read_parquet(os.path.join(MD, "drug_metadata.parquet"))
nodes = pd.read_csv(os.path.join(P, "data/networks/combined/nodes.tsv"), sep="\t", dtype=str)
proteins = set(nodes.symbol[nodes.node_type == "protein"].dropna())
enzymes = set()
for g in nodes.gpr[nodes.node_type == "reaction"].dropna():
    enzymes |= {t for t in re.split(r"[\s()]+", g) if t and t.lower() not in ("and", "or")}


def split_targets(t):
    if t is None or (isinstance(t, float) and pd.isna(t)):
        return []
    return [x.strip() for x in re.split(r"[,;|]", str(t)) if x.strip() and x.strip().lower() not in ("none", "nan")]


drugs["target_list"] = drugs.targets.map(split_targets)
drugs["n_targets"] = drugs.target_list.map(len)
drugs["targets_in_network"] = drugs.target_list.map(lambda l: ",".join(t for t in l if t in proteins))
drugs["n_in_network"] = drugs.target_list.map(lambda l: sum(t in proteins for t in l))
drugs["enzyme_targets"] = drugs.target_list.map(lambda l: ",".join(t for t in l if t in enzymes))
drugs["n_enzyme_targets"] = drugs.target_list.map(lambda l: sum(t in enzymes for t in l))

# ------------------------------------------------------------------ 2. coverage from obs_metadata
obs_f = os.path.join(S, "data/tahoe/metadata/obs_metadata.parquet")
pf = pq.ParquetFile(obs_f)
cols = ["drug", "drugname_drugconc", "cell_name", "cell_line", "pass_filter", "plate"]
parts = []
for i in range(pf.num_row_groups):
    t = pf.read_row_group(i, columns=cols).to_pandas()
    parts.append(t.groupby(cols, observed=True).size().rename("n_cells").reset_index())
cov = pd.concat(parts).groupby(cols, observed=True).n_cells.sum().reset_index()
levels = set(cov.pass_filter.astype(str))
say(f"obs_metadata: {pf.metadata.num_rows:,} cells; pass_filter levels {sorted(levels)}")
if "full" in levels:
    cov = cov[cov.pass_filter.astype(str) == "full"]
    say("kept pass_filter == 'full'")
cov["dose_uM"] = cov.drugname_drugconc.str.extract(r",\s*([0-9.eE-]+)\s*,")[0].astype(float)
cov_dl = cov.groupby(["drug", "dose_uM", "cell_name", "cell_line"], observed=True).n_cells.sum().reset_index()
cov_dl.to_csv(os.path.join(out_dir, "coverage.tsv"), sep="\t", index=False)
tahoe_lines = cov_dl.groupby(["cell_name", "cell_line"], observed=True).n_cells.sum().reset_index()
is_ctrl = cov_dl.drug.str.startswith("DMSO")

# ------------------------------------------------------------------ 3. LINCS overlap
cl_meta = pd.read_parquet(os.path.join(MD, "cell_line_metadata.parquet"))[
    ["cell_name", "Cell_ID_DepMap", "Cell_ID_Cellosaur"]].drop_duplicates()
lcell = pd.read_csv(os.path.join(P, "data/LINCS/cellinfo_beta.txt"), sep="\t", dtype=str)
lcell = lcell[lcell.cellosaurus_id.fillna("").str.startswith("CVCL")]
cvcl2lincs = lcell.groupby("cellosaurus_id").cell_iname.apply(lambda x: ",".join(sorted(set(x)))).to_dict()
tahoe_lines = tahoe_lines.merge(cl_meta, on="cell_name", how="left")
tahoe_lines["lincs_cell"] = tahoe_lines.Cell_ID_Cellosaur.map(cvcl2lincs)

ii = pd.read_csv(os.path.join(P, "data/LINCS/instinfo_beta.txt"), sep="\t", dtype=str,
                 usecols=["pert_type", "cmap_name", "cell_iname", "qc_pass", "pert_time"])
ii = ii[(ii.pert_type == "trt_cp") & (ii.qc_pass == "1")]
comp = pd.read_csv(os.path.join(P, "data/LINCS/compoundinfo_beta.txt"), sep="\t", dtype=str)
name_idx, smi_idx, salt_idx = {}, {}, {}
for r in comp.itertuples():
    for a in [r.cmap_name] + str(r.compound_aliases or "").split("|"):
        if a and a != "nan":
            name_idx.setdefault(norm(a), r.cmap_name)
            salt_idx.setdefault(strip_salt(a), r.cmap_name)
    if isinstance(r.canonical_smiles, str) and r.canonical_smiles:
        smi_idx.setdefault(r.canonical_smiles, r.cmap_name)


def match(row):
    for how, key, idx in (("name", norm(row.drug), name_idx),
                          ("smiles", row.canonical_smiles, smi_idx),
                          ("name_without_salt", strip_salt(row.drug), salt_idx)):
        if isinstance(key, str) and key and key in idx:
            return pd.Series({"lincs_name": idx[key], "lincs_match": how})
    return pd.Series({"lincs_name": "", "lincs_match": ""})


drugs = pd.concat([drugs, drugs.apply(match, axis=1)], axis=1)
lincs_cp_names = set(ii.cmap_name)
drugs["lincs_profiled"] = drugs.lincs_name.isin(lincs_cp_names)
drugs.drop(columns=["target_list"]).to_csv(os.path.join(out_dir, "drugs.tsv"), sep="\t", index=False)

mc_cells = {c for c in os.listdir(os.path.join(S, "results/labels/drugs"))
            if os.path.isdir(os.path.join(S, "results/labels/drugs", c, "metchange"))} \
    if os.path.isdir(os.path.join(S, "results/labels/drugs")) else set()
tahoe_lines["lincs_metchange_labels"] = tahoe_lines.lincs_cell.fillna("").map(
    lambda x: any(c in mc_cells for c in x.split(",") if c))
tahoe_lines.to_csv(os.path.join(out_dir, "cell_lines.tsv"), sep="\t", index=False)

pairs = []
d2l = drugs[drugs.lincs_profiled].set_index("drug").lincs_name.to_dict()
ii_g = ii.groupby(["cmap_name", "cell_iname"]).agg(n_wells=("qc_pass", "size"),
                                                   times=("pert_time", lambda x: ",".join(sorted(set(x)))))
for r in tahoe_lines.dropna(subset=["lincs_cell"]).itertuples():
    tdrugs = set(cov_dl.drug[(cov_dl.cell_name == r.cell_name) & ~is_ctrl])
    for td in tdrugs & set(d2l):
        for lc in r.lincs_cell.split(","):
            k = (d2l[td], lc)
            if k in ii_g.index:
                pairs.append(dict(tahoe_drug=td, lincs_name=k[0], tahoe_cell=r.cell_name, lincs_cell=lc,
                                  lincs_wells=int(ii_g.loc[k, "n_wells"]), lincs_times=ii_g.loc[k, "times"],
                                  lincs_metchange_labels=lc in mc_cells))
pairs = pd.DataFrame(pairs)
pairs.to_csv(os.path.join(out_dir, "overlap_pairs.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ summary
nd = drugs[~drugs.drug.str.startswith("DMSO")]
say(f"\n== Drugs (Tahoe drug_metadata): {len(nd)}")
say(f"with >= 1 annotated target: {(nd.n_targets > 0).sum()}")
say(f"with >= 1 target in the FNN network: {(nd.n_in_network > 0).sum()}")
say(f"with >= 1 Human-GEM enzyme target: {(nd.n_enzyme_targets > 0).sum()}")
say(f"distinct annotated targets: {len(set(t for l in nd.targets.map(split_targets) for t in l))}; "
    f"in network: {len(set(t for l in nd.targets_in_network for t in l.split(',') if t))}")
say("moa-broad: " + ", ".join(f"{k} {v}" for k, v in nd["moa-broad"].value_counts().items()))
say("\nenzyme-targeting drugs: " + "; ".join(f"{r.drug} [{r.enzyme_targets}]"
                                              for r in nd[nd.n_enzyme_targets > 0].itertuples()))
say(f"\n== Coverage: {tahoe_lines.shape[0]} cell lines, {cov_dl.drug[~is_ctrl].nunique()} drugs, "
    f"doses {sorted(cov_dl.dose_uM.dropna().unique())}")
cpc = cov_dl[~is_ctrl].groupby(["drug", "dose_uM", "cell_name"], observed=True).n_cells.sum()
say(f"cells per drug x dose x line: median {cpc.median():.0f}, 10th pct {cpc.quantile(.1):.0f}, "
    f"share < 50 cells {(cpc < 50).mean():.1%}")
say(f"lines per drug: median {cov_dl[~is_ctrl].groupby('drug').cell_name.nunique().median():.0f}")
say(f"\n== LINCS overlap")
say(f"Tahoe lines with a LINCS line (Cellosaurus): {tahoe_lines.lincs_cell.notna().sum()} "
    f"({', '.join(tahoe_lines.dropna(subset=['lincs_cell']).cell_name)}); "
    f"with MetChange drug labels here: {int(tahoe_lines.lincs_metchange_labels.sum())}")
say(f"Tahoe drugs matched to a LINCS compound: {(nd.lincs_name != '').sum()} "
    f"({nd.lincs_match.value_counts().to_dict()}); profiled in LINCS (trt_cp, qc_pass): {nd.lincs_profiled.sum()}")
if len(pairs):
    say(f"drug x line pairs in both: {len(pairs)} ({pairs.tahoe_drug.nunique()} drugs, "
        f"{pairs.lincs_cell.nunique()} lines); with a 24 h LINCS well: {pairs.lincs_times.str.contains('24').sum()}; "
        f"in lines with MetChange labels: {int(pairs.lincs_metchange_labels.sum())} "
        f"({pairs[pairs.lincs_metchange_labels].tahoe_drug.nunique()} drugs)")
else:
    say("drug x line pairs in both: 0")
with open(os.path.join(out_dir, "summary.txt"), "w") as fh:
    fh.write(f"tahoe_panel_check.py, run {date.today()}\ncommand: {' '.join(sys.argv)}\n\n" + "\n".join(lines_out) + "\n")
say(f"\n[done] {out_dir}")
