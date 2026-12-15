#!/usr/bin/env python3
"""Per-well producer-average matrix: the no-LP baseline for the genetic positive
control (STATUS item l, "Comparator: does the LP add anything?").

For each well and each metabolite row of the MetChange labels (compartmentalised
Human-GEM id), the mean of the SAME gene penalties MetChange starts from
(cell_matrices/<set>/<CELL>/expr_ensembl_<penalty>.csv, within-well rank penalties,
higher = less expressed) over the genes of the reactions that can produce that
metabolite. So the two arms share the input and differ only in "mean over
producers" versus the LP. Higher = harder to produce in both arms; no sign flip.

Producers: build_derived_labels.producer_genes(include_currency=True) - a reaction
produces m if m is a product and the reaction can carry forward flux, or a
substrate and it can carry reverse flux; reactions without a GPR contribute no
genes. Currency rows are kept here (the test decides which rows count); rows with
no producer gene among the penalty genes are dropped and counted.

The output has the format of the MetChange concatenation (first column
"compound", one column per well), so it goes through the same limma pipeline:
    cd scripts/compute_labels
    bash launch_limma_celllist.sh <crispr|shrna> prodavg regress_g
-> results/labels/<set>/<CELL>/prodavg/<penalty>_gresid_qcpass/

Output: <scratch>/results/producer_average/<set>/<CELL>/<penalty>_concat/
        producer_average_<penalty>_concat.csv, plus build_log.txt
"""
import argparse
import os
import sys
from datetime import date

import numpy as np
import pandas as pd
import scipy.sparse as sp

DEFAULT_PROJ = "/home/users/gsantamaria/projects/metabognn_dev"
DEFAULT_SCRATCH = "/scratch/users/gsantamaria/test_large_files/metabognn_dev"

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--proj_dir", default=DEFAULT_PROJ)
ap.add_argument("--scratch_dir", default=DEFAULT_SCRATCH)
ap.add_argument("--sets", default="crispr,shrna", help="comma-separated: crispr, shrna, drugs")
ap.add_argument("--cells", default="", help="comma-separated subset (default: every line of each set)")
ap.add_argument("--penalty", default="rank")
ap.add_argument("--rows_from", default="metchange/rank_gresid_qcpass",
                help="labels subfolder whose pvals.csv rows define the metabolite rows")
ap.add_argument("--overwrite", action="store_true")
args = ap.parse_args()

sys.path.insert(0, os.path.join(args.proj_dir, "scripts/mc_phenotype_assoc"))
from build_derived_labels import producer_genes  # noqa: E402

gem_f = os.path.join(args.proj_dir, "data/GEMs/Human-GEM/model/Human-GEM.xml")
producers = producer_genes(gem_f, include_currency=True)
only = {c for c in args.cells.split(",") if c}

for s in [x for x in args.sets.split(",") if x]:
    # drugs: the core cell lines, as in compute_labels/launch_limma_celllist.sh (added 2026-12-15)
    cell_f = "data/LINCS/core_cell_lines.tsv" if s == "drugs" else f"data/LINCS/selection/{s}/cells.tsv"
    cells = pd.read_csv(os.path.join(args.proj_dir, cell_f), sep="\t", header=None)[0].astype(str).tolist()
    for c in cells:
        if only and c not in only:
            continue
        out_dir = os.path.join(args.scratch_dir, f"results/producer_average/{s}/{c}/{args.penalty}_concat")
        out_f = os.path.join(out_dir, f"producer_average_{args.penalty}_concat.csv")
        if os.path.exists(out_f) and not args.overwrite:
            print(f"[{s}/{c}] exists, skipped (--overwrite to redo): {out_f}", flush=True)
            continue
        pen_f = os.path.join(args.scratch_dir,
                             f"data/perturbation/lincs/cell_matrices/{s}/{c}/expr_ensembl_{args.penalty}.csv")
        rows_f = os.path.join(args.scratch_dir, f"results/labels/{s}/{c}/{args.rows_from}/pvals.csv")
        if not (os.path.exists(pen_f) and os.path.exists(rows_f)):
            print(f"[{s}/{c}] missing input, skipped: {pen_f if not os.path.exists(pen_f) else rows_f}")
            continue
        os.makedirs(out_dir, exist_ok=True)
        mets = pd.read_csv(rows_f, usecols=[0]).iloc[:, 0].astype(str).tolist()
        pen = pd.read_csv(pen_f, index_col=0, engine="c")
        pen = pen.astype(np.float32)
        gi = {g: i for i, g in enumerate(pen.index)}
        keep, ri, ci = [], [], []
        for m in mets:
            idx = sorted({gi[g] for g in producers.get(m, ()) if g in gi})
            if not idx:
                continue
            r = len(keep)
            keep.append(m)
            ri += [r] * len(idx)
            ci += idx
        vals = np.ones(len(ri), np.float32)
        P = sp.csr_matrix((vals, (ri, ci)), shape=(len(keep), pen.shape[0]))
        P = sp.diags(1.0 / np.asarray(P.sum(1)).ravel()).astype(np.float32) @ P
        M = P @ pen.values
        if np.isnan(M).any():
            print(f"[{s}/{c}] WARNING: {int(np.isnan(M).sum())} NaN values (NaN penalties in the input)")
        out = pd.DataFrame(M, index=keep, columns=pen.columns)
        out.to_csv(out_f, index_label="compound", float_format="%.7g")
        sizes = np.diff(P.indptr)
        msg = (f"[{s}/{c}] {date.today()}: {len(keep)} of {len(mets)} metabolite rows scored "
               f"({len(mets) - len(keep)} with no producer gene among {pen.shape[0]} penalty genes); "
               f"{pen.shape[1]} wells; producers per row median {int(np.median(sizes))}, max {sizes.max()}; "
               f"penalty {pen_f}")
        print(msg, flush=True)
        with open(os.path.join(out_dir, "build_log.txt"), "w") as fh:
            fh.write(msg + "\ncommand: " + " ".join(sys.argv) + "\n")
