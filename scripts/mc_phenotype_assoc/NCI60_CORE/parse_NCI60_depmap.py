#!/usr/bin/env python3
"""DepMap expression for the NCI-60 lines, in the same layout as nci60_expr_ensembl.csv (CellMiner).

Input (data/validation/human1_nci60/):
  OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv   DepMap Public 26Q3: log2(TPM + 1), protein-coding
      genes. One row per RNA-seq PROFILE (SequencingID); columns SequencingID, ModelConditionID, ModelID,
      IsDefaultEntryForMC, IsDefaultEntryForModel, then one column per gene named "SYMBOL (Entrez)".
  Model.csv                                            same release: one row per cell line (ModelID), with
      CellLineName, StrippedCellLineName (upper case, no punctuation), RRID, ...
  nci60_expr_ensembl.csv                               only for its column names: the 60 NCI-60 lines as
      CellMiner names them ("CO:HT29"), which the output reuses so that every downstream script (MetChange,
      METAFlux, the flux notebook) takes either file unchanged.

Steps:
  1. one profile per cell line: IsDefaultEntryForModel == "Yes";
  2. NCI-60 line -> ModelID through StrippedCellLineName, after normalising the CellMiner name the same way
     (tissue prefix dropped, upper case, letters and digits only), with explicit exceptions where the two
     resources name a line differently (OVERRIDES); unmatched lines are reported, never guessed;
  3. genes -> Ensembl: by symbol with the project's convention (symbol_to_ensembl_map with the Human-GEM
     symbol overrides, so SOD2 / SLC37A4 / LRTOMT / PPIAL4C get Human-GEM's Ensembl ids), and by Entrez id
     through HGNC for the symbols that does not resolve. Genes mapping to the same Ensembl id keep the
     maximum, as parse_NCI60_data.py does (rank-preserving, valid on the log scale);
  4. written as Ensembl x lines, log2(TPM + 1) as DepMap gives it (non-negative, what METAFlux expects).

Unlike CellMiner, DepMap has the 13 mtDNA-encoded OXPHOS genes (MT-ND1 ...), current HGNC symbols, and TPM.

  python scripts/mc_phenotype_assoc/NCI60_CORE/parse_NCI60_depmap.py     # paths are absolute: any directory
"""

import argparse
import os
import re
import sys

import numpy as np
import pandas as pd

# this file lives in scripts/mc_phenotype_assoc/NCI60_CORE/: four levels up is the repository
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.join(REPO, "scripts", "parse_lincs_data"))
from gene_id_mapping import symbol_to_ensembl_map  # noqa: E402

D = os.path.join(REPO, "data", "validation", "human1_nci60")

# Normalised CellMiner name -> DepMap StrippedCellLineName, where the two differ. Each one is checked against
# Model.csv at run time: an override that matches nothing is reported, not used.
OVERRIDES = {
    "7860": "786O",          # CellMiner spells 786-O with a zero
    "HL60TB": "HL60",
    "A549ATCC": "A549",
    "MDAMB231ATCC": "MDAMB231",
    "U251": "U251MG",
    "SR": "SR786",
    "NCIH322M": "NCIH322",
    "MDAMB435": "MDAMB435S",
    "OVCAR3": "NIHOVCAR3",
}
# Checked against Model.csv of 26Q3: NCI/ADR-RES and MDA-N are not DepMap models at all, and SNB-19,
# COLO 205, HCC-2998, CCRF-CEM, MOLT-4, M14, RXF 393, SN12C and TK-10 are models without any RNA-seq
# profile, so 49 of the 60 lines have DepMap expression. All 11 lines with measured exchange fluxes (S5) do.


def norm(name):
    return re.sub(r"[^A-Z0-9]", "", str(name).split(":", 1)[-1].upper())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--expr", default=os.path.join(D, "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"))
    ap.add_argument("--models", default=os.path.join(D, "Model.csv"))
    ap.add_argument("--cellminer", default=os.path.join(D, "nci60_expr_ensembl.csv"),
                    help="CellMiner matrix: only its column names (the NCI-60 lines) are read")
    ap.add_argument("--hgnc", default=os.path.join(REPO, "data", "utilities", "hgnc_complete_set.txt"))
    ap.add_argument("--gem_genes", default=os.path.join(REPO, "data", "GEMs", "Human-GEM", "model", "genes.tsv"))
    ap.add_argument("--out", default=os.path.join(D, "nci60_depmap_expr_ensembl.csv"))
    ap.add_argument("--lines_out", default=os.path.join(D, "nci60_depmap_lines.tsv"))
    args = ap.parse_args()

    with open(args.models) as fh:
        if fh.read(200).lstrip().lower().startswith("<!doctype html"):
            sys.exit(f"{args.models} is an HTML page, not the DepMap Model.csv: download the file itself")

    # 1. profiles -> one per cell line
    print(f"reading {args.expr}")
    ex = pd.read_csv(args.expr, low_memory=False)
    ex = ex.drop(columns=[c for c in ex.columns if c == "" or c.startswith("Unnamed")])
    meta_cols = ["SequencingID", "ModelConditionID", "ModelID", "IsDefaultEntryForMC", "IsDefaultEntryForModel"]
    ex = ex[ex.IsDefaultEntryForModel.astype(str).str.lower().isin(["yes", "true"])]
    if ex.ModelID.duplicated().any():
        sys.exit("more than one default profile for some ModelIDs")
    print(f"{len(ex)} default profiles (one per cell line), {ex.shape[1] - len(meta_cols)} genes")

    # 2. NCI-60 lines -> ModelID
    models = pd.read_csv(args.models, low_memory=False)
    by_stripped = models.drop_duplicates("StrippedCellLineName").set_index("StrippedCellLineName").ModelID
    nci60 = pd.read_csv(args.cellminer, nrows=0).columns[1:]
    rows = []
    for line in nci60:
        key = norm(line)
        target = OVERRIDES.get(key, key)
        mid = by_stripped.get(target)
        if mid is None and target != key:            # override not in Model.csv: fall back to the plain name
            mid = by_stripped.get(key)
            target = key if mid is not None else target
        rows.append({"nci60_line": line, "depmap_stripped_name": target if mid is not None else None,
                     "ModelID": mid, "has_expression": mid in set(ex.ModelID) if mid is not None else False})
    lines = pd.DataFrame(rows)
    lines.to_csv(args.lines_out, sep="\t", index=False)
    no_model = lines[lines.ModelID.isna()].nci60_line.tolist()
    no_expr = lines[lines.ModelID.notna() & ~lines.has_expression].nci60_line.tolist()
    print(f"NCI-60 lines matched to a DepMap model: {lines.ModelID.notna().sum()} of {len(lines)}"
          + (f"; NOT in Model.csv: {no_model}" if no_model else ""))
    print(f"with a default RNA-seq profile: {lines.has_expression.sum()}" + (f"; no profile: {no_expr}" if no_expr else ""))

    # 3. genes -> Ensembl
    gene_cols = [c for c in ex.columns if c not in meta_cols]
    parsed = [re.match(r"^(.*) \((\d+)\)$", c) for c in gene_cols]
    symbols = [m.group(1) if m else c for m, c in zip(parsed, gene_cols)]
    entrez = [m.group(2) if m else None for m in parsed]
    hgnc = pd.read_csv(args.hgnc, sep="\t", dtype=str)
    gem = pd.read_csv(args.gem_genes, sep="\t", dtype=str, on_bad_lines="skip")
    overrides = dict(zip(gem.geneSymbols, gem.genes))
    by_symbol = symbol_to_ensembl_map(hgnc, overrides)
    h = hgnc.dropna(subset=["entrez_id", "ensembl_gene_id"])
    by_entrez = dict(zip(h.entrez_id, h.ensembl_gene_id))
    ens = [by_symbol.get(s) or by_entrez.get(e) for s, e in zip(symbols, entrez)]
    n_sym = sum(by_symbol.get(s) is not None for s in symbols)
    n_ok = sum(e is not None for e in ens)
    print(f"genes -> Ensembl: {n_ok} of {len(gene_cols)} ({n_sym} by symbol, {n_ok - n_sym} more by Entrez id)")

    # 4. matrix: Ensembl x NCI-60 lines (CellMiner column names)
    keep = lines[lines.has_expression]
    sub = ex.set_index("ModelID").loc[keep.ModelID, gene_cols]
    X = pd.DataFrame(sub.to_numpy(float).T, index=ens, columns=keep.nci60_line.to_list())
    X = X[X.index.notna()]
    X = X.groupby(level=0).max()
    X.index.name = "ensembl_gene_id"
    if (X.to_numpy() < 0).any():
        print("WARNING: negative values present")
    X.to_csv(args.out, float_format="%.6g")
    gem_ids = set(gem.genes)
    print(f"written {args.out}: {X.shape[0]} genes x {X.shape[1]} lines; GEM genes present "
          f"{len(gem_ids & set(X.index))} of {len(gem_ids)}; mtDNA-encoded present: "
          f"{sum(s.startswith('MT-') for s in symbols)}")
    print(f"line table: {args.lines_out}")


if __name__ == "__main__":
    main()
