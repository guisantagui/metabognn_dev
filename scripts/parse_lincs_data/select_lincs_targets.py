################################################################################
####################----------------------------------------####################
##########----------            MetaboReprogram             ----------##########
# Picks the perturbations and cell lines of a LINCS perturbation set (drugs,   #
# CRISPR, shRNA) to extract with get_lincs_exe.R, from the counts written by   #
# get_lincs_celllist.R (same sample selection rule as the extraction).          #
#                                                                              #
# For genetic perturbations (--gem given) the target symbols are mapped to     #
# Ensembl with the same rule as the expression (gene_id_mapping.py) and only   #
# GEM genes are kept. With --geneinfo, each target is annotated with its L1000 #
# feature space (landmark = measured; best inferred / inferred = imputed).     #
#                                                                              #
# Outputs in --out_dir:                                                        #
#   perts.csv           index, pert (+ ensembl_gene_id, feature_space):        #
#                       the --drugs file of get_lincs_exe.R                    #
#   cells.tsv           one cell line per line, no header (launcher loop)      #
#   cell_summary.tsv    per cell line: perturbations, wells, controls, kept?   #
#   target_mapping.tsv  every perturbation name: Ensembl id, in GEM, kept?     #
################################################################################

import os
import argparse

import pandas as pd

from gene_id_mapping import symbol_to_ensembl_map, gem_symbol_overrides

parser = argparse.ArgumentParser(description="Select LINCS perturbations and cell lines to extract.")
parser.add_argument("--counts_dir", required=True,
                    help="Output directory of get_lincs_celllist.R (pert_counts.tsv, ctrl_counts.tsv).")
parser.add_argument("--hgnc", default=None, help="HGNC complete set (needed with --gem).")
parser.add_argument("--gem", default=None,
                    help="GEM (SBML). If given, perturbation names are gene symbols and only GEM genes are kept.")
parser.add_argument("--geneinfo", default=None,
                    help="LINCS2020 geneinfo_beta.txt: annotate targets with their L1000 feature space.")
parser.add_argument("--min_wells", type=int, default=2,
                    help="Minimum wells of a perturbation in a cell line for it to count there.")
parser.add_argument("--min_perts", type=int, default=100,
                    help="Minimum number of (kept) perturbations for a cell line to be extracted.")
parser.add_argument("--min_ctrl", type=int, default=10,
                    help="Minimum number of (kept) control wells for a cell line to be extracted.")
parser.add_argument("--out_dir", required=True)
args = parser.parse_args()

os.makedirs(args.out_dir, exist_ok=True)

pc = pd.read_csv(os.path.join(args.counts_dir, "pert_counts.tsv"), sep="\t", dtype={"pertname": str})
cc = pd.read_csv(os.path.join(args.counts_dir, "ctrl_counts.tsv"), sep="\t")

# Perturbation -> GEM gene
################################################################################
names = pd.DataFrame({"pert": sorted(pc.pertname.dropna().unique())})
if args.gem:
    if not args.hgnc:
        parser.error("--gem needs --hgnc")
    from cobra.io import read_sbml_model
    gem = read_sbml_model(args.gem)
    gem_genes = {g.id for g in gem.genes}
    hgnc = pd.read_csv(args.hgnc, sep="\t", dtype=str)
    mapping = symbol_to_ensembl_map(hgnc, gem_symbol_overrides(gem))
    names["ensembl_gene_id"] = names.pert.map(mapping)
    names["in_gem"] = names.ensembl_gene_id.isin(gem_genes)
    dup = names[names.in_gem].ensembl_gene_id.duplicated(keep=False)
    if dup.any():
        print("Perturbation names mapping to the same GEM gene (kept separately):")
        print(names[names.in_gem][dup].sort_values("ensembl_gene_id").to_string(index=False))
    print(f"{len(names)} perturbation names; {names.ensembl_gene_id.notna().sum()} map to Ensembl; "
          f"{names.in_gem.sum()} are GEM genes")
else:
    names["in_gem"] = True

if args.geneinfo:
    gi = pd.read_csv(args.geneinfo, sep="\t", dtype=str)
    if "ensembl_gene_id" in names:
        fs = names.ensembl_gene_id.map(gi.drop_duplicates("ensembl_id").set_index("ensembl_id").feature_space)
    else:
        fs = pd.Series(pd.NA, index=names.index)
    # symbol as fallback (and for drugs, where it is just NA)
    names["feature_space"] = fs.fillna(names.pert.map(gi.drop_duplicates("gene_symbol")
                                                      .set_index("gene_symbol").feature_space))
    names["feature_space"] = names.feature_space.fillna("not in L1000")

# Cell lines
################################################################################
pc = pc.merge(names, left_on="pertname", right_on="pert", how="left")
pc["counted"] = pc.in_gem & (pc.n_wells >= args.min_wells)

summ = (pc.groupby("cell")
        .agg(n_perts_all=("pertname", "size"), n_perts=("counted", "sum"),
             n_wells=("n_wells", lambda x: x[pc.loc[x.index, "counted"]].sum()))
        .reset_index()
        .merge(cc[["cell", "n_ctrl", "n_batches"]], on="cell", how="left"))
summ["n_ctrl"] = summ.n_ctrl.fillna(0).astype(int)
summ["kept"] = (summ.n_perts >= args.min_perts) & (summ.n_ctrl >= args.min_ctrl)
if "feature_space" in pc:
    fs_counts = (pc[pc.counted].groupby(["cell", "feature_space"]).size()
                 .unstack(fill_value=0).add_prefix("n_perts_").reset_index())
    summ = summ.merge(fs_counts, on="cell", how="left")
summ = summ.sort_values("n_perts", ascending=False)
print(summ.to_string(index=False))

kept_cells = summ.cell[summ.kept].tolist()
kept_perts = names[names.pert.isin(pc.pertname[pc.counted & pc.cell.isin(kept_cells)])]

# Outputs
################################################################################
names["kept"] = names.pert.isin(kept_perts.pert)
names.to_csv(os.path.join(args.out_dir, "target_mapping.tsv"), sep="\t", index=False)
summ.to_csv(os.path.join(args.out_dir, "cell_summary.tsv"), sep="\t", index=False)
kept_perts.drop(columns=["in_gem"]).reset_index(drop=True).to_csv(os.path.join(args.out_dir, "perts.csv"))
with open(os.path.join(args.out_dir, "cells.tsv"), "w") as fh:
    fh.write("".join(f"{c}\n" for c in kept_cells))
print(f"{len(kept_cells)} cell lines and {len(kept_perts)} perturbations kept "
      f"(>= {args.min_perts} perturbations with >= {args.min_wells} wells, >= {args.min_ctrl} controls)")
