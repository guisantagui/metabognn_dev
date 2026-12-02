

import sys
sys.path.insert(0, 'scripts/parse_lincs_data')

import xlrd
import pandas as pd
from cobra.io import read_sbml_model
from gene_id_mapping import symbol_to_ensembl_map, gem_symbol_overrides
import os
import numpy as np

def isnan(num):
    return num != num

gem = read_sbml_model('data/GEMs/Human-GEM/model/Human-GEM.xml')
nci60_f = "data/validation/human1_nci60/output 2/RNA__RNA_seq_composite_expression.xls"

out_dir="data/validation/human1_nci60/"
mapping = symbol_to_ensembl_map(
    pd.read_csv('data/utilities/hgnc_complete_set.txt', sep='\t', dtype=str),
    gem_symbol_overrides(gem),
)

nci60 = pd.read_excel(nci60_f, engine="xlrd")

i = 0
while isnan(nci60.iloc[i, 3]):
    i += 1

cols = nci60.iloc[i, :].to_list()

nci60 = nci60.iloc[(i + 1):nci60.shape[0], :]
nci60.columns = cols

def resolve_outdated_symbols(symbols, hgnc, mapping):
    """Previous / alias symbols that symbol_to_ensembl_map leaves out because they name more than one gene,
    resolved within THIS dataset: a candidate gene that another symbol of the data already maps to is
    measured under that symbol, so it is not the gene behind the old one. When exactly one candidate is
    left, the old symbol is mapped to it.

    CellMiner still uses some pre-2020 symbols. The one that matters: QARS, a previous symbol of both QARS1
    (glutaminyl-tRNA synthetase) and EPRS1; CellMiner also lists EPRS (EPRS1's own previous symbol), so its
    QARS is QARS1. Without this QARS1 is missing, its GEM reaction (MAR05136, Gln-tRNA ligase) reads as
    unexpressed, and METAFlux cannot make protein, hence no biomass in any line."""
    present = set(symbols)
    hgnc = hgnc[hgnc["ensembl_gene_id"].notna() & (hgnc["ensembl_gene_id"] != "")]
    measured = {mapping[s] for s in present if s in mapping}   # genes already reached by another symbol
    candidates = {}
    for col in ("prev_symbol", "alias_symbol"):
        for ens, val in zip(hgnc["ensembl_gene_id"], hgnc[col].fillna("")):
            for s in str(val).split("|"):
                if s:
                    candidates.setdefault(s, set()).add(ens)
    resolved = {}
    for s in present:
        if s in mapping or s not in candidates:
            continue
        left = [e for e in candidates[s] if e not in measured]
        if len(left) == 1:
            resolved[s] = left[0]
    return resolved


hgnc = pd.read_csv('data/utilities/hgnc_complete_set.txt', sep='\t', dtype=str)
extra = resolve_outdated_symbols(nci60['Gene name d'].dropna().astype(str), hgnc, mapping)
gem_ids = {g.id for g in gem.genes}
print("%d outdated symbols resolved within the dataset (%d of them GEM genes: %s)" % (
    len(extra), sum(e in gem_ids for e in extra.values()),
    ", ".join(sorted(s for s, e in extra.items() if e in gem_ids))))
mapping = {**mapping, **extra}

nci60_ensembl = nci60['Gene name d'].map(mapping)

print(
    "%f %% mapped to ENSEMBL gene IDs." % (
        sum([not isnan(x) for x in nci60_ensembl]) / nci60.shape[0] * 100
    )
)

nci60 = nci60.iloc[:, 6:nci60.shape[1]]

nci60.insert(loc=0, column="ensembl_gene_id", value=nci60_ensembl)

nci60 = nci60[[not isnan(x) for x in nci60["ensembl_gene_id"]]]

nci60 = nci60.groupby("ensembl_gene_id").max()

nci60.to_csv(os.path.join(out_dir, "nci60_expr_ensembl.csv"), index_label=None)