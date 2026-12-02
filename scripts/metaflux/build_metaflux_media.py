################################################################################
####################----------------------------------------####################
##########----------            MetaboReprogram             ----------##########
# Build the METAFlux media (Huang et al. 2023, Nat Commun 14:4883, Supplementary#
# Data 1) as medium files for run_metaflux.py, in Human-GEM reaction ids.      #
#                                                                              #
# The supplement (41467_2023_40457_MOESM4_ESM.xls) lists each medium as        #
# metabolite + exchange reaction in Human1 ids (HMR_9066). Human-GEM renamed   #
# reactions to MAR ids but kept the number, and model/reactions.tsv records    #
# the old id in rxnHMR2ID (HMR_9066 -> MAR09066); ids retired outright are in  #
# rxnRetired. Every reaction of both sheets maps.                              #
#                                                                              #
# METAFlux media are QUALITATIVE: compute_flux() opens every medium exchange   #
# with a lower bound of -1 whatever the amount, and run_metaflux.py reads only #
# the reaction ids of the medium file (load_medium). The value written for    #
# each reaction (1.0) is therefore a placeholder, not an uptake rate.          #
#                                                                              #
# Sheets used:                                                                 #
#   "Cell line medium(ham's)" -> metaflux_hams_medium.json (43 exchanges). The #
#       sheet notes it was retrieved from the Human1 publication (Robinson et  #
#       al. 2020, Sci Signal); the third sheet holds Ham's F-12 itself, for    #
#       reference only, and is not used.                                       #
#   "Human blood"             -> metaflux_human_blood.json (63 exchanges).     #
#                                                                              #
#   python build_metaflux_media.py                 # defaults below            #
################################################################################

import os
import json
import argparse

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SHEETS = {
    "Cell line medium(ham's)": "metaflux_hams_medium.json",
    "Human blood": "metaflux_human_blood.json",
}


def hmr_to_mar(reactions_tsv):
    """Human1 reaction id -> Human-GEM id, from rxnHMR2ID, then rxnRetired (';'-separated)."""
    rx = pd.read_csv(reactions_tsv, sep="\t", dtype=str)
    mapping = {}
    retired = rx.dropna(subset=["rxnRetired"]).assign(old=lambda d: d.rxnRetired.str.split(";")).explode("old")
    mapping.update(zip(retired.old.str.strip(), retired.rxns))
    # rxnHMR2ID takes precedence. Drop the rows without one, not just the values: dropping only the
    # column's NaNs misaligns it with rxns and maps ids onto the wrong reactions.
    hmr = rx.dropna(subset=["rxnHMR2ID"])
    mapping.update(zip(hmr.rxnHMR2ID, hmr.rxns))
    return mapping


def read_sheet(xls, sheet):
    """Columns: running number, metabolite, reaction_name (row 1 is the header)."""
    d = pd.read_excel(xls, sheet, header=1).iloc[:, 1:3].dropna()
    d.columns = ["metabolite", "reaction_name"]
    d["reaction_name"] = d.reaction_name.astype(str).str.strip()
    return d


def main():
    ap = argparse.ArgumentParser(description="Build the METAFlux media (Supplementary Data 1) in Human-GEM ids.")
    ap.add_argument("--xls", default=os.path.join(REPO, "data/validation/human1_nci60/41467_2023_40457_MOESM4_ESM.xls"))
    ap.add_argument("--reactions", default=os.path.join(REPO, "data/GEMs/Human-GEM/model/reactions.tsv"))
    ap.add_argument("--compare_to", default=os.path.join(REPO, "data/GEMs/gem_mediums/Human2-GEM/rpmi_medium.json"),
                    help="medium to report the differences against (informative only)")
    ap.add_argument("--out_dir", default=os.path.join(REPO, "data/GEMs/gem_mediums/Human2-GEM"))
    args = ap.parse_args()

    mapping = hmr_to_mar(args.reactions)
    other = set(json.load(open(args.compare_to))) if os.path.exists(args.compare_to) else set()
    os.makedirs(args.out_dir, exist_ok=True)
    for sheet, out_name in SHEETS.items():
        d = read_sheet(args.xls, sheet)
        d["mar_id"] = d.reaction_name.map(mapping)
        missing = d[d.mar_id.isna()]
        if len(missing):
            raise SystemExit("%s: %d reactions without a Human-GEM id: %s"
                             % (sheet, len(missing), missing.reaction_name.tolist()))
        dup = d[d.mar_id.duplicated()]
        if len(dup):
            print("%s: %d duplicated reactions kept once: %s" % (sheet, len(dup), dup.metabolite.tolist()))
        medium = {m: 1.0 for m in d.mar_id}       # qualitative: only the ids are used
        out_f = os.path.join(args.out_dir, out_name)
        with open(out_f, "w") as fh:
            json.dump(medium, fh, indent=1)
        names = dict(zip(d.mar_id, d.metabolite))
        print("%s: %d metabolites -> %d exchange reactions, written to %s" % (sheet, len(d), len(medium), out_f))
        if other:
            print("   not in %s (%d): %s" % (os.path.basename(args.compare_to), len(set(medium) - other),
                                            sorted(names[m] for m in set(medium) - other)))
            print("   in %s but not here: %d" % (os.path.basename(args.compare_to), len(other - set(medium))))


if __name__ == "__main__":
    main()
