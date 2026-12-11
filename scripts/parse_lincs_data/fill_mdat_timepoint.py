################################################################################
# Fills the wells without timepoint ("nan" in the Ma'ayan metadata) of already #
# extracted mdat.csv files with the instinfo timepoint, and rebuilds their     #
# perturbation name (pertname_dose_timepoint), as get_lincs_exe.R does since   #
# 2026-12-11 (lincs_select.R fill_timepoint). Used on the shRNA matrices       #
# extracted on 2026-12-10, so they need not be extracted again.                #
#                                                                              #
# The original is kept as mdat_before_timepoint_fill.csv; rerunning is safe    #
# (it reads the backup if present). MetChange does not use timepoints, but the #
# perturbation list changes, so limma must be rerun into clean directories.    #
#                                                                              #
# Usage: python fill_mdat_timepoint.py --instinfo instinfo_beta.txt \          #
#            --mdat cell_matrices/shrna/*/mdat.csv                             #
################################################################################

import os
import shutil
import argparse

import pandas as pd

parser = argparse.ArgumentParser(description="Fill missing timepoints of mdat.csv files from instinfo.")
parser.add_argument("--instinfo", required=True)
parser.add_argument("--mdat", nargs="+", required=True)
args = parser.parse_args()

ii = pd.read_csv(args.instinfo, sep="\t", dtype=str, keep_default_na=False,
                 usecols=["sample_id", "pert_time", "pert_time_unit"])
ii = ii[ii.pert_time != ""]
tp_map = dict(zip(ii.sample_id, ii.pert_time + " " + ii.pert_time_unit))

for f in args.mdat:
    backup = os.path.join(os.path.dirname(f), "mdat_before_timepoint_fill.csv")
    if not os.path.exists(backup):
        shutil.copy2(f, backup)
    # strings as written by get_lincs_exe.R ("nan" kept as text)
    m = pd.read_csv(backup, dtype=str, keep_default_na=False)
    miss = m.timepoint.isin(["nan", "NA", ""])
    filled = m.loc[miss, "id"].map(tp_map)
    m.loc[miss, "timepoint"] = filled.fillna(m.loc[miss, "timepoint"])
    old = m.perturbation.copy()
    m["perturbation"] = m.pertname + "_" + m.dose + "_" + m.timepoint
    m.to_csv(f, index=False)
    print(f"{f}: {miss.sum()} wells without timepoint, {filled.notna().sum()} filled; "
          f"{(old != m.perturbation).sum()} perturbation names changed; "
          f"{old.nunique()} -> {m.perturbation.nunique()} perturbations")
