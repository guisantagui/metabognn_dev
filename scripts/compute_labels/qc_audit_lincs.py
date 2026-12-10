#!/usr/bin/env python3
"""How many LINCS samples that failed LINCS QC went into the drug labels, and does it matter?

The label pipeline (get_lincs_celllist.R -> cell_matrices/<CELL>/mdat.csv -> MetChange -> limma_DE.R) never
filtered on LINCS QC. instinfo_beta.txt (data/LINCS, see its notes.md) gives `qc_pass` per well, joined here
by sample id (`mdat.csv` column `id` == `instinfo` `sample_id`).

Per cell line:
  - samples by QC status (1 / 0 / blank = never assessed), separately for treated and control wells;
  - perturbations that lose all their treated samples, or fall below 2, if failed samples are removed;
  - control wells per (batch, timepoint) after removal: limma_DE.R fits each perturbation against the
    same-timepoint controls of its batches, so a batch losing most of its controls matters most.
For HEPG2, also whether failed samples sit at the extremes of the global axis g
(labels/HEPG2/metchange/rank_gresid/g_samples.csv): if they do, QC failures feed g.

  python scripts/compute_labels/qc_audit_lincs.py [--cells A375 A549 ...] [--out tsv]
"""

import argparse
import os

import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRATCH = "/scratch/users/gsantamaria/test_large_files/metabognn_dev"
CELLS = ["A375", "A549", "HA1E", "HCC515", "HEPG2", "HT29", "MCF7", "PC3", "VCAP"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--instinfo", default=os.path.join(REPO, "data", "LINCS", "instinfo_beta.txt"))
    ap.add_argument("--cell_mat_dir", default=f"{SCRATCH}/data/perturbation/lincs/cell_matrices")
    ap.add_argument("--g_samples", default=f"{SCRATCH}/results/labels/HEPG2/metchange/rank_gresid/g_samples.csv")
    ap.add_argument("--cells", nargs="+", default=CELLS)
    ap.add_argument("--out", default=f"{SCRATCH}/results/labels/qc_audit_lincs.tsv")
    args = ap.parse_args()

    ii = pd.read_csv(args.instinfo, sep="\t", usecols=["sample_id", "qc_pass", "failure_mode"], dtype=str,
                     keep_default_na=False).set_index("sample_id")
    rows = []
    for cell in args.cells:
        f = os.path.join(args.cell_mat_dir, cell, "mdat.csv")
        if not os.path.isfile(f):
            print(f"{cell}: no mdat.csv, skipped")
            continue
        md = pd.read_csv(f, usecols=["id", "exper_group", "perturbation", "batch", "timepoint"], dtype=str)
        md["qc"] = md.id.map(ii.qc_pass).fillna("not in instinfo").replace("", "blank")
        pert, ctrl = md[md.exper_group != "ctrl"], md[md.exper_group == "ctrl"]
        ok = lambda d: d[d.qc == "1"]
        n_by = lambda d: d.groupby("perturbation").size()
        before, after = n_by(pert), n_by(ok(pert)).reindex(n_by(pert).index).fillna(0)
        cb = ctrl.groupby(["batch", "timepoint"]).size()
        cb_ok = ok(ctrl).groupby(["batch", "timepoint"]).size().reindex(cb.index).fillna(0)
        row = {"cell": cell, "samples": len(md),
               "treated": len(pert), "treated_failed": int((pert.qc == "0").sum()),
               "treated_blank": int((pert.qc == "blank").sum()),
               "controls": len(ctrl), "controls_failed": int((ctrl.qc == "0").sum()),
               "controls_blank": int((ctrl.qc == "blank").sum()),
               "not_in_instinfo": int((md.qc == "not in instinfo").sum()),
               "perturbations": len(before), "perts_losing_all": int((after == 0).sum()),
               "perts_falling_below_2": int(((after < 2) & (before >= 2)).sum()),
               "ctrl_batches": len(cb), "ctrl_batches_losing_half": int((cb_ok < 0.5 * cb).sum()),
               "median_frac_ctrl_failed_per_batch": float((1 - cb_ok / cb).median())}
        rows.append(row)
        top = md[md.qc == "0"].id.map(ii.failure_mode).value_counts().head(3).to_dict()
        print(f"{cell}: {row['treated_failed']}/{row['treated']} treated and {row['controls_failed']}/{row['controls']} "
              f"control samples failed QC; failure modes {top}")

        if cell == "HEPG2" and os.path.isfile(args.g_samples):
            g = pd.read_csv(args.g_samples).set_index("id").g
            md["g"] = md.id.map(g)
            gf, gp = md[md.qc == "0"].g.dropna(), md[md.qc == "1"].g.dropna()
            ext = (md.g.abs() > md.g.abs().quantile(0.95))
            print(f"  HEPG2 g: failed |g| median {gf.abs().median():.3f} vs passed {gp.abs().median():.3f} "
                  f"(Mann-Whitney p {stats.mannwhitneyu(gf.abs(), gp.abs())[1]:.2g}); "
                  f"failed share among the 5% most extreme |g| {(md[ext].qc == '0').mean():.1%} "
                  f"vs overall {(md.qc == '0').mean():.1%}")

    res = pd.DataFrame(rows)
    res["treated_failed_frac"] = res.treated_failed / res.treated
    res["controls_failed_frac"] = res.controls_failed / res.controls
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    res.to_csv(args.out, sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print("\n" + res.round(3).to_string(index=False))
    print(f"\nwritten {args.out}")


if __name__ == "__main__":
    main()
