"""Is the global MetChange axis g drug-driven? HEPG2, rank penalty, same z-scoring as regress_g.ipynb.

Report 13 section 6. Compares the axis in controls vs treated samples (PC1 share, slopes on g fitted on
controls / within batch / all samples), decomposes var(g) into batch, timepoint and perturbation, and
checks that removing g with control-fitted or all-sample slopes leaves the same residual.

Run (about 10 min, ~40 GB; the paths below are hardcoded to HEPG2):
  srun -p interactive -c 8 --mem=64G python g_axis_source.py | tee <out_dir>/g_axis_source.out
The output of the run reported in report 13 is in
  results/mc_phenotype_assoc/HEPG2/g_axis_source/g_axis_source.out (scratch).
"""
import numpy as np, pandas as pd, polars as pl
from scipy.sparse.linalg import svds

base = "/scratch/users/gsantamaria/test_large_files/metabognn_dev"
mc_f = f"{base}/results/metChange/HEPG2/rank_concat/expr_ensembl_rank_metChange_rpmi_medium_concat.csv"
md_f = f"{base}/data/perturbation/lincs/cell_matrices/HEPG2/mdat.csv"
rng = np.random.default_rng(0)

mc = pl.read_csv(mc_f)
mets = mc[:, 0].to_list(); samps = mc.columns[1:]
X = mc[:, 1:].to_numpy().astype(np.float64); del mc
keep = np.isfinite(X).all(1) & (X.std(1) > 0)
print(f"metabolites {X.shape[0]}, kept {keep.sum()} (dropped {(~keep).sum()} with NaN or zero variance)")
X = X[keep]
Z = (X - X.mean(1, keepdims=True)) / X.std(1, keepdims=True)
g = Z.mean(0)

md = pd.read_csv(md_f).set_index("id").loc[samps].reset_index()
ctrl = (md.exper_group == "ctrl").to_numpy()
print(f"samples {len(samps)}: ctrl {ctrl.sum()}, pert {(~ctrl).sum()}")

def r2(y, labels):
    """fraction of var(y) explained by group means, and adjusted for the number of groups"""
    s = pd.Series(y); m = s.groupby(np.asarray(labels)).transform("mean")
    ss_t = ((s - s.mean())**2).sum(); ss_w = ((s - m)**2).sum()
    k = pd.Series(labels).nunique(); n = len(s)
    return 1 - ss_w/ss_t, 1 - (ss_w/(n-k))/(ss_t/(n-1))

print("\n== 1. spread of g ==")
for name, m in [("ctrl", ctrl), ("pert", ~ctrl)]:
    q = np.percentile(g[m], [1, 25, 50, 75, 99])
    print(f"{name}: var {g[m].var():.3f}  sd {g[m].std():.3f}  pct1/25/50/75/99 {np.round(q,2)}")
print(f"var(g) all {g.var():.3f}")

print("\n== 2. what explains g (R2, adjusted R2) ==")
for name, m in [("ctrl", ctrl), ("pert", ~ctrl), ("all", np.ones_like(ctrl))]:
    sub = md[m]
    print(f"{name}: batch {np.round(r2(g[m], sub.batch),3)}  timepoint {np.round(r2(g[m], sub.timepoint),3)}")
# in treated: perturbation effect beyond batch (each perturbation sits in one or few batches)
p = ~ctrl; sub = md[p].copy(); sub["g"] = g[p]
sub["g_b"] = sub.g - sub.groupby("batch").g.transform("mean")
# also relative to the batch's controls: delta g
cmean = pd.Series(g[ctrl]).groupby(md.batch[ctrl].to_numpy()).mean()
sub["dg"] = sub.g - sub.batch.map(cmean)
r_obs = r2(sub.g_b.to_numpy(), sub.perturbation)
perm = []
for _ in range(50):
    lab = sub.groupby("batch").perturbation.transform(lambda s: s.sample(frac=1, random_state=int(rng.integers(1e9))).to_numpy())
    perm.append(r2(sub.g_b.to_numpy(), lab)[0])
print(f"pert, within batch: perturbation R2 {r_obs[0]:.3f} (adj {r_obs[1]:.3f}); "
      f"labels shuffled within batch: {np.mean(perm):.3f} +- {np.std(perm):.3f}")
# replicate agreement: split-half correlation of per-perturbation mean g_b
reps = sub.groupby("perturbation").filter(lambda d: len(d) >= 2)
a = reps.groupby("perturbation").g_b.apply(lambda s: s.iloc[::2].mean())
b = reps.groupby("perturbation").g_b.apply(lambda s: s.iloc[1::2].mean())
print(f"replicate split-half r of batch-centred g over {len(a)} perturbations: {np.corrcoef(a, b)[0,1]:.3f}")
c_sub = md[ctrl].copy(); c_sub["g"] = g[ctrl]
c_sub["g_b"] = c_sub.g - c_sub.groupby("batch").g.transform("mean")
print(f"within-batch sd of g: ctrl {c_sub.g_b.std():.3f}  vs pert {sub.g_b.std():.3f}")
print(f"delta g (pert - its batch's ctrl mean): sd {sub.dg.std():.3f}; "
      f"|dg| > 2 sd(ctrl within batch): {(sub.dg.abs() > 2*c_sub.g_b.std()).mean():.3f} of pert samples (5% expected by noise)")
pm = sub.groupby("perturbation").dg.mean()
print(f"per-perturbation mean dg: pct1/50/99 {np.round(np.percentile(pm,[1,50,99]),2)}")
for tp in ["6 h", "24 h", "48 h"]:
    t = sub.timepoint == tp; tc = c_sub.timepoint == tp
    print(f"  {tp}: pert dg median {sub.dg[t].median():+.3f} sd {sub.dg[t].std():.3f} | ctrl within-batch sd {c_sub.g_b[tc].std():.3f}")

print("\n== 3. shape of the axis (loadings) ==")
def slopes(Zs, gs):
    gc = gs - gs.mean(); Zc = Zs - Zs.mean(1, keepdims=True)
    return Zc @ gc / (gc @ gc)
def pc1(Zs):
    Zc = Zs - Zs.mean(1, keepdims=True)
    u, s, vt = svds(Zc, k=1)
    return u[:, 0], s[0]**2 / (Zc**2).sum()
def batch_centre(Zs, gs, batches):
    Zc = Zs.copy(); gc = gs.copy()
    for bt in np.unique(batches):
        i = batches == bt
        Zc[:, i] -= Zc[:, i].mean(1, keepdims=True); gc[i] -= gc[i].mean()
    return Zc, gc
b_all = slopes(Z, g)
b_ctrl = slopes(Z[:, ctrl], g[ctrl])
bat = md.batch.to_numpy()
Zcb, gcb = batch_centre(Z[:, ctrl], g[ctrl], bat[ctrl])
b_ctrl_wb = slopes(Zcb, gcb)
b_pert = slopes(Z[:, ~ctrl], g[~ctrl])
print(f"corr(b_all, b_ctrl) {np.corrcoef(b_all, b_ctrl)[0,1]:.4f}   corr(b_all, b_ctrl within-batch) {np.corrcoef(b_all, b_ctrl_wb)[0,1]:.4f}   corr(b_all, b_pert) {np.corrcoef(b_all, b_pert)[0,1]:.4f}")
print(f"b_all  mean {b_all.mean():.3f} sd {b_all.std():.3f}; b_ctrl mean {b_ctrl.mean():.3f} sd {b_ctrl.std():.3f}")
for name, Zs in [("all", Z), ("ctrl", Z[:, ctrl]), ("ctrl within-batch", Zcb), ("pert", Z[:, ~ctrl])]:
    u, f = pc1(Zs)
    print(f"PC1 variance fraction, {name}: {f:.3f}   |corr(PC1 loading, b_all)| {abs(np.corrcoef(u, b_all)[0,1]):.4f}")

print("\n== 4. residual after removing g, ctrl-fitted vs all-fitted slope ==")
gc_all = g - g.mean()
for name, b, mu_g in [("b_all", b_all, g.mean()), ("b_ctrl", b_ctrl, g[ctrl].mean())]:
    R = Z - np.outer(b, g - mu_g)
    Rc = R - R.mean(1, keepdims=True)
    u, f = pc1(Rc)
    gr = R.mean(0)
    print(f"{name}: remaining var of row-mean {gr.var():.4f}, residual PC1 fraction {f:.3f}, "
          f"total var left {(Rc**2).sum()/(Z**2).sum():.3f}")
