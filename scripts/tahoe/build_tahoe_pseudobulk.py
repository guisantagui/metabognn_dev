#!/usr/bin/env python3
"""Tahoe-100M: download the expression shards, sum them into pseudobulk counts, delete the shards.

The expression table (huggingface.co/datasets/tahoebio/Tahoe-100M, CC0) is 3,388 parquet shards of
about 100 MB, 338 GB in all: one row per cell, raw counts as two lists (`genes` = token ids,
`expressions` = counts). It holds exactly the cells with pass_filter == 'full' (95,624,334). A sample
is one well (one drug at one dose) with the 50 cell lines pooled, so the pseudobulk unit is
sample x cell line: about 1,344 x 50 = 67,200 profiles.

Two steps, both in this script:

  shards   Process shards [--start, --end): for each, download it to <work>/tmp/, add its cells to
           the running sums, delete it. At most ONE shard per running task is on disk (~100 MB), so
           the 338 GB never accumulate. Writes one partial per call:
               <work>/partials/chunk_<start>_<end>.npz
           A call whose partial exists is skipped, so a failed array task can simply be resubmitted.
  merge    When every chunk is done: sum the partials per sample x cell line, check the totals, and
           write, under <work>/:
               counts_plate<k>.npz   scipy CSR (int64), rows = groups of that plate, columns = genes
               groups.tsv            one row per group: plate, row in the plate's matrix, sample,
                                     drug, dose, unit, cell line (Cellosaurus id, name, DepMap id),
                                     n_cells, total_counts, n_genes_detected
               genes.tsv             column -> token id, Ensembl id, symbol
               merge_log.txt         totals and checks
           Checks: every shard seen exactly once; total cells = the dataset's row count; with --obs,
           cells per sample x cell line equal those of obs_metadata (pass_filter == 'full').
           Add --delete-partials to remove the partials after a merge whose checks all pass.

Record layout (verified on shard 0, 2026-12-15): the first entry of every cell is a marker, token 1
with expression -2.0. Tokens below 3 are not genes and are dropped; gene tokens run 3..62712
(gene_metadata.parquet), so column = token - 3.

Usage:
  python build_tahoe_pseudobulk.py shards --start 0 --end 50
  python build_tahoe_pseudobulk.py merge --obs <scratch>/data/tahoe/metadata/obs_metadata.parquet
Launcher: launch_tahoe_pseudobulk.sh (Slurm array over chunks, then the merge).
"""
import argparse
import ast
import csv
import glob
import os
import sys
import time
import urllib.request

import numpy as np
import pyarrow.compute as pc
import pyarrow.parquet as pq
import scipy.sparse as sp

N_SHARDS = 3388
N_CELLS = 95_624_334
TOKEN_OFFSET = 3
BASE = "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/data"
PROJ = "/home/users/gsantamaria/projects/metabognn_dev"
WORK = "/scratch/users/gsantamaria/test_large_files/metabognn_dev/data/tahoe/pseudobulk"


def shard_name(i):
    return f"train-{i:05d}-of-{N_SHARDS:05d}.parquet"


def download(i, tmp_dir, retries=5):
    """Fetch one shard; return its path. A truncated file is caught when its parquet footer is read."""
    dst = os.path.join(tmp_dir, shard_name(i))
    for attempt in range(1, retries + 1):
        try:
            urllib.request.urlretrieve(f"{BASE}/{shard_name(i)}", dst + ".part")
            os.replace(dst + ".part", dst)
            pq.ParquetFile(dst).metadata  # raises if the file is incomplete
            return dst
        except Exception as e:  # network errors, truncated files
            print(f"  shard {i}: attempt {attempt} failed ({e})", flush=True)
            for f in (dst, dst + ".part"):
                if os.path.exists(f):
                    os.remove(f)
            time.sleep(10 * attempt)
    raise SystemExit(f"shard {i}: download failed {retries} times")


def reduce_table(t, n_genes):
    """One record batch -> (CSR of its groups x genes, group keys, cells per group, plate, drug per group)."""
    key = pc.binary_join_element_wise(t.column("sample"), t.column("cell_line_id"), "|")
    enc = key.combine_chunks().dictionary_encode()
    grp = enc.indices.to_numpy(zero_copy_only=False).astype(np.int64)
    keys = np.array(enc.dictionary.to_pylist(), dtype=object)
    g = t.column("genes").combine_chunks()
    e = t.column("expressions").combine_chunks()
    off = g.offsets.to_numpy()
    tok = g.values.to_numpy()[off[0]:off[-1]]
    val = e.values.to_numpy()[e.offsets.to_numpy()[0]:e.offsets.to_numpy()[-1]]
    if len(tok) != len(val):
        raise SystemExit("genes and expressions differ in length")
    rows = np.repeat(grp, np.diff(off))
    keep = tok >= TOKEN_OFFSET
    if (val[keep] < 0).any():
        raise SystemExit("negative count on a gene token")
    m = sp.coo_matrix((val[keep].astype(np.float64), (rows[keep], tok[keep] - TOKEN_OFFSET)),
                      shape=(len(keys), n_genes)).tocsr()
    first = np.full(len(keys), -1, np.int64)   # first cell of each group, for its plate and drug
    first[grp[::-1]] = np.arange(len(grp))[::-1]
    plate = np.array(t.column("plate").take(first).to_pylist(), dtype=object)
    drug = np.array(t.column("drug").take(first).to_pylist(), dtype=object)
    return m, keys, np.bincount(grp, minlength=len(keys)), plate, drug


def combine(mats, key_lists, ncell_lists, plate_lists, drug_lists):
    """Sum blocks of rows that share a key. Returns CSR (int64) and the per-key arrays."""
    keys = np.concatenate(key_lists)
    uniq, first, inv = np.unique(keys, return_index=True, return_inverse=True)
    stacked = sp.vstack(mats, format="csr")
    agg = sp.csr_matrix((np.ones(len(inv)), (inv, np.arange(len(inv)))), shape=(len(uniq), len(inv)))
    out = (agg @ stacked).tocsr()
    out.sum_duplicates()
    out.data = np.rint(out.data).astype(np.int64)
    n_cells = np.bincount(inv, weights=np.concatenate(ncell_lists), minlength=len(uniq)).astype(np.int64)
    return out, uniq, n_cells, np.concatenate(plate_lists)[first], np.concatenate(drug_lists)[first]


def run_shards(args):
    n_genes = pq.read_table(args.genes, columns=["token_id"]).num_rows
    part_dir, tmp_dir = os.path.join(args.work, "partials"), os.path.join(args.work, "tmp")
    os.makedirs(part_dir, exist_ok=True)
    os.makedirs(tmp_dir, exist_ok=True)
    end = min(args.end, N_SHARDS)
    out_f = os.path.join(part_dir, f"chunk_{args.start:05d}_{end:05d}.npz")
    if os.path.exists(out_f) and not args.overwrite:
        print(f"{out_f} exists, nothing to do (--overwrite to redo)")
        return
    mats, keys, ncells, plates, drugs, shard_rows = [], [], [], [], [], []
    t0 = time.time()
    for i in range(args.start, end):
        path = download(i, tmp_dir)
        try:
            f = pq.ParquetFile(path)
            n = 0
            for rg in range(f.metadata.num_row_groups):
                t = f.read_row_group(rg, columns=["genes", "expressions", "sample", "cell_line_id", "plate", "drug"])
                m, k, c, p, d = reduce_table(t, n_genes)
                mats.append(m); keys.append(k); ncells.append(c); plates.append(p); drugs.append(d)
                n += t.num_rows
            shard_rows.append(n)
        finally:
            os.remove(path)                      # the shard never outlives its own processing
        if len(mats) > 200:                      # keep memory flat: fold the blocks read so far
            m, k, c, p, d = combine(mats, keys, ncells, plates, drugs)
            mats, keys, ncells, plates, drugs = [m], [k], [c], [p], [d]
        print(f"shard {i}: {n} cells ({time.time() - t0:.0f}s)", flush=True)
    m, k, c, p, d = combine(mats, keys, ncells, plates, drugs)
    np.savez_compressed(out_f + ".tmp.npz", data=m.data, indices=m.indices, indptr=m.indptr, shape=m.shape,
                        keys=k.astype(str), n_cells=c, plate=p.astype(str), drug=d.astype(str),
                        shards=np.arange(args.start, end), shard_rows=np.array(shard_rows))
    os.replace(out_f + ".tmp.npz", out_f)
    print(f"wrote {out_f}: {len(k)} groups, {int(c.sum())} cells, {m.nnz} non-zero entries")


def obs_group_counts(obs_f):
    t = pq.read_table(obs_f, columns=["sample", "cell_line", "pass_filter"])
    t = t.filter(pc.equal(t.column("pass_filter").cast("string"), "full"))
    key = pc.binary_join_element_wise(t.column("sample"), t.column("cell_line").cast("string"), "|")
    vc = pc.value_counts(key.combine_chunks())
    return dict(zip(vc.field("values").to_pylist(), vc.field("counts").to_pylist()))


def run_merge(args):
    log = []

    def say(msg):
        print(msg, flush=True)
        log.append(msg)

    files = sorted(glob.glob(os.path.join(args.work, "partials", "chunk_*.npz")))
    if not files:
        raise SystemExit("no partials found")
    # First pass: the small arrays only (keys, plates, cell counts, shards). The matrices are read per plate below.
    info, shards, rows = [], [], []
    for f in files:
        z = np.load(f, allow_pickle=False)
        info.append((f, z["keys"].astype(object), z["plate"].astype(object), z["drug"].astype(object), z["n_cells"]))
        shards.append(z["shards"]); rows.append(z["shard_rows"])
    shards, rows = np.concatenate(shards), np.concatenate(rows)
    ok = True
    missing = sorted(set(range(N_SHARDS)) - set(shards.tolist()))
    dup = len(shards) - len(set(shards.tolist()))
    say(f"partials: {len(files)}; shards covered: {len(set(shards.tolist()))} of {N_SHARDS}; duplicated: {dup}")
    if missing or dup:
        ok = False
        say(f"CHECK FAILED: missing shards {missing[:20]}{' ...' if len(missing) > 20 else ''}")
    say(f"cells: {int(rows.sum())} (expected {N_CELLS})")
    if int(rows.sum()) != N_CELLS:
        ok = False
        say("CHECK FAILED: total cells differ from the dataset's row count")
    if not ok and not args.allow_incomplete:
        raise SystemExit("incomplete: rerun the missing chunks, or pass --allow-incomplete to merge anyway")

    smp = {r["sample"]: r for r in pq.read_table(args.samples).to_pylist()}
    cl = {r["Cell_ID_Cellosaur"]: r for r in pq.read_table(args.cell_lines).to_pylist()}
    genes = sorted(pq.read_table(args.genes).to_pylist(), key=lambda r: r["token_id"])
    with open(os.path.join(args.work, "genes.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["column", "token_id", "ensembl_id", "gene_symbol"])
        for r in genes:
            w.writerow([r["token_id"] - TOKEN_OFFSET, r["token_id"], r["ensembl_id"], r["gene_symbol"]])

    # Second pass, one plate at a time, so memory stays at about one plate's matrix.
    all_plates = sorted({x for _, _, p, _, _ in info for x in p.tolist()}, key=lambda x: int(x.replace("plate", "")))
    mine, n_groups, all_cells = {}, 0, []
    with open(os.path.join(args.work, "groups.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["plate", "row", "sample", "drug", "dose", "dose_unit", "cell_line_id", "cell_name",
                    "depmap_id", "n_cells", "total_counts", "n_genes_detected"])
        for plate in all_plates:
            run = None
            for f, k, p, d, c in info:
                sel = np.flatnonzero(p == plate)
                if not len(sel):
                    continue
                z = np.load(f, allow_pickle=False)
                m = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))[sel]
                block = (m, k[sel], c[sel], p[sel], d[sel])
                run = block if run is None else combine(*[[a, b] for a, b in zip(run, block)])
            m, k, c, p, d = combine(*[[a] for a in run])      # sorted by key, duplicates summed
            np.savez_compressed(os.path.join(args.work, f"counts_{plate}.npz"), data=m.data,
                                indices=m.indices, indptr=m.indptr, shape=m.shape)
            total, detected = np.asarray(m.sum(1)).ravel(), np.diff(m.indptr)
            for row in range(len(k)):
                sample, cell = k[row].split("|")
                dose, unit = "", ""
                try:
                    conc = ast.literal_eval(smp[sample]["drugname_drugconc"])
                    dose, unit = conc[0][1], conc[0][2]
                except Exception:
                    pass
                meta = cl.get(cell, {})
                w.writerow([plate, row, sample, d[row], dose, unit, cell, meta.get("cell_name", ""),
                            meta.get("Cell_ID_DepMap", ""), c[row], int(total[row]), detected[row]])
            mine.update(zip(k.tolist(), c.tolist()))
            n_groups += len(k)
            all_cells.append(c)
            say(f"{plate}: {len(k)} groups, {int(c.sum())} cells, {int(total.sum())} counts, {m.nnz} non-zero entries")
    all_cells = np.concatenate(all_cells)
    say(f"groups (sample x cell line): {n_groups}; cells in groups: {int(all_cells.sum())}")
    if len(mine) != n_groups:
        ok = False
        say("CHECK FAILED: a sample x cell line group appears on more than one plate")
    if int(all_cells.sum()) != int(rows.sum()):
        ok = False
        say("CHECK FAILED: cells per group do not add up to the cells read")
    if args.obs:
        ref = obs_group_counts(args.obs)
        bad = [x for x in set(ref) | set(mine) if ref.get(x, 0) != mine.get(x, 0)]
        say(f"obs_metadata check: {len(ref)} groups there, {len(mine)} here, {len(bad)} with a different cell count")
        if bad:
            ok = False
            say(f"CHECK FAILED, e.g. {[(x, ref.get(x, 0), mine.get(x, 0)) for x in bad[:5]]}")
    say(f"median cells per group {int(np.median(all_cells))}; groups with < 50 cells: {int((all_cells < 50).sum())}")
    say("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    with open(os.path.join(args.work, "merge_log.txt"), "w") as fh:
        fh.write("command: " + " ".join(sys.argv) + "\n" + "\n".join(log) + "\n")
    if args.delete_partials and ok:
        for f in files:
            os.remove(f)
        say(f"deleted {len(files)} partials")
    elif args.delete_partials:
        say("partials kept: a check failed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="step", required=True)
    meta = os.path.join(PROJ, "data/tahoe/metadata")
    for name in ("shards", "merge"):
        s = sub.add_parser(name)
        s.add_argument("--work", default=WORK, help="output directory on scratch")
        s.add_argument("--genes", default=os.path.join(meta, "gene_metadata.parquet"))
    s = sub.choices["shards"]
    s.add_argument("--start", type=int, required=True)
    s.add_argument("--end", type=int, required=True, help="exclusive")
    s.add_argument("--overwrite", action="store_true")
    s = sub.choices["merge"]
    s.add_argument("--samples", default=os.path.join(meta, "sample_metadata.parquet"))
    s.add_argument("--cell-lines", default=os.path.join(meta, "cell_line_metadata.parquet"))
    s.add_argument("--obs", default=None, help="obs_metadata.parquet: check cells per sample x cell line")
    s.add_argument("--allow-incomplete", action="store_true")
    s.add_argument("--delete-partials", action="store_true")
    args = ap.parse_args()
    (run_shards if args.step == "shards" else run_merge)(args)


if __name__ == "__main__":
    main()
