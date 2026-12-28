"""Scanpy pipeline. Usage: scanpy_pipeline.py <data_dir> <out_dir>"""

import os
import sys
import time
from contextlib import contextmanager
from pathlib import Path

import anndata as ad
import dask
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import zarr
from openTSNE import TSNE

data, out = Path(sys.argv[1]), Path(sys.argv[2])
THREADS = 8
sc.settings.n_jobs = THREADS
# V2 defaults: seurat_v3 HVG on counts, igraph leiden, illico wilcoxon with tie
# correction, obsm keys without the X_ prefix; strings are accessors ("obs.x")
sc.settings.preset = sc.Preset.ScanpyV2Preview

steps = open(out / "steps.csv", "w")
steps.write("step,start,end\n")


@contextmanager
def step(name):
    start = time.time()
    yield
    steps.write(f"{name},{start},{time.time()}\n")
    steps.flush()
    print(f">>> {name}: {time.time() - start:.1f} s <<<", flush=True)


INPUT = os.environ.get("INPUT", "mtx")
# dask_zarr: the dask path over DGE.zarr instead of DGE.h5ad
DASK = INPUT in ("dask", "dask_zarr")
# scbix (scbench-scbix image) swaps in its own h5ad, zarr and mtx readers,
# ann-search NNDescent for the kNN, manifolds-rs UMAP and tSNE, and its Wilcoxon
# DGE; every other step is Scanpy's
SCBIX = os.environ.get("SCBIX") == "1"
if SCBIX:
    import scbix as sb
# simulated data: DGE on the true groups, plus the outputs score.py needs.
# Real data: DGE one-vs-rest over samples, a workload that is the same for
# every tool, unlike their clusters.
TRUTH = (data / "cells_truth.tsv.gz").exists()
DGE_COL = "Group" if TRUTH else os.environ.get("DGE_COL", "sample")
BATCH_COL = os.environ.get("BATCH_COL", "sample")
# Parse 10M: each of DGE_CASES against DGE_REF instead of one-vs-rest
DGE_CASES = [c for c in os.environ.get("DGE_CASES", "").split(",") if c]
DGE_REF = os.environ.get("DGE_REF", "")

with step("load"):
    if INPUT == "h5ad":
        adata = (sb.io if SCBIX else sc.io).read_h5ad(data / "DGE.h5ad")
    elif INPUT == "zarr":
        adata = (sb.io if SCBIX else ad).read_zarr(data / "DGE.zarr")
    elif INPUT == "dask_zarr":
        chunk = int(os.environ.get("CHUNK", "50000"))
        f = zarr.open_group(data / "DGE.zarr", mode="r")
        adata = ad.AnnData(obs=ad.io.read_elem(f["obs"]), var=ad.io.read_elem(f["var"]))
        adata.X = ad.experimental.read_elem_lazy(f["X"], chunks=(chunk, adata.n_vars))
    elif INPUT == "dask":
        # X stays on disk as a dask array of CSR row chunks; obs and var are small
        chunk = int(os.environ.get("CHUNK", "50000"))
        with h5py.File(data / "DGE.h5ad") as f:
            adata = ad.AnnData(obs=ad.io.read_elem(f["obs"]), var=ad.io.read_elem(f["var"]))
            adata.X = ad.experimental.read_elem_lazy(f["X"], chunks=(chunk, adata.n_vars))
    else:
        adata = (sb.io if SCBIX else sc.io).read_mtx(data / "DGE.mtx.gz")
        adata.obs = pd.read_csv(data / "cell_metadata.csv", index_col=0)
        adata.var = pd.read_csv(data / "all_genes.csv", index_col=0)
    # same pre-filter as bixverse: genes first, then cells
    sc.pp.filter_genes(adata, min_cells=5)
    sc.pp.filter_cells(adata, min_genes=100)
    sc.pp.filter_cells(adata, min_counts=250)

with step("qc"):
    # the simulated h5ad has no gene_name column; its ids are the names
    names = adata.var["gene_name"] if "gene_name" in adata.var else adata.var_names.to_series()
    adata.var["mt"] = names.str.startswith("MT-").values
    if DASK:
        # calculate_qc_metrics peaks at 16.6 GB transiently on 500k cells under
        # dask (independent of chunk size); the three per-cell sums QC needs,
        # as per-block reductions, peak at 6.2 GB
        def per_row(a, fn):
            return a.map_blocks(
                lambda b: np.asarray(fn(b)).reshape(-1, 1),
                dtype=np.float64,
                chunks=(a.chunks[0], (1,)),
            )

        total, ngenes, mt = (
            np.asarray(v).ravel()
            for v in dask.compute(
                per_row(adata.X, lambda b: b.sum(axis=1)),
                per_row(adata.X, lambda b: np.diff(b.indptr)),
                per_row(adata.X[:, adata.var["mt"].values], lambda b: b.sum(axis=1)),
            )
        )
        adata.obs["total_counts"] = total
        adata.obs["n_genes_by_counts"] = ngenes
        adata.obs["pct_counts_mt"] = 100 * mt / total
    else:
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False)
    keep = (
        (adata.obs["pct_counts_mt"] < 5)
        & (adata.obs["total_counts"] >= 750)
        & (adata.obs["n_genes_by_counts"] >= 250)
    ).values
    adata = adata[keep].copy()

# seurat_v3 HVG works on the raw counts, so it sits before normalisation
with step("hvg"):
    sc.pp.highly_variable_genes(adata, n_top_genes=2000)

with step("normalise"):
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

with step("pca"):
    sc.pp.pca(adata, n_comps=30)
    if DASK:
        # the projection stays lazy until computed
        adata.obsm["pca"] = np.asarray(adata.obsm["pca"].compute())

with step("harmony"):
    sc.pp.harmony_integrate(adata, f"obs.{BATCH_COL}")

with step("knn_snn"):
    if SCBIX:
        sc.pp.neighbors(
            adata, use="obsm.pca_harmony", transformer=sb.knn.NNDescentIndex(n_neighbors=15)
        )
    else:
        sc.pp.neighbors(adata, n_neighbors=15, use="obsm.pca_harmony")

with step("cluster"):
    sc.tl.leiden(adata, resolution=1.0, n_iterations=2)

with step("umap"):
    if SCBIX:
        sb.tl.umap(adata, key_added="umap")
    else:
        sc.tl.umap(adata)

# the preset's illico wilcoxon, which also runs on dask (the legacy one does not)
dge_method = os.environ.get("DGE_METHOD")
with step("dge"):
    kw = {"method": dge_method} if dge_method else {}
    if DGE_CASES:
        sub = adata[adata.obs[DGE_COL].isin([DGE_REF, *DGE_CASES]).values].copy()
        sc.tl.rank_genes_groups(
            sub, f"obs.{DGE_COL}", groups=DGE_CASES, reference=DGE_REF, n_genes=sub.n_vars, **kw
        )
    elif SCBIX:
        sb.tl.rank_genes_groups(adata, DGE_COL, n_genes=adata.n_vars)
    else:
        sc.tl.rank_genes_groups(adata, f"obs.{DGE_COL}", n_genes=adata.n_vars, **kw)


def write_emb(name, key):
    pd.DataFrame(np.asarray(adata.obsm[key]), index=adata.obs_names).to_csv(
        out / f"emb_{name}.csv.gz", index_label="cell_id"
    )


# all score.py inputs before the tSNE steps, so a tSNE timeout only loses its rows
adata.obs[["leiden"]].to_csv(out / "clusters.csv")
for c in DGE_CASES:
    df = sc.get.rank_genes_groups_df(sub, group=c)
    df.rename(columns={"names": "gene", "scores": "score"}).to_csv(out / f"dge_{c}.csv", index=False)
if TRUTH:
    df = sc.get.rank_genes_groups_df(adata, group=None)
    df.rename(columns={"names": "gene", "scores": "score"})[["group", "gene", "score"]].to_csv(
        out / "markers.csv", index=False
    )
    pd.Series(adata.var_names[adata.var["highly_variable"].values], name="gene").to_csv(
        out / "hvg.csv", index=False
    )
    for name, key in [("pca", "pca"), ("harmony", "pca_harmony"), ("umap", "umap")]:
        write_emb(name, key)

if os.environ.get("TSNE") == "0":
    print(f"cells after QC: {adata.n_obs}, clusters: {adata.obs['leiden'].nunique()}")
    sys.exit(0)

with step("tsne_default"):
    if SCBIX:
        # same engine and settings as bixverse-py's tsne_default
        sb.tl.tsne(adata, use_rep="pca_harmony", approx="barnes_hut", ann="kmknn", key_added="tsne")
    else:
        sc.tl.tsne(adata, use="obsm.pca_harmony", perplexity=30, n_jobs=THREADS)
if TRUTH:
    write_emb("tsne", "tsne")

with step("tsne_fft"):
    if SCBIX:
        sb.tl.tsne(adata, use_rep="pca_harmony", approx="fft_3k", ann="kmknn", key_added="tsne_fft")
    else:
        emb = TSNE(
            perplexity=30, negative_gradient_method="fft", n_jobs=THREADS, random_state=42
        ).fit(adata.obsm["pca_harmony"])
        adata.obsm["tsne_fft"] = np.asarray(emb)

print(f"cells after QC: {adata.n_obs}, clusters: {adata.obs['leiden'].nunique()}")
