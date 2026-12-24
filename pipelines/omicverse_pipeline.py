"""omicverse pipeline, h5ad input only. Usage: omicverse_pipeline.py <data_dir> <out_dir>

INPUT=h5ad reads the matrix into memory, INPUT=disk leaves it in the h5ad and
streams it (storage="disk")."""

import gzip
import os
import sys
import time
from contextlib import contextmanager
from importlib.metadata import version
from pathlib import Path

import numpy as np
import omicverse as ov
import polars as pl

data, out = Path(sys.argv[1]), Path(sys.argv[2])
THREADS = 8
INPUT = os.environ.get("INPUT", "h5ad")
STORAGE = {"h5ad": "memory", "disk": "disk"}[INPUT]
# the C++ backend reads its thread count from OMP_NUM_THREADS, set by run.sh
print(f"omicverse {version('omicverse')}, anndataoom-fast {version('anndataoom-fast')}", flush=True)
ov.settings.cpu_init()

steps = open(out / "steps.csv", "w")
steps.write("step,start,end\n")


@contextmanager
def step(name):
    start = time.time()
    yield
    steps.write(f"{name},{start},{time.time()}\n")
    steps.flush()
    print(f">>> {name}: {time.time() - start:.1f} s <<<", flush=True)


TRUTH = (data / "cells_truth.tsv.gz").exists()
DGE_COL = "Group" if TRUTH else os.environ.get("DGE_COL", "sample")
BATCH_COL = os.environ.get("BATCH_COL", "sample")

with step("load"):
    adata = ov.read(str(data / "DGE.h5ad"), storage=STORAGE)
    # same pre-filter as bixverse: genes first, then cells
    ov.pp.filter_genes(adata, min_cells=5)
    ov.pp.filter_cells(adata, min_genes=100)
    ov.pp.filter_cells(adata, min_counts=250)

# LOAD_ONLY=1: stop after the load, to compare h5ad readers
if os.environ.get("LOAD_ONLY") == "1":
    sys.exit(0)

with step("qc"):
    # var_names are Ensembl ids on PBMC; the symbols live in gene_name
    names = adata.var["gene_name"] if "gene_name" in adata.var else adata.var_names.to_series()
    is_mt = names.astype(str).str.startswith("MT-").to_numpy()
    # nUMIs and detected_genes cut with >, so one below the harness minimum;
    # min_cells and min_genes off, as the pre-filter has already run
    adata = ov.pp.qc(
        adata,
        tresh={"mito_perc": 0.05, "nUMIs": 749, "detected_genes": 249},
        mt_genes=list(adata.var_names[is_mt]),
        min_cells=0,
        min_genes=0,
        doublets=False,
    )

# preprocess is one call: normalisation, then Pearson residual HVGs on the
# counts. identify_robust would drop genes from the shared DGE universe
with step("hvg"):
    adata = ov.pp.preprocess(adata, mode="shiftlog|pearson", n_HVGs=2000, identify_robust=False)

with step("pca"):
    # the tutorials' route: everything but the markers runs on the HVG subset.
    # COSG would only rank those 2,000 genes, so it gets the full object
    full = adata
    adata = adata[:, adata.var["highly_variable_features"].to_numpy(dtype=bool)].copy()
    # anndataoom-fast 0.1.6 crashes scaling a disk-backed gene subset, which is
    # what the disk tutorial does, so that call takes the Python backend
    ov.pp.scale(adata, backend="python" if STORAGE == "disk" else None)
    ov.pp.pca(adata, layer="scaled", n_pcs=30)

with step("harmony"):
    ov.single.batch_correction(adata, batch_key=BATCH_COL, methods="harmony", n_pcs=30)

with step("knn_snn"):
    ov.pp.neighbors(adata, n_neighbors=15, use_rep="X_pca_harmony")

with step("cluster"):
    ov.pp.leiden(adata, resolution=1.0)

with step("umap"):
    ov.pp.umap(adata)

# COSG is find_markers' default and the only method that streams from disk.
# DGE_METHOD=wilcoxon runs its port of Scanpy's test instead
with step("dge"):
    ov.single.find_markers(full, groupby=DGE_COL, method=os.environ.get("DGE_METHOD") or "cosg", n_genes=full.n_vars)

ids = pl.Series("cell_id", np.asarray(adata.obs_names, dtype=str))
clusters = pl.Series("leiden", np.asarray(adata.obs["leiden"], dtype=str))
pl.DataFrame([ids, clusters]).write_csv(out / "clusters.csv")


def write_emb(name, key):
    emb = np.asarray(adata.obsm[key])
    cols = [pl.Series(f"V{i + 1}", emb[:, i]) for i in range(emb.shape[1])]
    with gzip.open(out / f"emb_{name}.csv.gz", "wb") as gz:
        pl.DataFrame([ids, *cols]).write_csv(gz)


# all score.py inputs before the tSNE step, so a tSNE timeout only loses its rows
if TRUTH:
    res = full.uns["rank_genes_groups"]
    # a DataFrame from COSG, a record array from the tests
    groups = res["names"].dtype.names if isinstance(res["names"], np.ndarray) else list(res["names"].columns)
    pl.concat(
        pl.DataFrame(
            {
                "group": [str(g)] * len(res["names"][g]),
                "gene": np.asarray(res["names"][g], dtype=str),
                "score": np.asarray(res["scores"][g]),
            }
        )
        for g in groups
    ).write_csv(out / "markers.csv")
    hvg = np.asarray(adata.var_names, dtype=str)
    pl.DataFrame({"gene": hvg}).write_csv(out / "hvg.csv")
    for name, key in [("pca", "X_pca"), ("harmony", "X_pca_harmony"), ("umap", "X_umap")]:
        write_emb(name, key)

if os.environ.get("TSNE") == "0":
    print(f"cells after QC: {len(ids)}, clusters: {clusters.n_unique()}")
    sys.exit(0)

with step("tsne_default"):
    ov.pp.tsne(adata, use_rep="X_pca_harmony", perplexity=30, n_jobs=THREADS)
if TRUTH:
    write_emb("tsne", "X_tsne")

print(f"cells after QC: {len(ids)}, clusters: {clusters.n_unique()}")
