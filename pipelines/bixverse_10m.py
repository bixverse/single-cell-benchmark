"""bixverse (Python) on the Parse 10M PBMC cytokine data, the 10M plan in
docs/results_10m.md: Harmony on donor, DGE of a fixed set of cytokines against
PBS (dge_cytokine, bixverse only), UMAP, then one-vs-rest markers on cell_type
(dge, the step every framework runs) under a wall-clock budget (MARKER_BUDGET
seconds, default 2700); past it the process dies and only that row is lost.
No tSNE at 10M. BACKEND=cpu (default), wgpu or mlx as bixverse_pipeline.py.
Usage: bixverse_10m.py <data_dir> <out_dir> <scratch_dir>"""

import os
import signal
import sys
import time
from contextlib import contextmanager
from importlib.metadata import version
from pathlib import Path

import numpy as np
import polars as pl

import bixverse as bv
import bixverse.embed
from bixverse.params import FastClusterParams, MinQualityParams, NeighboursParams

data, out, scratch = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
BACKEND = os.environ.get("BACKEND", "cpu")
GPU = BACKEND != "cpu"
if GPU:
    import bixverse_gpu as bvg
    from bixverse_gpu.params import FastClusterGpuParams, KnnGpuDefaults

    if BACKEND == "mlx":
        assert bvg.mlx_available()
print(f"bixverse {version('bixverse')}, manifolds-rs {version('manifolds-rs')}, backend {BACKEND}", flush=True)

KNN_METHOD = os.environ.get("BIX_KNN", "nndescent")
CSC_MEM_GB = float(os.environ.get("BIX_CSC_GB", "8"))
MARKER_BUDGET = int(os.environ.get("MARKER_BUDGET", "2700"))
# strong, distinct responses with ~100k cells each; PBS has 629k
CYTOKINES = ["IFN-gamma", "IFN-beta", "TNF-alpha", "IL-4", "IL-2"]
HARMONY = "harmony_gpu" if GPU else "harmony"

steps = open(out / "steps.csv", "w")
steps.write("step,start,end\n")


@contextmanager
def step(name):
    start = time.time()
    yield
    steps.write(f"{name},{start:.3f},{time.time():.3f}\n")
    steps.flush()
    print(f">>> {name}: {time.time() - start:.1f} s <<<", flush=True)


qc_params = MinQualityParams(min_unique_genes=100, min_lib_size=250, min_cells=5, target_size=1e4)

# WARM=1 reopens the store a KEEP_SCRATCH=1 run left behind instead of loading
with step("load"):
    if os.environ.get("WARM") == "1":
        sc = bv.io.load_existing(scratch / "bixverse")
    else:
        h5ad = next(data.glob("*.h5ad"))
        sc = bv.io.load_h5ad(scratch / "bixverse", h5ad, qc=qc_params, csc_mem_gb=CSC_MEM_GB)

with step("qc"):
    mt = [g for g in sc.gene_ids().astype(str).tolist() if g.startswith("MT-")]
    bv.qc.gene_set_proportions(sc, {"MT": mt})
    qc_df = sc.obs(cols=["cell_idx", "lib_size", "nnz", "MT"], filtered=True)
    keep = qc_df.filter(
        (pl.col("MT") < 0.05) & (pl.col("lib_size") >= 750) & (pl.col("nnz") >= 250)
    )["cell_idx"].to_numpy()
    sc.set_cells_to_keep(keep)

with step("hvg"):
    bv.pp.find_hvg(sc, hvg_no=2000)

# The GPU PCA holds the HVG matrix in one device CSR with a u32 indptr; MLX also
# casts nnz to i32, so past 2^31 it wraps instead of erroring. no_cells_exp
# counts before the QC cut, so this is an upper bound.
hvg_nnz = int(sc.var(indices=sc.map.hvg, cols=["no_cells_exp"])["no_cells_exp"].sum())
print(f"HVG nnz (upper bound): {hvg_nnz:_}", flush=True)
if GPU and hvg_nnz >= 2**31:
    sys.exit(f"HVG nnz {hvg_nnz:_} past the GPU PCA's 2^31 limit")

with step("pca"):
    if GPU:
        bvg.pp.calculate_pca(sc, 30, backend=BACKEND)
    else:
        bv.pp.calculate_pca(sc, 30)

# PCA=1 keeps the PCs for comparing builds (not timed)
if os.environ.get("PCA") == "1":
    np.save(out / "pca.npy", sc.cache.pca_factors)

with step("harmony"):
    if GPU:
        bvg.integrate.harmony(sc, "donor", backend=BACKEND)
    else:
        bv.integrate.harmony(sc, "donor")

with step("knn_snn"):
    if GPU:
        # k = 0 would mean sqrt(n) / 2
        bvg.graph.find_neighbours(
            sc,
            embd_to_use=HARMONY,
            knn_params=KnnGpuDefaults(k=15, knn_method="nndescent"),
            backend=BACKEND,
        )
    else:
        bv.graph.find_neighbours(
            sc, embd_to_use=HARMONY, neighbours_params=NeighboursParams(knn_method=KNN_METHOD)
        )

with step("cluster"):
    bv.graph.find_clusters(sc, res=1.0, name="leiden")

with step("cluster_fast"):
    n_centroids = int(4 * np.sqrt(sc.cache.embeddings[HARMONY].shape[0]))
    if GPU:
        fc = bvg.graph.fast_cluster(
            sc,
            embd_to_use=HARMONY,
            resolutions=(1.0,),
            fc_params=FastClusterGpuParams(n_centroids=n_centroids, algorithm="leiden"),
            verbose=False,
            backend=BACKEND,
        )
    else:
        fc = bv.graph.fast_cluster(
            sc,
            embd_to_use=HARMONY,
            resolutions=(1.0,),
            fc_params=FastClusterParams(n_centroids=n_centroids, algorithm="leiden"),
            verbose=False,
        )
    res_col = next(c for c in fc.memberships.columns if c != "cell_idx")
    sc.add_obs(fc.memberships.rename({res_col: "leiden_fast"}))

kept = sc.cells_to_keep
obs = sc.obs(indices=kept, cols=["cell_idx", "cytokine", "cell_type", "leiden", "leiden_fast"])
ids = pl.Series("cell_id", sc.cell_ids(kept).astype(str))
for col, f in [("leiden", "clusters"), ("leiden_fast", "clusters_fast")]:
    pl.DataFrame([ids, obs[col]]).write_csv(out / f"{f}.csv")

with step("dge_cytokine"):
    cyto = obs["cytokine"].cast(pl.String)
    pbs = obs.filter(cyto == "PBS")["cell_idx"].to_numpy()
    for c in CYTOKINES:
        res = bv.de.find_markers(sc, obs.filter(cyto == c)["cell_idx"].to_numpy(), pbs, verbose=False)
        res.write_csv(out / f"dge_{c}.csv")

with step("umap"):
    if GPU:
        bvg.embed.umap(sc, embd_to_use=HARMONY)
    else:
        bv.embed.umap(
            sc, embd_to_use=HARMONY, params=bv.embed.umap_defaults().set_params(randomised=False)
        )

print(f"cells after QC: {len(ids)}, clusters: {obs['leiden'].n_unique()}, fast clusters: {obs['leiden_fast'].n_unique()}", flush=True)

# SIGALRM without a Python handler terminates the process, even inside Rust
signal.alarm(MARKER_BUDGET)
with step("dge"):
    markers = bv.de.find_all_markers(sc, "cell_type", verbose=False)
markers.write_csv(out / "markers_cell_type.csv")
