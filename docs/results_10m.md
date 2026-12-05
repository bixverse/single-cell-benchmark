# Results: 10M cells

Work in progress: one test run so far (below). The step up from [1M](results_1m.md): the
Parse Biosciences 10M PBMC data set, 12 donors treated with 90 cytokines plus
a PBS control, in one experiment and one h5ad. It replaces the Tahoe-100M
two-plate run planned earlier: a real donor batch effect for Harmony to
remove, cell type labels to score against, and one file, so every framework
loads the same way.

## Data

`20260203_Parse_10M_PBMC_cytokines.h5ad` from
[Parse](https://www.parsebiosciences.com/datasets/10-million-human-pbmcs-in-a-single-experiment/),
CC BY-NC 4.0.

- 9,697,974 cells x 40,352 genes, already filtered by Parse.
- Raw counts, CSR. 18.8 billion nonzeros (about 1,940 genes per cell).
- `X/data` float32, `X/indices` and `X/indptr` int64, gzip level 4 without
  shuffle: the layout `write_h5ad(compression="gzip")` gives, so it is used as
  shipped. 44.4 GB on disk; held in memory, about 226 GB.
- Gene symbols as var names, no duplicates, 29 `MT-` genes.
- obs: `donor` (12), `cytokine` (91 values, PBS included), `treatment` (PBS or
  cytokine), `cell_type` (18), `sample`, plus Parse's own QC columns.

At that size nothing that holds the counts in memory fits a 48 GB cap; only
the out-of-core designs run, plus one brisc attempt to show where in-memory
ends. Parse's own Scanpy tutorial on this file took about 13 h on a large
machine (Harmony 5 h 18 min, UMAP 2 h 25 min).

## Plan

- Docker, 8 cores, 48 GB cap, 5 h wall per run, one framework per window,
  cold file cache.
- Steps: load, QC (MT computed by each framework, cut to be set from the
  distribution), HVG, PCA, Harmony on `donor`, kNN/sNN, Leiden, DGE on a fixed
  list of cytokines against PBS, UMAP last, so a timeout only loses UMAP.
- Scores: cluster ARI against `cell_type`, donor mixing after Harmony.
- Frameworks: bixverse (R and Python), Scanpy dask (t-test DGE), CyteArc,
  Seurat + BPCells, brisc. Then bixverse natively on the CPU against wgpu and
  MLX.

## First test run: bixverse-py natively on MLX

One run, not a benchmark row: native macOS (Apple Silicon, 10 cores, 64 GB,
no memory cap), cold file cache, `BACKEND=mlx TOOL=py scripts/run_native.sh
parse_10m` (`pipelines/bixverse_10m.py`). bixverse 0.5.1 with bixverse-gpu
built from `py-v0.5.1` with the `mlx` feature. QC as at 1M (MT < 5%, library
size >= 750, >= 250 genes), Harmony on `donor`, DGE of IFN-gamma, IFN-beta,
TNF-alpha, IL-4 and IL-2 each against PBS (Wilcoxon), UMAP, then markers on
`cell_type` under a 45 min budget. No tSNE. PCA, Harmony, kNN and the k-means
of `cluster_fast` run on MLX; UMAP on wgpu (the Python GPU embeddings have no
MLX path); Leiden and DGE on the CPU.

9,697,974 cells loaded (18.83 billion non-zeros), 9,284,886 after QC; 37
Leiden clusters, 20 fast clusters.

| step | s | sampled RSS GB |
|---|---|---|
| load (h5ad to store, CSR to CSC in 19 phases) | 385.4 | 36.5 |
| qc | 21.1 | 33.6 |
| hvg | 17.2 | 21.7 |
| pca (MLX, block Lanczos, 30 PCs) | 27.6 | 18.7 |
| harmony (MLX) | 19.3 | 9.4 |
| knn_snn (MLX NNDescent) | 58.0 | 16.4 |
| cluster (Leiden) | 72.8 | 26.5 |
| cluster_fast (qd) | 25.7 | 27.9 |
| dge (5 cytokines against PBS) | 113.1 | 49.8 |
| umap (wgpu) | 378.4 | 44.9 |
| markers on `cell_type` (18 groups) | 78.0 | 37.3 |
| **total** | **1202 (20.0 min)** | |

Peak memory footprint (`/usr/bin/time -l`) 66.8 GB, above the machine's
64 GB, so the run used compressed memory or swap, around the DGE and UMAP
steps. Sampled RSS includes resident pages of the memory-mapped store files,
so it overstates the heap; the split was not measured. On-disk store 45 GB.

The HVG matrix holds 1.23 billion non-zeros after QC. wgpu fails at PCA on
it, cleanly: `A GPU buffer of 4905779144 bytes exceeds this device's
per-binding limit of 4294967292 bytes` (one 4 B array of the HVG matrix; run
without a cold cache, `results/parse_10m/bixverse_py_gpu/`). MLX has its own
ceiling at 2^31 non-zeros per array. Splitting the GPU PCA matrix into row
blocks would lift both; not done yet.
