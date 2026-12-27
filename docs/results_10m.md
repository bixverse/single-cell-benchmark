# Results: 10M cells

Work in progress: the [Docker runs](#docker-runs) are in, the quality scores and
the native CPU, wgpu and MLX rows are not. The step up from [1M](results_1m.md): the
Parse Biosciences 10M PBMC data set, 12 donors treated with 90 cytokines plus
a PBS control, in one experiment and one h5ad. It replaces the Tahoe-100M
two-plate run planned earlier: a real donor batch effect for Harmony to
remove, cell type labels to score against, and one file for every framework
(converted to Zarr for Scanpy dask).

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

- Docker, 8 cores, 46 GB cap without swap, one framework at a time, cold file
  cache. The VM has 48.9 GB, so a 48 GB cap would leave the system nothing.
- 60 min per step instead of the 45 min at 1M. A run is killed when no step
  finishes in that time. CyteArc and Seurat + BPCells hit it and get a second
  run at 4 h per step.
- Steps: load, QC as at 1M (MT < 5%, library size >= 750, >= 250 genes), HVG,
  PCA, Harmony on `donor`, kNN/sNN, Leiden, DGE, UMAP. No tSNE. bixverse and
  CyteArc run DGE before UMAP, Scanpy, Seurat and brisc after it.
- DGE: IFN-gamma, IFN-beta, TNF-alpha, IL-4 and IL-2, each against PBS. 95k to
  111k cells per cytokine, 630k for PBS (before QC).
- Frameworks: bixverse-py, Scanpy dask, CyteArc, Seurat + BPCells, and brisc to
  show where in-memory ends. Then bixverse natively on the CPU against wgpu and
  MLX. bixverse (R) waits for its refresh.
- Scores: cluster ARI against `cell_type`, donor mixing after Harmony. Not
  implemented yet.

omicverse from disk is out: its COSG on a two-group subset of the h5ad ran out
of memory at 12 GB on 1,379 cells.

How each framework gets the contrast:

| framework | DGE against PBS |
|---|---|
| bixverse-py | `find_markers` on the two groups, Wilcoxon |
| Scanpy dask | `rank_genes_groups` with `reference="PBS"` on the cells of the six conditions, Wilcoxon |
| CyteArc | `markers.search` on the cells of each pair, Mann-Whitney |
| Seurat + BPCells | `FindMarkers` on the cells of the six conditions, Wilcoxon; the gene-major copy covers those cells only |
| brisc | `find_markers` on the cells of each pair, no test |

On the first 20,000 cells, bixverse, Scanpy, CyteArc and Seurat rank the genes
alike (Spearman 0.88 to 1.0 per cytokine).

What could bias it:

- Scanpy dask reads a Zarr store converted beforehand (`scripts/prep_10m.py`),
  and the conversion is not timed. Everyone else loads the gzipped h5ad. This
  favours Scanpy.
- BPCells makes its own copy of the h5ad before filtering, inside the load step.
  Without it the load timed out (below).
- CyteArc and Seurat + BPCells get 4 h per step after failing at 60 min. No one
  else needed it: Scanpy and brisc ran out of memory or crashed.
- Everyone runs their own defaults, and for Harmony that matters: bixverse-py
  stops at its cap of 10 rounds with 4 k-means passes each (40 passes, last
  change 1.1% against a tolerance of 1%). CyteArc runs to convergence, 15
  rounds and 243 passes. So 6x the passes, on top of about 29x the time per
  pass.
- One run each, no repeats.
- brisc needs at least 150 GB for the counts. Its reader falls back to a file on
  disk when `/dev/shm` is too small, so it dies with a bus error (exit code -7
  of a reader process), not a clean out-of-memory kill. We think the VM disk
  fills up; not confirmed.
- BPCells needs about 80 GB of scratch by the end of DGE, scaled up from 20,000
  cells, on a VM disk with about 135 GB free. The sort's temporary files come on
  top and are not measured.

`results/queue_10m.sh` and `results/queue_10m_4h.sh` (not in git) run the
Docker rows.

## Docker runs

25 to 27 December 2026, one run each, versions as at [1M](results_1m.md).
9,284,886 cells after QC in both runs that finished. bixverse-py is through in
14 min, CyteArc in 6.5 h: 28x slower at about the same memory. Nobody else
finishes at the 46 GB cap.

| step (s) | bixverse-py h5ad | Scanpy dask zarr | CyteArc h5ad (4 h limit) | Seurat BPCells h5ad (4 h limit) | brisc h5ad |
|---|---|---|---|---|---|
| load | 477.2 | 560.9 | 1319.3 | 1458.0 | **error 1** |
| qc | 10.6 | 97.3 | 0.9 | 122.1 | - |
| normalise | n/a | 0.0 | 374.8 | 75.9 | - |
| hvg | 17.9 | 423.8 | 204.7 | 425.5 | - |
| pca | 35.5 | 235.2 | 491.8 | 8153.3 | - |
| harmony | 26.1 | 65.0 | 4533.4 | 1072.9 | - |
| knn_snn | 89.9 | 194.7 | 3444.5 | 1233.0 | - |
| cluster | 47.4 | **OOM** | 73.4 | **OOM** | - |
| cluster_fast (qd) | 118.8 | n/a | n/a | n/a | n/a |
| dge | 39.3 | - | 875.3 | - | - |
| umap | 98.7 | - | 12088.9 | - | - |
| **total** | **843** | failed | **23407** | failed | failed |
| **peak GB** | **21.3** | **45.9** | **20.3** | **45.9** | **2.1** |
| on-disk store GB | 42.9 | 0.0 | 110.5 | 59.0 | 0.0 |
| Leiden clusters | 34 | - | 30 | - | - |

As at 1M, `cluster_fast` stays out of the total (962 s with it). Peak and store
of a failed run are up to the point it died. No run swapped.

- **Scanpy dask** gets to the kNN graph in 1,577 s, against 657 s for
  bixverse-py. Then it dies at the 46 GB cap in the Leiden step, 2 min in. From
  the source and the memory trace, it's the graph conversion for igraph and not
  Leiden itself: every edge goes into a Python list of tuples. Not profiled.
- **CyteArc** timed out at Harmony in its 60 min run, after 2,404 s of finished
  steps. With 4 h per step Harmony takes 76 min, the kNN 57 min and UMAP 3 h
  21 min.
- **Seurat + BPCells** timed out at PCA in its 60 min run. With 4 h per step PCA
  takes 2 h 16 min and it gets to the sNN graph in 12,541 s, 3.5 h. Then it dies
  at the 46 GB cap in the Leiden step (`FindClusters`, `algorithm = 4`), under
  2 min in. BPCells does its job: the peak is 13.2 GB up to PCA. Harmony and the
  graph take it to 32.5 GB, and Leiden goes from 21 GB to the cap in about 20 s.
  Whether that's the igraph conversion or Leiden itself we haven't checked.
- **brisc** dies at the load after writing about 150 GB: a reader process fails
  with exit code -7. The peak doesn't show what it needs.

Not scored yet: cluster ARI and donor mixing are still missing, so the cluster
counts are all there is on quality.

## Earlier attempts in Docker

One run each on 19 and 20 December 2026, 45 min per step, 46 GB cap unless
stated. Not benchmark rows: the settings above came out of them.

| run | outcome | peak memory |
|---|---|---|
| bixverse-py 0.6.0 | finished, 1,035 s | 22.2 GiB |
| bixverse-py 0.6.0, 24 GB cap | finished, 973 s | 22.5 GiB |
| CyteArc | TIMEOUT at Harmony, after 2,430 s of finished steps | 20.2 GiB |
| Scanpy dask, h5ad | TIMEOUT at load | 10.1 GiB |
| Seurat + BPCells, h5ad without its own copy | TIMEOUT at load | 2.6 GiB |
| brisc 0.3.0 | reader process died at load | - |

The bixverse totals leave out the markers on `cell_type` that those runs also
did (85 and 90 s). Peak memory is cgroup anon plus shmem, as at 1M.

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
