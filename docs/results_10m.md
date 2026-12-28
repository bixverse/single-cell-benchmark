# Results: 10M cells

The [Docker runs](#docker-runs) and the [native CPU and GPU
runs](#native-runs-cpu-against-gpu) are in, with the clusterings
[scored](#quality) against Parse's cell types. The step up from [1M](results_1m.md): the
Parse Biosciences 10M PBMC data set, 12 donors treated with 90 cytokines plus
a PBS control, in one experiment and one h5ad. It has a real donor batch effect for Harmony to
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

At that size nothing that holds the counts in memory fits the 46 GiB cap; only
the out-of-core designs run, plus one brisc attempt to show where in-memory
ends. Parse's own Scanpy tutorial on this file took about 13 h on a large
machine (Harmony 5 h 18 min, UMAP 2 h 25 min).

## Setup

- Docker, 8 cores, 46 GiB cap (49 GB) without swap, one framework at a time,
  cold file cache. The VM has 48.9 GiB, so a 48 GiB cap would leave the system
  nothing. Memory and store sizes below are GiB.
- 60 min per step instead of the 45 min at 1M. A run is killed when no step
  finishes in that time. CyteArc and Seurat + BPCells don't make that and get 4 h
  per step.
- Steps: load, QC as at 1M (MT < 5%, library size >= 750, >= 250 genes), HVG,
  PCA, Harmony on `donor`, kNN/sNN, Leiden, DGE, UMAP. No tSNE. bixverse and
  CyteArc run DGE before UMAP, Scanpy, Seurat and brisc after it.
- DGE: IFN-gamma, IFN-beta, TNF-alpha, IL-4 and IL-2, each against PBS. 95k to
  111k cells per cytokine, 630k for PBS (before QC).
- Frameworks: bixverse-py, Scanpy dask, CyteArc, Seurat + BPCells, and brisc to
  show where in-memory ends. Then bixverse-py natively on the CPU against wgpu
  and MLX. bixverse (R) waits for its refresh.
- Scores: clusters against `cell_type`. Donor mixing after Harmony is not scored,
  as the 10M runs don't save their embeddings.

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
  Without it the load doesn't finish in time.
- CyteArc and Seurat + BPCells get 4 h per step, as 60 min is too short for them. No one
  else needs it: Scanpy and brisc run out of memory or crash.
- Everyone runs their own defaults, and for Harmony that matters: bixverse-py
  stops at its cap of 10 rounds with 4 k-means passes each (40 passes, last
  change 1.1% against a tolerance of 1%). CyteArc runs to convergence, 15
  rounds and 243 passes. So 6x the passes, on top of about 29x the time per
  pass.
- One run each, except bixverse-py at 24 GiB: its first run loaded slowly, so we
  ran it again. Nobody else got a second go. Both runs are below.
- Docker on macOS costs more here than at 1M: bixverse-py takes 862 s in
  Docker and 520 s natively, 270 of the 342 s difference in the load. The other
  frameworks likely pay for it too, but only bixverse-py ran both ways.
- brisc needs at least 150 GB for the counts. Its reader falls back to a file on
  disk when `/dev/shm` is too small, so it dies with a bus error (exit code -7
  of a reader process), not a clean out-of-memory kill. We think the VM disk
  fills up; not confirmed.

## Docker runs

25 to 28 December 2026, versions as at [1M](results_1m.md).
9,284,886 cells after QC in both runs that finished. bixverse-py is through in
14 min, CyteArc in 6.5 h: 27x slower at about the same memory. Nobody else
finishes at the 46 GiB cap.

![Wall time and peak memory at 10M cells in Docker](figures/parse_10m_overview.png)

![Memory over the run for bixverse-py, CyteArc, Scanpy dask and Seurat with BPCells](figures/parse_10m_memory.png)

![Wall time per step at 10M cells, against the fastest per step](figures/steps_heatmap_parse_10m.png)

![Peak memory per step at 10M cells, against the leanest per step](figures/steps_memory_heatmap_parse_10m.png)

| step (s) | bixverse-py h5ad | Scanpy dask zarr | CyteArc h5ad (4 h limit) | Seurat BPCells h5ad (4 h limit) | brisc h5ad |
|---|---|---|---|---|---|
| load | 485.6 | 560.9 | 1319.3 | 1458.0 | **error 1** |
| qc | 10.9 | 97.3 | 0.9 | 122.1 | - |
| normalise | n/a | 0.0 | 374.8 | 75.9 | - |
| hvg | 19.3 | 423.8 | 204.7 | 425.5 | - |
| pca | 36.5 | 235.2 | 491.8 | 8153.3 | - |
| harmony | 26.9 | 65.0 | 4533.4 | 1072.9 | - |
| knn_snn | 90.6 | 194.7 | 3444.5 | 1233.0 | - |
| cluster | 48.8 | **OOM** | 73.4 | **OOM** | - |
| cluster_fast (qd) | 123.1 | n/a | n/a | n/a | n/a |
| dge | 40.6 | - | 875.3 | - | - |
| umap | 103.1 | - | 12088.9 | - | - |
| **total** | **862** | failed | **23407** | failed | failed |
| **peak GiB** | **22.1** | **45.9** | **20.3** | **45.9** | **2.1** |
| on-disk store GiB | 42.9 | 0.0 | 110.5 | 59.0 | 0.0 |
| Leiden clusters | 35 | - | 30 | - | - |

As at 1M, `cluster_fast` stays out of the total (985 s with it). Peak and store
of a failed run are up to the point it died. No run swapped.

- **bixverse-py fits in 24 GiB too.** With `MEM=24g MEMSWAP=24g` it finishes in
  758 and 988 s over two runs (881 and 1,110 s with `cluster_fast`) and peaks at
  21.9 and 22.2 GiB without swap. The load makes the difference, 393 against 597
  s; we don't know why the first one was slow. The 862 s above sit in between,
  so the tighter cap costs nothing we can measure. The cap covers the container
  only: the host has 64 GB, and macOS caches files outside it. Nobody else was
  run at 24 GiB. CyteArc's peak says it could fit, Scanpy and Seurat die at 46
  already.
- **Scanpy dask** gets to the kNN graph in 1,577 s, against 670 s for
  bixverse-py. Then it dies at the 46 GiB cap in the Leiden step, 2 min in. From
  the source and the memory trace, it's the graph conversion for igraph and not
  Leiden itself: every edge goes into a Python list of tuples. Not profiled.
- **CyteArc** spends most of its time in three steps: Harmony takes 76 min, the
  kNN 57 min and UMAP 3 h 21 min.
- **Seurat + BPCells** needs 2 h 16 min for PCA and gets to the sNN graph in
  12,541 s, 3.5 h. Then it dies
  at the 46 GiB cap in the Leiden step (`FindClusters`, `algorithm = 4`), under
  2 min in. BPCells does its job: the peak is 13.2 GiB up to PCA. Harmony and the
  graph take it to 32.5 GiB, and Leiden goes from 21 GiB to the cap in about 20 s.
  Whether that's the igraph conversion or Leiden itself we haven't checked.
- **brisc** dies at the load after writing about 150 GB: a reader process fails
  with exit code -7. The peak doesn't show what it needs.

The clusterings are scored [below](#quality).

## Native runs: CPU against GPU

![bixverse-py natively at 10M cells: seconds per step, total and peak footprint for CPU, wgpu and MLX](figures/parse_10m_native.png)

28 December 2026, one run each bar the CPU: bixverse-py 0.7.0 and bixverse-gpu
0.7.0 on macOS (M1 Max, 64 GB, 8 threads, no memory cap), same h5ad, cold file
cache, `TOOL=py BACKEND=cpu|wgpu|mlx scripts/run_native.sh parse_10m`. All three
keep the 9,284,886 cells of the Docker runs. The CPU row is the third run: the
first two started right after a Docker run and loaded slowly, 672 and 646 s in
total ([methods](methods.md#caveats)).

| step (s) | native CPU | native wgpu | native MLX |
|---|---|---|---|
| load | 215.7 | 220.7 | 220.2 |
| qc | 6.0 | 6.3 | 6.2 |
| hvg | 14.2 | 16.3 | 15.2 |
| pca | 32.9 | 70.5 | 28.3 |
| harmony | 26.6 | 15.9 | 17.6 |
| knn_snn | 82.9 | 61.2 | 54.7 |
| cluster | 43.0 | 41.3 | 41.5 |
| cluster_fast (qd) | 89.2 | 27.1 | 25.2 |
| dge | 27.7 | 27.3 | 27.5 |
| umap | 71.4 | 33.9 | 37.1 |
| **total** | **520** | **493** | **448** |
| **peak footprint GiB** | **30.4** | **49.0** | **42.2** |
| on-disk store GiB | 42.9 | 42.9 | 42.9 |
| Leiden clusters | 35 | 37 | 37 |

- **The GPU still barely pays.** 1.1x for wgpu and 1.2x for MLX over the same
  pipeline on the CPU. Load, QC, HVG, Leiden and DGE run the same CPU code in
  every row and make up 59% of the CPU total, load alone 41%.
- **PCA is where the backends part.** The SVD takes 24 s on the CPU, 61 s on
  wgpu and 19 s on MLX. The HVG matrix doesn't fit one wgpu buffer at this size,
  so wgpu works on it in blocks. How much of the gap that explains is not
  measured.
- **Harmony, kNN and UMAP are 1.4x to 2.1x faster on the GPU.** UMAP runs on wgpu
  in the MLX row too, so 34 against 37 s is run-to-run noise or what MLX still
  holds in memory; not checked.
- **It costs memory.** 12 to 19 GiB more than the CPU. The footprint is another
  metric than the Docker peak, so the two don't compare.
- **The backends agree as well as the CPU agrees with itself.** ARI between the
  Leiden labels: 0.68 to 0.74 between the four CPU runs (three in Docker, one
  native). wgpu against those 0.66 to 0.79, MLX 0.68 to 0.76.

What that means against the cell types is in [Quality](#quality).

## Quality

The clusters against Parse's own `cell_type` (18 types), from
`scripts/score_10m.py`. That is an annotation, not a truth. Purity is the share of cells whose type is the most common one in
their cluster. F1 is per cell type, for its best-matching cluster. Scanpy, Seurat
and brisc have no clusters to score.

| run | step | clusters | ARI | NMI | purity | mean F1 | ARI donor |
|---|---|--:|--:|--:|--:|--:|--:|
| bixverse-py Docker | Leiden | 35 | 0.366 | 0.647 | 0.788 | 0.730 | 0.019 |
| bixverse-py Docker, 24 GiB cap | Leiden | 34 | **0.393** | 0.657 | 0.789 | 0.754 | 0.021 |
| bixverse-py Docker, 24 GiB cap, rerun | Leiden | 37 | 0.358 | 0.642 | 0.751 | 0.733 | 0.020 |
| bixverse-py native CPU | Leiden | 35 | 0.356 | 0.635 | 0.744 | 0.714 | 0.020 |
| bixverse-py native wgpu | Leiden | 37 | 0.386 | 0.652 | 0.787 | **0.782** | 0.021 |
| bixverse-py native MLX | Leiden | 37 | 0.361 | 0.644 | 0.765 | 0.735 | 0.020 |
| CyteArc Docker | Leiden | 30 | 0.377 | **0.694** | **0.856** | 0.753 | 0.021 |
| bixverse-py Docker | cluster_fast (qd) | 23 | 0.504 | 0.690 | 0.789 | 0.685 | 0.023 |
| bixverse-py Docker, 24 GiB cap | cluster_fast (qd) | 22 | 0.493 | 0.680 | 0.768 | 0.668 | 0.023 |
| bixverse-py Docker, 24 GiB cap, rerun | cluster_fast (qd) | 22 | 0.475 | 0.671 | 0.753 | 0.641 | 0.022 |
| bixverse-py native CPU | cluster_fast (qd) | 23 | 0.513 | 0.694 | 0.793 | 0.688 | 0.023 |
| bixverse-py native wgpu | cluster_fast (qd) | 20 | 0.487 | 0.675 | 0.736 | 0.601 | 0.023 |
| bixverse-py native MLX | cluster_fast (qd) | 22 | 0.513 | 0.690 | 0.782 | 0.639 | 0.023 |

Bold is the best of the Leiden rows.

- **CyteArc has the cleaner clusters.** Purity 0.86 with 30 clusters, against 0.74
  to 0.79 with 34 to 37 for bixverse-py, and the higher NMI. ARI is level. The gap
  is naive against memory T cells: 8 to 10% of all cells are CD4 naive in a mostly
  CD4 memory cluster or the other way round in bixverse-py, 5% in CyteArc. It
  holds in all six bixverse-py runs, so it isn't run-to-run noise.
  We haven't tested why, see [below](#why-is-cytearc-cleaner).
- **ARI is low for everyone (0.36 to 0.39)** because Leiden at resolution 1 splits
  the big T cell and monocyte types into several clusters. The fast clustering
  scores higher (0.48 to 0.51) with 20 to 23 clusters, but it loses rare types:
  the worst F1 is 0.01 to 0.03, against 0.29 to 0.31 for Leiden.
- **Reruns move single cell types around.** The MAIT cells keep a cluster of
  their own in four bixverse-py runs (F1 0.77 to 0.80), and don't in the other two
  (0.44 to 0.45). Those two are CPU runs, but two more CPU runs keep them, so it's
  not the backend. Don't read much into differences
  between the bixverse-py rows.
- **B cells, NK, CD16 monocytes and dendritic cells are easy**, F1 0.85 and up
  everywhere. NKT is hard for everyone (0.29 to 0.34).
- **No donor clusters.** ARI against the donor is 0.02 in every run.

### Why is CyteArc cleaner?

Not tested. Both take 2,000 HVGs, scale them, keep 30 PCs, use k = 15 and run
Leiden at resolution 1. These are the differences we know of
([methods](methods.md#workflow)), any of which could do it, alone or together:

- **The graph.** CyteArc clusters a UMAP-style fuzzy graph, bixverse-py a Jaccard
  sNN pruned at 1/16. Resolution 1 doesn't mean the same on both.
- **The kNN.** hnswlib against NNDescent, both approximate. Recall at this size is
  not measured for either.
- **Harmony.** CyteArc runs to convergence (243 k-means passes), bixverse-py stops
  at its cap (40).
- **Normalisation.** CyteArc scales to 1,000 counts over the HVGs, bixverse-py to
  10,000 over all genes.
- **The HVGs.** Each picks its own 2,000. The overlap is not measured.

Everyone keeps their defaults in the benchmark, so finding out would take separate
runs that swap one of these at a time.
