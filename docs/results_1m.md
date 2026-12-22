# Results: up to 1M cells

Seconds per step, one repeat each. **OOM** marks the step where the container
was killed; **TIMEOUT** where no step finished for 45 min. Peak GB is cgroup
anon plus shared memory over the whole run, tSNE included. On-disk store GB is
what a run leaves in its scratch volume. Everything above the
[native runs](#native-runs-cpu-against-gpu) ran in Docker (8 cores, 24 GB);
the native runs (CPU, wgpu, MLX) are another environment and memory metric, so
they have their own tables. Setup, versions and caveats:
[methods](methods.md). The 10M run is in [results_10m](results_10m.md); what
is still to run is in [todo](todo.md).

Stack: bixverse-py 0.6.1 (manifolds-rs 0.10.0), Scanpy 1.13.0 (V2 preset),
scbix 0.3.0, scrapper 1.8.0, Seurat 6.0.1, CyteArc 1.5.0, brisc 0.3.0,
omicverse 2.5.0. Inputs are `DGE.mtx.gz`, the gzipped h5ad and, for
bixverse-py and Scanpy, a Zarr copy; every run starts from a cold file cache.

The bixverse (R) rows are an older stack: bixverse 0.9.0 with manifoldsR
0.6.0, run on 2026-11-12, so their gap to bixverse-py is stack age, not R
against Python. They get rerun after the R refresh.

Regenerate the timing tables with `uv run scripts/tables.py results <dataset>`
and the quality scores with `uv run scripts/score.py results/<dataset> data/<dataset>`.
The raw per-run files are in `results/<dataset>/<run>/`: step times
(`steps.csv`), memory samples (`mem.csv`), the run log, disk use and the
scores (`quality.csv` per data set). Embeddings, clusters and markers are not
committed; a rerun writes them.

qd: quick and dirty. `tsne_quick` is the qdtsne Barnes-Hut (theta 1, 500
iterations, depth-capped tree), not a standard Barnes-Hut tSNE.
`cluster_fast` is Leiden on k-means centroids, labels handed back to the
cells. Neither counts towards the totals.

Two DGE steps are not tests: brisc ranks by detection rate and omicverse by
COSG score. Both are marked * in the heatmaps; see
[methods](methods.md#caveats). Scanpy + scbix is Scanpy with the kNN, UMAP,
DGE and tSNE swapped for scbix's ([methods](methods.md#setup)).

## Simulation

Splat data with 24 batches, 12 groups and uneven group composition per batch,
fitted to the PBMC data ([methods](methods.md#data)).

![Time without tSNE and peak memory on the simulation](figures/scaling_splat.png)

![Wall time per step on the simulation, against the fastest per step](figures/steps_heatmap_splat.png)

![Peak memory per step on the simulation, against the leanest per step](figures/steps_memory_heatmap_splat.png)

### 100k cells (96,342 after QC)

| step | bixverse mtx | bixverse h5ad | bixverse-py mtx | bixverse-py h5ad | bixverse-py zarr | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy scbix h5ad | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 6.7 | 3.7 | 1.9 | 1.6 | 1.9 | 20.1 | 4.0 | 2.3 | 17.2 | 4.1 | 4.1 | 33.3 | 5.4 | 36.2 | 7.9 | 15.2 | 48.1 | 11.8 | 1.1 | 2.4 | 10.3 |
| qc | 0.2 | 0.2 | 0.1 | 0.0 | 0.1 | 0.6 | 0.6 | 0.5 | 2.9 | 0.7 | 0.6 | 0.2 | 0.2 | 1.7 | 1.7 | 1.2 | 0.0 | 0.0 | 0.0 | 0.5 | 0.7 |
| normalise | n/a | n/a | n/a | n/a | n/a | 1.5 | 1.5 | 1.5 | 0.0 | 0.0 | 1.5 | 0.1 | 0.1 | 0.1 | 0.1 | 0.4 | 2.9 | 2.5 | 0.0 | n/a | n/a |
| hvg | 0.3 | 0.4 | 0.2 | 0.2 | 0.2 | 2.1 | 2.0 | 2.1 | 12.5 | 3.6 | 2.1 | 0.1 | 0.1 | 2.9 | 2.9 | 2.8 | 2.1 | 2.0 | 0.1 | 2.0 | 0.8 |
| pca | 0.8 | 0.8 | 0.4 | 0.5 | 0.5 | 2.0 | 2.0 | 2.0 | 7.5 | 3.1 | 2.0 | 2.7 | 2.5 | 6.0 | 6.0 | 54.9 | 5.5 | 5.5 | 0.4 | 5.8 | 10.9 |
| harmony | 0.5 | 0.7 | 0.5 | 0.6 | 0.6 | 5.6 | 5.5 | 5.6 | 5.6 | 5.7 | 5.7 | 12.1 | 12.0 | 11.3 | 11.0 | 11.5 | 14.4 | 11.8 | 0.4 | 80.2 | 75.9 |
| knn_snn | 0.9 | 0.8 | 0.5 | 0.5 | 0.5 | 65.0 | 65.3 | 67.3 | 64.9 | 65.5 | 20.8 | 6.3 | 6.3 | 7.5 | 7.4 | 7.5 | 24.3 | 24.5 | 0.9 | 0.9 | 0.9 |
| cluster | 0.7 | 0.8 | 0.4 | 0.4 | 0.4 | 2.8 | 2.8 | 2.9 | 2.7 | 2.8 | 2.7 | 13.5 | 12.6 | 17.3 | 17.1 | 18.0 | 14.4 | 14.7 | 0.2 | 0.2 | 0.2 |
| cluster_fast (qd) | 1.0 | 1.4 | 0.3 | 0.3 | 0.3 | n/a | n/a | n/a | n/a | n/a | n/a | 17.5 | 17.6 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 3.2 | 3.3 | 0.5 | 0.5 | 0.5 | 13.2 | 13.0 | 13.4 | 12.6 | 13.2 | 0.7 | 38.2 | 37.7 | 45.3 | 44.7 | 44.8 | 83.7 | 83.6 | 0.7 | 7.8 | 7.8 |
| dge | 0.6 | 0.6 | 0.3 | 0.3 | 0.3 | 8.6 | 8.7 | 8.7 | 264.1 | 86.0 | 0.5 | 3.2 | 3.2 | 9.8 | 9.6 | 62.0 | 6.2 | 6.0 | 0.0 | 0.2 | 0.5 |
| tsne_default | 41.8 | 44.6 | 35.8 | 35.3 | 35.4 | 139.8 | 142.7 | 147.3 | 143.4 | 160.1 | 37.7 | n/a | n/a | 125.0 | 131.9 | 130.7 | n/a | n/a | n/a | 147.7 | 161.0 |
| tsne_fft | 15.4 | 16.0 | 8.4 | 8.4 | 8.6 | 35.2 | 35.7 | 35.9 | 35.9 | 36.0 | 9.4 | n/a | n/a | 29.5 | 30.0 | 30.0 | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 11.2 | 11.4 | 4.9 | 5.0 | 5.0 | n/a | n/a | n/a | n/a | n/a | n/a | 29.6 | 29.6 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **82** | **83** | **54** | **53** | **54** | **296** | **284** | **290** | **569** | **381** | **88** | **139** | **110** | **293** | **270** | **379** | **201** | **162** | **4** | **248** | **269** |
| total without tSNE | 14 | 11 | 5 | 5 | 5 | 121 | 105 | 106 | 390 | 185 | 41 | 110 | 80 | 138 | 109 | 218 | 201 | 162 | 4 | 100 | 108 |
| **peak GB** | **1.2** | **1.2** | **1.1** | **1.0** | **1.0** | **6.2** | **3.2** | **3.3** | **4.9** | **4.6** | **2.5** | **5.6** | **5.7** | **8.9** | **8.9** | **2.4** | **8.3** | **7.8** | **1.2** | **6.9** | **3.6** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| on-disk store GB | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.2 | 0.8 | 0.8 | 0.0 | 0.0 | 0.0 |

### 500k cells (482,409 after QC)

| step | bixverse mtx | bixverse h5ad | bixverse-py mtx | bixverse-py h5ad | bixverse-py zarr | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy scbix h5ad | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 27.8 | 15.1 | 8.5 | 6.8 | 8.0 | **OOM** | 19.7 | 9.5 | 78.0 | 17.9 | 19.8 | 172.6 | 21.0 | 182.7 | 34.2 | 76.6 | 204.2 | 34.6 | 4.5 | 9.6 | 48.1 |
| qc | 0.4 | 0.4 | 0.1 | 0.1 | 0.1 | - | 2.7 | 2.7 | 13.3 | 3.0 | 2.6 | 1.0 | 1.0 | 8.7 | 8.6 | 4.2 | 0.1 | 0.1 | 0.1 | 2.3 | 3.0 |
| normalise | n/a | n/a | n/a | n/a | n/a | - | 3.0 | 3.1 | 0.0 | 0.0 | 3.0 | 0.4 | 0.4 | 0.7 | 0.7 | 1.9 | 12.4 | 12.2 | 0.2 | n/a | n/a |
| hvg | 0.5 | 0.5 | 0.4 | 0.3 | 0.3 | - | 4.6 | 4.6 | 53.3 | 14.6 | 4.7 | 0.4 | 0.5 | 15.5 | 16.0 | 12.4 | 6.5 | 6.4 | 0.3 | 4.2 | 3.2 |
| pca | 1.9 | 1.8 | 1.2 | 1.1 | 1.1 | - | 10.0 | 10.1 | 28.4 | 9.2 | 10.1 | 17.9 | 17.4 | **OOM** | **OOM** | 289.4 | 24.2 | 24.1 | 2.0 | **OOM** | 50.3 |
| harmony | 1.6 | 1.6 | 1.4 | 1.4 | 1.3 | - | 7.6 | 7.5 | 7.4 | 7.6 | 7.3 | 62.9 | 62.9 | - | - | 59.4 | 47.7 | 47.4 | 0.9 | - | 487.2 |
| knn_snn | 4.8 | 5.0 | 3.2 | 3.2 | 3.2 | - | 69.3 | 68.2 | 68.1 | 71.4 | 25.8 | 39.3 | 39.2 | - | - | 43.6 | 153.3 | 152.9 | 6.3 | - | 8.3 |
| cluster | 2.8 | 2.9 | 1.5 | 1.6 | 1.5 | - | 19.2 | 19.8 | 19.0 | 20.0 | 18.4 | 94.3 | 90.7 | - | - | 109.5 | 16.1 | 16.2 | 0.7 | - | 1.3 |
| cluster_fast (qd) | 14.2 | 15.1 | 1.6 | 1.6 | 1.7 | n/a | n/a | n/a | n/a | n/a | n/a | 194.4 | 191.9 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 20.4 | 20.5 | 2.6 | 2.6 | 2.6 | - | 57.9 | 57.5 | 58.2 | 60.6 | 3.1 | 173.6 | 176.7 | - | - | 246.0 | 421.8 | 422.6 | 3.1 | - | 39.4 |
| dge | 2.2 | 2.2 | 1.5 | 1.5 | 1.4 | - | 20.1 | 20.0 | 1122.9 | 313.2 | 2.3 | 17.9 | 18.0 | - | - | 302.6 | 12.5 | 12.5 | 0.1 | - | 1.9 |
| tsne_default | 217.6 | 220.7 | 225.8 | 228.8 | 223.6 | - | 1213.4 | 1275.3 | 1272.2 | 1288.0 | 255.9 | n/a | n/a | - | - | 1282.1 | n/a | n/a | n/a | - | **error 1** |
| tsne_fft | 39.5 | 39.8 | 49.7 | 49.8 | 49.2 | - | 151.7 | 149.4 | 162.0 | 151.4 | 71.6 | n/a | n/a | - | - | 142.3 | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 24.9 | 24.9 | 35.5 | 35.4 | 35.4 | n/a | n/a | n/a | n/a | n/a | n/a | 187.9 | 185.8 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **344** | **335** | **331** | **333** | **328** | failed | **1579** | **1628** | **2883** | **1957** | **425** | **768** | **614** | failed | failed | **2570** | **899** | **729** | **18** | failed | failed |
| total without tSNE | 62 | 50 | 20 | 19 | 20 | failed | 214 | 203 | 1449 | 517 | 97 | 580 | 428 | failed | failed | 1146 | 899 | 729 | 18 | failed | 643 |
| **peak GB** | **4.5** | **4.3** | **4.3** | **4.3** | **4.2** | **23.9** | **12.8** | **12.8** | **15.0** | **14.3** | **12.8** | **23.9** | **23.9** | **23.9** | **23.9** | **6.0** | **10.4** | **11.2** | **5.9** | **23.9** | **4.7** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 3.6 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 2.2 | 2.3 | 3.9 | 2.9 | 0.0 | 0.0 | 0.0 | 0.0 | 2.7 | 0.0 |
| on-disk store GB | 1.4 | 1.4 | 1.4 | 1.4 | 1.4 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 6.2 | 4.2 | 4.2 | 0.0 | 0.0 | 0.0 |

### 1M cells (964,763 after QC)

| step | bixverse mtx | bixverse h5ad | bixverse-py mtx | bixverse-py h5ad | bixverse-py zarr | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy scbix h5ad | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 59.9 | 30.4 | 16.9 | 14.2 | 14.4 | **OOM** | 46.0 | 24.9 | 151.3 | 25.3 | 42.9 | **OOM** | **OOM** | **OOM** | **OOM** | 159.3 | 436.4 | 63.0 | 9.0 | 30.4 | 95.4 |
| qc | 0.8 | 0.6 | 0.3 | 0.3 | 0.3 | - | 5.9 | 5.8 | 25.4 | 4.5 | 5.6 | - | - | - | - | 8.5 | 0.1 | 0.1 | 0.1 | 4.8 | 6.1 |
| normalise | n/a | n/a | n/a | n/a | n/a | - | 5.1 | 5.0 | 0.0 | 0.0 | 5.0 | - | - | - | - | 3.9 | 26.4 | 26.5 | 0.4 | n/a | n/a |
| hvg | 0.9 | 0.8 | 0.6 | 0.6 | 0.6 | - | 10.7 | 9.1 | 103.0 | 22.3 | 9.0 | - | - | - | - | 24.6 | 11.5 | 11.4 | 0.4 | **OOM** | 6.4 |
| pca | 3.6 | 3.5 | 2.1 | 2.1 | 2.2 | - | 20.5 | 20.7 | 54.1 | 13.8 | 20.4 | - | - | - | - | 484.3 | 48.7 | 48.6 | 3.9 | - | 100.9 |
| harmony | 3.0 | 3.0 | 2.1 | 2.2 | 2.1 | - | 9.6 | 9.8 | 9.6 | 9.9 | 9.9 | - | - | - | - | 118.2 | 233.5 | 232.8 | 1.8 | - | 1009.8 |
| knn_snn | 11.8 | 11.7 | 7.6 | 7.3 | 7.6 | - | 74.7 | 74.3 | 74.8 | 75.9 | 34.6 | - | - | - | - | 93.3 | 373.0 | 372.0 | 14.8 | - | 22.9 |
| cluster | 6.4 | 6.1 | 3.5 | 3.3 | 3.2 | - | 42.0 | 43.9 | 47.8 | 51.5 | 43.0 | - | - | - | - | 303.0 | 19.8 | 20.4 | 1.2 | - | 2.9 |
| cluster_fast (qd) | 46.6 | 47.3 | 4.4 | 4.2 | 4.3 | n/a | n/a | n/a | n/a | n/a | n/a | - | - | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 48.1 | 48.6 | 5.6 | 5.4 | 5.5 | - | 112.7 | 113.1 | 111.2 | 110.7 | 6.9 | - | - | - | - | 530.7 | 867.0 | 870.2 | 6.8 | - | 78.5 |
| dge | 4.1 | 4.1 | 4.1 | 3.5 | 3.5 | - | 35.1 | 34.4 | 2125.4 | 472.4 | 4.6 | - | - | - | - | 611.7 | 22.1 | 21.8 | 0.2 | - | 3.5 |
| tsne_default | 525.9 | 500.3 | 621.9 | 530.8 | 529.7 | - | **TIMEOUT** | **TIMEOUT** | **TIMEOUT** | **TIMEOUT** | 620.4 | n/a | n/a | - | - | **TIMEOUT** | n/a | n/a | n/a | - | **error 1** |
| tsne_fft | 105.5 | 104.9 | 152.6 | 139.7 | 135.8 | - | - | - | - | - | 197.8 | n/a | n/a | - | - | - | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 69.8 | 70.7 | 102.1 | 104.0 | 99.5 | n/a | n/a | n/a | n/a | n/a | n/a | - | - | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **840** | **785** | **919** | **813** | **805** | failed | failed | failed | failed | failed | **1000** | failed | failed | failed | failed | failed | **2039** | **1667** | **39** | failed | failed |
| total without tSNE | 139 | 109 | 43 | 39 | 39 | failed | 362 | 341 | 2703 | 786 | 182 | failed | failed | failed | failed | 2337 | 2039 | 1667 | 39 | failed | 1326 |
| **peak GB** | **8.2** | **8.1** | **8.0** | **7.9** | **7.9** | **23.9** | **23.9** | **23.9** | **18.5** | **18.1** | **23.9** | **23.9** | **23.9** | **23.9** | **23.9** | **10.9** | **10.3** | **12.2** | **16.2** | **23.9** | **8.9** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 3.6 | 3.3 | 2.1 | 0.0 | 0.0 | 1.5 | 3.9 | 3.8 | 3.7 | 3.8 | 0.0 | 0.0 | 0.0 | 0.0 | 4.0 | 0.0 |
| on-disk store GB | 2.7 | 2.7 | 2.7 | 2.7 | 2.7 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 12.5 | 8.5 | 8.5 | 0.0 | 0.0 | 0.0 |

### Quality

A parity check: do the fast paths give the answers the established frameworks
give? Every framework runs its own defaults on one seed of one simulator, so
the scores don't rank anything finer than that. Against the truth, h5ad paths,
Scanpy dask and BPCells as they are. Purity is the share of the 15 nearest
neighbours in the same true group; rare is the smallest group (about 1%, in 6
of 24 batches). (qd) columns score `cluster_fast` at resolution 1. DGE
R-precision is against markers detectable in at least 10% of their group, and
on the genes every tool reported (shared). A run that died before DGE has no
row. Definitions in [methods](methods.md#quality-scores).

#### 100k

| tool | clusters | ARI | NMI | rare F1 | ARI (qd) | rare F1 (qd) | HVG prec. | Harmony purity | rare purity | batch mix | UMAP purity | tSNE purity | tSNE (qd) purity | DGE R-prec. | DGE R-prec. shared |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| bixverse (R, old stack) | 11 | 0.976 | 0.958 | 0.264 | 0.974 | 0.274 | 0.430 | 0.970 | 0.260 | 0.990 | 0.972 | 0.975 | 0.977 | 0.895 | 0.973 |
| bixverse-py | 11 | 0.980 | 0.960 | 0.253 | 0.786 | 0.294 | 0.430 | 0.971 | 0.263 | 0.989 | 0.975 | 0.977 | 0.978 | 0.895 | 0.973 |
| bixverse-py wgpu (native) | 11 | 0.980 | 0.960 | 0.268 | 0.862 | 0.284 | 0.430 | 0.971 | 0.268 | 0.989 | 0.974 | 0.978 | 0.979 | 0.895 | 0.973 |
| bixverse-py MLX (native) | 11 | 0.980 | 0.960 | 0.256 | 0.866 | 0.283 | 0.430 | 0.971 | 0.264 | 0.989 | 0.974 | 0.978 | 0.979 | 0.895 | 0.973 |
| bixverse wgpu (R, old stack) | 11 | 0.977 | 0.956 | 0.235 | 0.858 | 0.263 | 0.430 | 0.968 | 0.226 | 1.010 | 0.972 | 0.974 | 0.975 | 0.895 | 0.973 |
| bixverse MLX (R, old stack) | 11 | 0.974 | 0.955 | 0.218 | 0.857 | 0.262 | 0.430 | 0.967 | 0.222 | 1.011 | 0.970 | 0.973 | 0.974 | 0.895 | 0.973 |
| Scanpy | 11 | 0.967 | 0.939 | 0.237 | - | - | 0.430 | 0.953 | 0.231 | 0.988 | 0.960 | 0.963 | - | 0.891 | 0.975 |
| Scanpy + scbix | 10 | 0.959 | 0.935 | 0.148 | - | - | 0.430 | 0.953 | 0.233 | 0.987 | 0.961 | 0.963 | - | 0.891 | 0.973 |
| Scanpy dask | 10 | 0.953 | 0.931 | 0.151 | - | - | 0.430 | 0.952 | 0.233 | 0.988 | 0.959 | 0.962 | - | 0.891 | 0.975 |
| scrapper | 10 | 0.974 | 0.956 | 0.216 | 0.968 | 0.206 | 0.402 | 0.946 | 0.173 | 0.956 | 0.957 | - | 0.958 | 0.939 | 0.896 |
| Seurat std | 13 | 0.812 | 0.911 | 0.269 | - | - | 0.430 | 0.971 | 0.268 | 0.989 | 0.972 | 0.978 | - | 0.876 | 0.975 |
| Seurat BPCells | 13 | 0.788 | 0.907 | 0.270 | - | - | 0.430 | 0.971 | 0.268 | 0.989 | 0.972 | 0.978 | - | 0.876 | 0.975 |
| CyteArc | 10 | 0.960 | 0.932 | 0.143 | - | - | 0.377 | 0.952 | 0.129 | 0.972 | 0.958 | - | - | 0.927 | 0.881 |
| brisc | 11 | 0.977 | 0.958 | 0.280 | - | - | 0.430 | 0.974 | 0.358 | 0.981 | 0.977 | - | - | 0.291 | 0.984 |
| omicverse | 14 | 0.703 | 0.848 | 0.126 | - | - | 0.430 | 0.954 | 0.204 | 1.009 | 0.956 | 0.964 | - | 0.804 | 0.973 |
| omicverse disk | 15 | 0.692 | 0.838 | 0.140 | - | - | 0.430 | 0.953 | 0.203 | 1.010 | 0.961 | 0.964 | - | 0.804 | 0.973 |

#### 500k

| tool | clusters | ARI | NMI | rare F1 | ARI (qd) | rare F1 (qd) | HVG prec. | Harmony purity | rare purity | batch mix | UMAP purity | tSNE purity | tSNE (qd) purity | DGE R-prec. | DGE R-prec. shared |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| bixverse (R, old stack) | 12 | 0.863 | 0.929 | 0.304 | 0.867 | 0.298 | 0.426 | 0.969 | 0.291 | 0.982 | 0.973 | 0.978 | 0.979 | 0.894 | 0.975 |
| bixverse-py | 12 | 0.873 | 0.931 | 0.302 | 0.784 | 0.311 | 0.426 | 0.969 | 0.297 | 0.982 | 0.974 | 0.977 | 0.978 | 0.894 | 0.975 |
| bixverse-py wgpu (native) | 12 | 0.869 | 0.931 | 0.330 | 0.819 | 0.340 | 0.426 | 0.970 | 0.305 | 0.981 | 0.973 | 0.979 | 0.979 | 0.894 | 0.975 |
| bixverse-py MLX (native) | 12 | 0.868 | 0.931 | 0.336 | 0.911 | 0.330 | 0.426 | 0.970 | 0.307 | 0.981 | 0.974 | 0.978 | 0.979 | 0.894 | 0.975 |
| bixverse wgpu (R, old stack) | 13 | 0.796 | 0.904 | 0.281 | 0.789 | 0.284 | 0.426 | 0.965 | 0.262 | 1.004 | 0.970 | 0.972 | 0.974 | 0.894 | 0.975 |
| bixverse MLX (R, old stack) | 12 | 0.869 | 0.928 | 0.307 | 0.807 | 0.284 | 0.426 | 0.967 | 0.268 | 1.004 | 0.971 | 0.975 | 0.976 | 0.894 | 0.975 |
| Scanpy | 10 | 0.959 | 0.937 | 0.159 | - | - | 0.428 | 0.954 | 0.263 | 0.982 | 0.961 | 0.966 | - | 0.890 | 0.976 |
| Scanpy + scbix | 10 | 0.960 | 0.937 | 0.157 | - | - | 0.428 | 0.954 | 0.268 | 0.982 | 0.963 | 0.966 | - | 0.890 | 0.975 |
| Scanpy dask | 10 | 0.959 | 0.937 | 0.163 | - | - | 0.428 | 0.954 | 0.266 | 0.982 | 0.961 | 0.967 | - | 0.890 | 0.976 |
| scrapper | 11 | 0.858 | 0.928 | 0.221 | 0.969 | 0.209 | 0.401 | 0.949 | 0.207 | 0.949 | 0.958 | - | 0.959 | 0.940 | 0.905 |
| Seurat BPCells | 15 | 0.702 | 0.878 | 0.315 | - | - | 0.428 | 0.970 | 0.309 | 0.981 | 0.972 | 0.980 | - | 0.694 | 0.966 |
| CyteArc | 12 | 0.878 | 0.920 | 0.345 | - | - | 0.400 | 0.958 | 0.176 | 0.966 | 0.964 | - | - | 0.934 | 0.883 |
| brisc | 17 | 0.979 | 0.960 | 0.336 | - | - | 0.427 | 0.975 | 0.406 | 0.975 | 0.980 | - | - | 0.321 | 0.987 |
| omicverse disk | 11 | 0.761 | 0.853 | 0.128 | - | - | 0.440 | 0.947 | 0.204 | 1.003 | 0.955 | - | - | 0.805 | 0.974 |

#### 1M

| tool | clusters | ARI | NMI | rare F1 | ARI (qd) | rare F1 (qd) | HVG prec. | Harmony purity | rare purity | batch mix | UMAP purity | tSNE purity | tSNE (qd) purity | DGE R-prec. | DGE R-prec. shared |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| bixverse (R, old stack) | 12 | 0.870 | 0.934 | 0.354 | 0.874 | 0.345 | 0.436 | 0.969 | 0.292 | 0.982 | 0.974 | 0.978 | 0.979 | 0.897 | 0.974 |
| bixverse-py | 12 | 0.867 | 0.934 | 0.350 | 0.866 | 0.346 | 0.436 | 0.969 | 0.290 | 0.982 | 0.973 | 0.977 | 0.978 | 0.897 | 0.974 |
| bixverse-py wgpu (native) | 12 | 0.878 | 0.936 | 0.354 | 0.869 | 0.350 | 0.436 | 0.969 | 0.289 | 0.982 | 0.973 | 0.978 | 0.979 | 0.897 | 0.974 |
| bixverse-py MLX (native) | 12 | 0.868 | 0.934 | 0.347 | 0.870 | 0.347 | 0.436 | 0.969 | 0.287 | 0.982 | 0.973 | 0.978 | 0.979 | 0.897 | 0.974 |
| bixverse wgpu (R, old stack) | 13 | 0.797 | 0.906 | 0.292 | 0.861 | 0.279 | 0.436 | 0.963 | 0.231 | 1.006 | 0.969 | 0.972 | 0.973 | 0.897 | 0.974 |
| bixverse MLX (R, old stack) | 12 | 0.867 | 0.929 | 0.302 | 0.862 | 0.291 | 0.436 | 0.965 | 0.237 | 1.005 | 0.970 | 0.973 | 0.974 | 0.897 | 0.974 |
| Scanpy | 10 | 0.963 | 0.942 | 0.167 | - | - | 0.437 | 0.956 | 0.280 | 0.982 | 0.965 | - | - | 0.894 | 0.975 |
| Scanpy + scbix | 10 | 0.964 | 0.943 | 0.161 | - | - | 0.437 | 0.956 | 0.273 | 0.982 | 0.965 | 0.968 | - | 0.894 | 0.974 |
| Scanpy dask | 10 | 0.964 | 0.943 | 0.161 | - | - | 0.437 | 0.955 | 0.274 | 0.982 | 0.944 | - | - | 0.894 | 0.975 |
| Seurat BPCells | 14 | 0.764 | 0.898 | 0.345 | - | - | 0.437 | 0.968 | 0.281 | 0.982 | 0.971 | - | - | 0.628 | 0.912 |
| CyteArc | 10 | 0.968 | 0.945 | 0.184 | - | - | 0.402 | 0.958 | 0.185 | 0.963 | 0.965 | - | - | 0.934 | 0.879 |
| brisc | 31 | 0.870 | 0.930 | 0.338 | - | - | 0.436 | 0.974 | 0.365 | 0.976 | 0.977 | - | - | 0.336 | 0.987 |
| omicverse disk | 11 | 0.688 | 0.844 | 0.085 | - | - | 0.436 | 0.947 | 0.203 | 1.005 | 0.955 | - | - | 0.814 | 0.974 |

### What it shows

- **bixverse-py and brisc are in a league of their own.** From h5ad without
  tSNE: bixverse-py 5, 19 and 39 s, brisc 4, 18 and 39 s. Next come
  Scanpy + scbix (41, 97 and 182 s), Scanpy (105, 214 and 362 s, h5ad) and
  scrapper (80 and 428 s, OOM at 1M). bixverse-py is 9x to 21x faster than
  in-memory Scanpy, at a third of its memory at 500k and 1M (4.3 against
  12.8 GB, 7.9 against 23.9 GB).
- **brisc gets there in memory, bixverse-py out of core.** Their totals are
  level; how they get there differs. brisc loads in 4.5 s at 500k against
  6.8 s and its Leiden and DGE take under a second (its DGE is no test).
  bixverse-py wins PCA and the kNN (3.2 against 6.3 s at 500k, 7.3 against
  14.8 s at 1M) and peaks lower at 1M (7.9 against 16.2 GB).
- **scbix takes Scanpy's slow steps out.** Same Scanpy pipeline, four steps
  swapped: kNN 65 to 21 s, UMAP 13 to 0.7 s, DGE 8.7 to 0.5 s and Barnes-Hut
  tSNE 143 to 38 s at 100k. The total with tSNE drops from 284 to 88 s at
  100k and from 1,579 to 425 s at 500k, and scbix finishes 1M where Scanpy
  times out in tSNE. Scanpy's load, QC, PCA and Leiden stay, so it stays
  2x to 5x behind bixverse-py without tSNE.
- **At 1M the in-memory heavyweights run out of road.** scrapper and Seurat
  standard OOM at load (Seurat already in PCA at 500k), omicverse in memory
  OOMs in HVG. Scanpy from h5ad and Zarr and Scanpy + scbix reach the 24 GB
  cap with swap; Scanpy times out in tSNE. bixverse-py peaks at 7.9 GB,
  omicverse disk at 8.9 GB, CyteArc at 12.2 GB, BPCells at 10.9 GB and brisc
  at 16.2 GB.
- **Quality: a parity check.** bixverse-py lands within the spread of the
  established frameworks: Harmony purity 0.969 to 0.971 (others 0.946 to
  0.975), DGE R-precision on the shared genes 0.973 to 0.975, level with
  Scanpy and Seurat. brisc keeps the most of the rare group (rare purity 0.36
  to 0.41 against 0.26 to 0.30) but its DGE ranks detectable markers poorly
  (0.29 to 0.34 against 0.63 to 0.94), since it is not a test. Scanpy +
  scbix scores like Scanpy.
- **Cluster counts move, and ARI with them.** bixverse-py finds 11 clusters
  at 100k (ARI 0.98) and 12 from 500k (0.87). brisc's sNN fragments into 31
  clusters at 1M (ARI 0.87). The Scanpy rows find 10 or 11 (0.95 to
  0.97). omicverse's ARI sits at 0.69 to 0.76 at similar Harmony purity.
- **DGE: bixverse-py in seconds with a proper test.** 0.3 to 4.1 s for its
  Wilcoxon and 0.5 to 4.6 s for scbix's, against 3 to 18 s for scrapper (AUC),
  6 to 22 s for CyteArc, 9 to 35 s for in-memory Scanpy, 62 to 612 s for
  BPCells and 264 to 2,125 s for Scanpy dask's Wilcoxon (86 to 472 s from
  Zarr). brisc's 0.0 to
  0.2 s is no test.
- **tSNE: bixverse-py and scbix are about 5x faster than Scanpy.** Barnes-Hut
  at 500k: 224 to 256 s against 1,213 to 1,288 s for the Scanpy rows and
  1,282 s for BPCells. FFT: 49 to 72 s against 149 to 162 s. Both build their
  kNN with kmknn, an exact search, at every size.
- **Disk: bixverse's store is the smallest.** 0.3, 1.4 and 2.7 GB, against
  0.8, 4.2 and 8.5 GB for CyteArc (counts cell- and gene-major) and 1.2, 6.2
  and 12.5 GB for BPCells (including the gene-major copy its DGE writes).

## PBMC

Parse 1M PBMC and random subsamples, the same stack as the simulation. On PBMC
the DGE groups are the 24 samples.

![Time without tSNE and peak memory on PBMC](figures/scaling_pbmc.png)

![Wall time per step on PBMC, against the fastest per step](figures/steps_heatmap_pbmc.png)

![Peak memory per step on PBMC, against the leanest per step](figures/steps_memory_heatmap_pbmc.png)

### 100k cells (69,412 after QC)

| step | bixverse mtx | bixverse h5ad | bixverse-py mtx | bixverse-py h5ad | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy scbix h5ad | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 7.5 | 4.1 | 3.4 | 1.7 | 22.4 | 4.3 | 2.6 | 17.7 | 4.5 | 4.2 | 37.4 | 5.6 | 39.5 | 8.3 | 16.7 | 55.6 | 19.7 | 1.0 | 2.6 | 10.6 |
| qc | 0.8 | 0.9 | 0.1 | 0.1 | 0.7 | 0.8 | 0.7 | 3.0 | 0.8 | 0.7 | 0.2 | 0.2 | 1.8 | 1.8 | 1.1 | 0.1 | 0.1 | 0.1 | 0.5 | 0.7 |
| normalise | n/a | n/a | n/a | n/a | 1.5 | 1.5 | 1.5 | 0.0 | 0.0 | 1.5 | 0.1 | 0.1 | 0.1 | 0.1 | 0.5 | 2.9 | 2.5 | 0.0 | n/a | n/a |
| hvg | 0.3 | 0.3 | 0.2 | 0.2 | 2.0 | 2.0 | 2.0 | 12.9 | 4.0 | 2.0 | 0.1 | 0.1 | 3.3 | 3.3 | 3.6 | 4.5 | 4.4 | 0.2 | 1.9 | 0.7 |
| pca | 0.6 | 0.6 | 0.4 | 0.4 | 1.7 | 1.8 | 1.8 | 7.9 | 3.5 | 1.8 | 2.4 | 2.5 | 4.5 | 4.5 | 66.3 | 4.0 | 4.0 | 0.3 | 4.7 | 10.3 |
| harmony | 0.7 | 0.7 | 0.8 | 0.8 | 5.6 | 5.6 | 5.5 | 5.5 | 5.6 | 5.6 | 12.4 | 12.4 | 12.1 | 12.1 | 12.6 | 32.3 | 29.2 | 0.2 | 55.6 | 54.3 |
| knn_snn | 0.5 | 0.5 | 0.3 | 0.3 | 65.1 | 66.3 | 65.3 | 64.9 | 65.7 | 20.8 | 4.2 | 4.2 | 5.2 | 5.4 | 5.6 | 16.7 | 16.5 | 0.6 | 0.6 | 0.6 |
| cluster | 0.6 | 0.6 | 0.4 | 0.4 | 1.9 | 1.9 | 1.9 | 1.9 | 2.5 | 1.9 | 9.0 | 9.6 | 15.2 | 15.3 | 15.5 | 14.6 | 14.4 | 0.2 | 0.2 | 0.2 |
| cluster_fast (qd) | 1.0 | 0.9 | 0.2 | 0.2 | n/a | n/a | n/a | n/a | n/a | n/a | 10.2 | 10.5 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 2.4 | 2.3 | 0.4 | 0.4 | 10.9 | 11.1 | 11.5 | 10.9 | 11.3 | 0.5 | 27.8 | 27.8 | 33.6 | 33.8 | 33.7 | 58.0 | 58.5 | 0.4 | 6.4 | 6.4 |
| dge | 0.7 | 0.9 | 0.3 | 0.3 | 8.1 | 8.5 | 8.3 | 408.9 | 140.9 | 0.5 | 5.6 | 5.5 | 14.0 | 15.0 | 128.0 | 8.3 | 8.1 | 0.0 | 0.4 | 0.8 |
| tsne_default | 24.9 | 24.7 | 23.7 | 23.4 | 94.7 | 96.8 | 109.9 | 94.0 | 98.6 | 25.0 | n/a | n/a | 62.9 | 66.5 | 63.1 | n/a | n/a | n/a | 90.4 | **error 1** |
| tsne_fft | 7.6 | 7.5 | 6.3 | 6.0 | 32.3 | 31.4 | 31.7 | 32.5 | 31.1 | 7.3 | n/a | n/a | 21.6 | 21.6 | 22.3 | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 4.5 | 4.6 | 3.4 | 3.4 | n/a | n/a | n/a | n/a | n/a | n/a | 20.9 | 20.9 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **51** | **48** | **40** | **37** | **247** | **232** | **243** | **660** | **369** | **72** | **120** | **89** | **214** | **188** | **369** | **197** | **157** | **3** | **163** | failed |
| total without tSNE | 14 | 11 | 6 | 5 | 120 | 104 | 101 | 534 | 239 | 39 | 99 | 68 | 129 | 100 | 284 | 197 | 157 | 3 | 73 | 85 |
| **peak GB** | **1.3** | **0.9** | **0.9** | **0.9** | **4.6** | **3.0** | **3.1** | **4.9** | **4.4** | **2.6** | **5.5** | **4.9** | **8.8** | **7.7** | **2.4** | **8.2** | **10.7** | **1.3** | **5.5** | **1.3** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| on-disk store GB | 0.3 | 0.3 | 0.3 | 0.3 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.2 | 0.9 | 0.9 | 0.0 | 0.0 | 0.0 |

### 500k cells (346,259 after QC)

| step | bixverse mtx | bixverse h5ad | bixverse-py mtx | bixverse-py h5ad | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy scbix h5ad | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 31.6 | 16.6 | 17.5 | 7.0 | **OOM** | 20.5 | 10.2 | 80.5 | 18.0 | 20.5 | 206.9 | 22.2 | **OOM** | **OOM** | 82.8 | 264.1 | 72.9 | 4.7 | 10.9 | 50.8 |
| qc | 2.3 | 2.1 | 0.3 | 0.3 | - | 3.6 | 3.7 | 13.5 | 3.2 | 3.5 | 1.0 | 1.0 | - | - | 4.3 | 0.1 | 0.1 | 0.2 | 2.2 | 3.2 |
| normalise | n/a | n/a | n/a | n/a | - | 2.8 | 3.0 | 0.0 | 0.0 | 2.8 | 0.4 | 0.4 | - | - | 2.2 | 11.1 | 11.1 | 0.2 | n/a | n/a |
| hvg | 0.6 | 0.6 | 0.4 | 0.4 | - | 4.2 | 4.3 | 54.6 | 14.5 | 4.3 | 0.4 | 0.4 | - | - | 13.5 | 15.5 | 15.3 | 0.3 | 4.0 | 3.1 |
| pca | 1.8 | 1.9 | 1.1 | 1.1 | - | 7.2 | 7.4 | 28.9 | 9.0 | 7.2 | 14.9 | 14.9 | - | - | 342.8 | 17.5 | 17.4 | 1.2 | 23.9 | 50.0 |
| harmony | 2.3 | 2.0 | 1.5 | 1.6 | - | 6.7 | 6.9 | 6.8 | 7.7 | 7.3 | 55.8 | 63.4 | - | - | 59.9 | 116.2 | 116.7 | 0.9 | 371.9 | 366.3 |
| knn_snn | 3.4 | 3.4 | 2.0 | 2.0 | - | 66.9 | 68.0 | 67.4 | 68.8 | 23.9 | 25.8 | 25.8 | - | - | 30.5 | 74.3 | 73.8 | 3.9 | 5.2 | 5.0 |
| cluster | 2.8 | 2.7 | 1.3 | 1.4 | - | 12.7 | 13.2 | 12.9 | 12.9 | 13.4 | 63.3 | 76.6 | - | - | 92.7 | 15.5 | 15.5 | 1.3 | 1.2 | 1.2 |
| cluster_fast (qd) | 12.7 | 12.1 | 1.0 | 1.1 | n/a | n/a | n/a | n/a | n/a | n/a | 116.2 | 116.3 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 12.7 | 13.6 | 1.8 | 1.8 | - | 44.8 | 44.9 | 44.6 | 44.7 | 2.1 | 123.2 | 123.2 | - | - | 188.8 | 290.5 | 293.5 | 2.3 | 27.0 | 27.9 |
| dge | 2.9 | 3.1 | 1.5 | 1.5 | - | 17.9 | 17.7 | 2045.4 | 554.5 | 2.1 | 31.0 | 30.9 | - | - | 636.8 | 20.8 | 20.5 | 0.1 | 6.8 | 2.2 |
| tsne_default | 135.5 | 136.1 | 129.0 | 131.9 | - | 786.5 | 784.2 | 818.3 | 784.8 | 149.7 | n/a | n/a | - | - | 524.4 | n/a | n/a | n/a | 806.1 | **error 1** |
| tsne_fft | 29.2 | 29.9 | 26.0 | 25.1 | - | 104.8 | 106.3 | 107.8 | 105.2 | 31.4 | n/a | n/a | - | - | 94.8 | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 17.5 | 18.5 | 15.7 | 15.7 | n/a | n/a | n/a | n/a | n/a | n/a | 116.4 | 117.0 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **243** | **231** | **198** | **190** | failed | **1079** | **1070** | **3281** | **1623** | **268** | **639** | **476** | failed | failed | **2074** | **826** | **637** | **15** | **1259** | failed |
| total without tSNE | 60 | 46 | 27 | 17 | failed | 187 | 179 | 2355 | 733 | 87 | 523 | 359 | failed | failed | 1454 | 826 | 637 | 15 | 453 | 510 |
| **peak GB** | **5.1** | **5.3** | **4.8** | **4.9** | **23.9** | **12.0** | **12.5** | **14.9** | **14.7** | **13.0** | **23.9** | **21.6** | **23.9** | **23.9** | **5.1** | **8.9** | **11.1** | **7.5** | **23.0** | **3.7** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 3.4 | 0.0 | 3.8 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 4.0 | 0.0 |
| on-disk store GB | 1.3 | 1.3 | 1.3 | 1.3 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 5.8 | 4.1 | 4.1 | 0.0 | 0.0 | 0.0 |

### Full data set (684,932 after QC)

| step | bixverse mtx | bixverse h5ad | bixverse-py mtx | bixverse-py h5ad | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy scbix h5ad | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 63.1 | 29.3 | 32.4 | 14.2 | **OOM** | 60.7 | **OOM** | 152.9 | 33.5 | **OOM** | **OOM** | **OOM** | **OOM** | **OOM** | 170.4 | 518.7 | 135.5 | 9.4 | **OOM** | 99.2 |
| qc | 3.3 | 3.4 | 0.5 | 0.6 | - | 7.6 | - | 25.7 | 6.2 | - | - | - | - | - | 10.9 | 0.1 | 0.1 | 0.3 | - | 6.2 |
| normalise | n/a | n/a | n/a | n/a | - | 4.6 | - | 0.0 | 0.0 | - | - | - | - | - | 6.1 | 21.9 | 22.3 | 0.4 | n/a | n/a |
| hvg | 0.9 | 1.2 | 0.7 | 0.7 | - | 10.3 | - | 103.6 | 27.5 | - | - | - | - | - | 30.6 | 28.4 | 28.1 | 0.5 | - | 6.1 |
| pca | 3.4 | 3.4 | 2.1 | 2.0 | - | 14.8 | - | 53.7 | 15.9 | - | - | - | - | - | 656.6 | 33.6 | 33.5 | 2.8 | - | 94.1 |
| harmony | 3.4 | 3.4 | 2.6 | 2.5 | - | 9.4 | - | 8.6 | 8.7 | - | - | - | - | - | 140.2 | 244.7 | 236.5 | 1.6 | - | 746.3 |
| knn_snn | 7.4 | 7.4 | 4.6 | 4.6 | - | 72.1 | - | 71.8 | 72.6 | - | - | - | - | - | 64.7 | 171.8 | 171.6 | 9.3 | - | 13.7 |
| cluster | 6.0 | 6.3 | 2.6 | 2.6 | - | 29.8 | - | 29.8 | 34.3 | - | - | - | - | - | 200.6 | 17.3 | 17.6 | 2.7 | - | 2.5 |
| cluster_fast (qd) | 39.4 | 39.8 | 2.6 | 2.7 | n/a | n/a | n/a | n/a | n/a | n/a | - | - | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 30.3 | 30.7 | 3.6 | 3.6 | - | 77.1 | - | 76.9 | 77.3 | - | - | - | - | - | 423.0 | 583.3 | 584.0 | 4.2 | - | 55.6 |
| dge | 5.1 | 5.3 | 3.5 | 3.5 | - | 30.0 | - | **TIMEOUT** | 1197.0 | - | - | - | - | - | 1311.0 | 36.1 | 36.4 | 0.2 | - | 4.4 |
| tsne_default | 295.0 | 292.4 | 282.9 | 283.6 | - | 1956.2 | - | - | 1872.4 | - | n/a | n/a | - | - | 1363.2 | n/a | n/a | n/a | - | **error 1** |
| tsne_fft | 63.7 | 63.4 | 55.5 | 58.6 | - | 242.8 | - | - | 242.2 | - | n/a | n/a | - | - | 198.6 | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 42.8 | 42.1 | 35.5 | 35.4 | n/a | n/a | n/a | n/a | n/a | n/a | - | - | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **524** | **488** | **426** | **412** | failed | **2515** | failed | failed | **3588** | failed | failed | failed | failed | failed | **4576** | **1656** | **1266** | **31** | failed | failed |
| total without tSNE | 123 | 90 | 52 | 34 | failed | 316 | failed | failed | 1473 | failed | failed | failed | failed | failed | 3014 | 1656 | 1266 | 31 | failed | 1028 |
| **peak GB** | **8.4** | **8.5** | **8.1** | **8.2** | **23.9** | **23.9** | **23.9** | **18.0** | **20.5** | **23.9** | **23.9** | **23.5** | **23.9** | **23.9** | **9.6** | **8.7** | **11.1** | **17.8** | **23.9** | **6.9** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 3.6 | 4.0 | 2.7 | 0.0 | 0.0 | 3.2 | 3.8 | 3.9 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 3.1 | 0.0 |
| on-disk store GB | 2.6 | 2.6 | 2.6 | 2.6 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 11.5 | 8.1 | 8.1 | 0.0 | 0.0 | 0.0 |

brisc keeps a few more cells than the rest (69,454, 346,448 and 685,299): its
MT cut is <= 5% where the others use < 5%.

### Warm start

Reconnecting to data a cold run already converted (`WARM=1 scripts/run.sh`),
load step only. Not part of the comparison, which starts from scratch every
time. bixverse reopens its store and the stored cell map, so its object holds
the post-QC cells; BPCells reopens the pre-filtered, pre-QC matrix and builds
the Seurat object; CyteArc reopens its store with every cell. Cold load s is
the mtx load step of the full cold run. The bixverse rows are R (old stack).

![Cold against warm load](figures/warm_start.png)

| data | framework | cold load s | warm load s | warm peak GB |
|---|---|---|---|---|
| PBMC 100k | bixverse | 7.5 | 0.4 | 0.2 |
| PBMC 100k | Seurat BPCells | 16.7 | 2.2 | 0.5 |
| PBMC 100k | CyteArc | 55.6 | 3.1 | 0.1 |
| PBMC 500k | bixverse | 31.6 | 0.5 | 0.4 |
| PBMC 500k | Seurat BPCells | 82.8 | 10.2 | 0.7 |
| PBMC 500k | CyteArc | 264.1 | 3.1 | 0.1 |
| PBMC full | bixverse | 63.1 | 0.8 | 0.5 |
| PBMC full | Seurat BPCells | 170.4 | 20.1 | 1.0 |
| PBMC full | CyteArc | 518.7 | 3.2 | 0.1 |

### What it shows

![Speed-up per step against in-memory Scanpy at 500k](figures/speedup_vs_scanpy_500k.png)

![Speed-up per step against Scanpy with Dask on Zarr on the full data set](figures/speedup_vs_scanpy_dask_full.png)

- **On real data brisc and bixverse-py are level again.** 3, 15 and 31 s
  without tSNE for brisc, 5, 17 and 34 s for bixverse-py from h5ad. brisc
  loads faster and skips the DGE test, bixverse-py wins UMAP (3.6 against
  4.2 s on the full data) and the kNN, and peaks at 8.2 GB against 17.8 GB.
- **Everything else that holds the counts in memory dies or hits the cap.**
  On the full data Scanpy from mtx and Zarr, Scanpy + scbix, scrapper, Seurat
  standard and omicverse in memory OOM at load. Scanpy from h5ad gets through
  at the 24 GB cap in 316 s without tSNE. The out-of-core designs finish:
  Scanpy dask from Zarr in 1,473 s (from h5ad it times out in DGE), CyteArc in
  1,266 s from h5ad (1,656 s from mtx), omicverse disk in 1,028 s to its tSNE
  error, Seurat + BPCells in 3,014 s.
- **Against in-memory Scanpy** at 500k: bixverse-py from h5ad is 11x faster
  without tSNE (17 s against 187 s) at 40% of the memory (4.9 against
  12.0 GB). Scanpy + scbix takes 87 s.
- **Each out-of-core design pays somewhere.** bixverse-py writes its store at
  load (14 s from h5ad on the full data) and is fast after. Dask on Zarr
  spends 1,197 s in its Wilcoxon. BPCells re-evaluates its lazy chain on every
  pass (PCA 657 s, UMAP 423 s) and its DGE takes 1,311 s, the transpose to
  gene-major included. CyteArc converts up front (136 s from h5ad, 519 s from
  mtx), then spends 584 s in UMAP and 237 s in Harmony. omicverse disk spends
  746 s in Harmony.
- **scrapper survives 500k on swap.** The mtx row reaches the cap and
  finishes in 523 s without tSNE; the h5ad row peaks at 21.6 GB.

## Native runs: CPU against GPU

![Time without tSNE and peak footprint, native CPU against GPU](figures/native_scaling.png)

![Speed-up per step of the GPU rows over the native CPU](figures/native_gpu_speedup.png)

bixverse-gpu needs Metal, and Docker on macOS has no Metal access, so the wgpu
and MLX rows run natively (`TOOL=py scripts/run_native.sh`). Set against the
Docker rows that would mix the GPU in with the VM, so the GPU rows are compared
against the same bixverse-py pipeline run natively on the CPU
(`BACKEND=cpu`), with the Docker run's parameters: 8 threads, NNDescent for
the sNN graph, kmknn for the CPU tSNE kNN. Input is `DGE.mtx.gz`. bixverse-py
0.6.1 and bixverse-gpu 0.6.1 on Python 3.12; the MLX row is bixverse-gpu
built with `--features mlx`. Simulation only.

The R rows (bixverse 0.8.4, bixverse.gpu 0.6.2, 2026-10-28, on the
uncompressed inputs) are kept in the tables until the R refresh, PBMC
included.

Peak memory here is the macOS peak footprint from `/usr/bin/time -l`, without
a memory cap, so it doesn't compare with the Docker tables. macOS 27.0.1,
M1 Max.

Seconds without tSNE and peak footprint:

| run | splat 100k | splat 500k | splat 1M |
|---|---|---|---|
| native CPU | 4 s, 1.7 GB | 19 s, 5.5 GB | 37 s, 8.8 GB |
| native wgpu | 5 s, 2.6 GB | 17 s, 6.9 GB | 34 s, 14.3 GB |
| native MLX | 5 s, 2.9 GB | 15 s, 7.1 GB | 32 s, 13.0 GB |
| R native CPU (old stack) | 9 s, 1.7 GB | 53 s, 7.4 GB | 115 s, 15.1 GB |
| R native wgpu (old stack) | 7 s, 2.9 GB | 25 s, 9.8 GB | 57 s, 19.1 GB |
| R native MLX (old stack) | 7 s, 2.5 GB | 24 s, 10.2 GB | 53 s, 20.5 GB |

### splat 100k

| step | native CPU | native wgpu | native MLX | R native CPU | R native wgpu | R native MLX |
|---|---|---|---|---|---|---|
| load | 2.1 | 1.9 | 1.7 | 2.6 | 2.8 | 2.5 |
| qc | 0.0 | 0.0 | 0.0 | 0.1 | 0.1 | 0.1 |
| hvg | 0.1 | 0.1 | 0.1 | 0.2 | 0.2 | 0.2 |
| pca | 0.3 | 0.9 | 0.6 | 0.7 | 0.5 | 0.5 |
| harmony | 0.3 | 0.9 | 0.7 | 0.4 | 0.9 | 0.8 |
| knn_snn | 0.5 | 0.6 | 0.6 | 1.5 | 1.0 | 1.1 |
| cluster | 0.3 | 0.3 | 0.3 | 0.6 | 0.5 | 0.5 |
| cluster_fast (qd) | 0.2 | 0.2 | 0.2 | 0.8 | 0.5 | 0.6 |
| umap | 0.5 | 0.3 | 0.4 | 3.0 | 0.8 | 0.9 |
| dge | 0.3 | 0.3 | 0.3 | 0.5 | 0.5 | 0.5 |
| tsne_default | 34.4 | 33.7 | 32.8 | 44.3 | 37.4 | 37.3 |
| tsne_fft | 7.5 | 2.7 | 2.6 | 13.0 | 2.9 | 3.2 |
| tsne_quick (qd) | 4.0 | 3.1 | 3.1 | 10.9 | 4.9 | 4.5 |
| **total** | **50** | **45** | **43** | **78** | **52** | **52** |
| total without tSNE | 4 | 5 | 5 | 9 | 7 | 7 |
| **peak footprint GB** | **1.7** | **2.6** | **2.9** | **1.7** | **2.9** | **2.5** |
| on-disk store GB | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 |

### splat 500k

| step | native CPU | native wgpu | native MLX | R native CPU | R native wgpu | R native MLX |
|---|---|---|---|---|---|---|
| load | 8.4 | 8.3 | 7.5 | 11.2 | 10.3 | 10.1 |
| qc | 0.1 | 0.1 | 0.1 | 0.3 | 0.3 | 0.3 |
| hvg | 0.3 | 0.3 | 0.3 | 0.4 | 0.4 | 0.4 |
| pca | 1.0 | 1.1 | 0.9 | 1.8 | 1.2 | 1.0 |
| harmony | 1.0 | 0.7 | 0.6 | 1.3 | 1.0 | 0.7 |
| knn_snn | 3.0 | 2.2 | 1.9 | 7.2 | 3.9 | 3.5 |
| cluster | 1.1 | 1.3 | 1.2 | 2.3 | 2.5 | 2.7 |
| cluster_fast (qd) | 1.2 | 0.6 | 0.8 | 9.5 | 3.0 | 2.4 |
| umap | 2.4 | 1.3 | 1.3 | 26.6 | 3.6 | 3.5 |
| dge | 1.4 | 1.4 | 1.5 | 1.6 | 1.9 | 1.8 |
| tsne_default | 216.0 | 193.0 | 192.9 | 239.1 | 237.6 | 236.8 |
| tsne_fft | 42.3 | 11.4 | 11.3 | 52.3 | 12.3 | 12.0 |
| tsne_quick (qd) | 29.2 | 15.2 | 15.3 | 42.9 | 29.7 | 29.9 |
| **total** | **306** | **236** | **235** | **387** | **305** | **303** |
| total without tSNE | 19 | 17 | 15 | 53 | 25 | 24 |
| **peak footprint GB** | **5.5** | **6.9** | **7.1** | **7.4** | **9.8** | **10.2** |
| on-disk store GB | 1.4 | 1.4 | 1.4 | 1.4 | 1.4 | 1.4 |

### splat 1M

| step | native CPU | native wgpu | native MLX | R native CPU | R native wgpu | R native MLX |
|---|---|---|---|---|---|---|
| load | 14.9 | 17.0 | 15.1 | 23.6 | 24.4 | 22.7 |
| qc | 0.1 | 0.1 | 0.1 | 0.5 | 0.5 | 0.5 |
| hvg | 0.6 | 0.6 | 0.6 | 0.7 | 0.7 | 0.7 |
| pca | 1.9 | 2.1 | 1.8 | 3.9 | 2.9 | 2.0 |
| harmony | 1.6 | 1.2 | 1.0 | 2.3 | 1.8 | 1.1 |
| knn_snn | 6.9 | 4.4 | 4.1 | 15.3 | 8.3 | 7.2 |
| cluster | 2.4 | 2.7 | 3.1 | 5.1 | 5.3 | 5.3 |
| cluster_fast (qd) | 2.9 | 1.2 | 1.3 | 30.3 | 7.9 | 6.2 |
| umap | 4.9 | 2.7 | 2.6 | 60.1 | 10.0 | 9.8 |
| dge | 3.2 | 3.1 | 3.2 | 3.2 | 3.2 | 3.3 |
| tsne_default | 480.8 | 439.3 | 504.1 | 582.3 | 554.7 | 599.8 |
| tsne_fft | 104.6 | 25.7 | 25.6 | 174.4 | 28.2 | 27.8 |
| tsne_quick (qd) | 79.6 | 36.3 | 39.4 | 133.4 | 79.7 | 80.6 |
| **total** | **702** | **535** | **601** | **1005** | **720** | **761** |
| total without tSNE | 37 | 34 | 32 | 115 | 57 | 53 |
| **peak footprint GB** | **8.8** | **14.3** | **13.0** | **15.1** | **19.1** | **20.5** |
| on-disk store GB | 2.8 | 2.8 | 2.8 | 2.7 | 2.8 | 2.7 |

### PBMC 100k (R, old stack)

| step | R native CPU | R native wgpu | R native MLX |
|---|---|---|---|
| load | 3.0 | 2.8 | 2.9 |
| qc | 0.4 | 0.4 | 0.4 |
| hvg | 0.2 | 0.2 | 0.2 |
| pca | 0.4 | 0.3 | 0.2 |
| harmony | 0.5 | 0.8 | 0.3 |
| knn_snn | 0.8 | 0.5 | 0.4 |
| cluster | 0.4 | 0.5 | 0.5 |
| cluster_fast (qd) | 0.7 | 0.4 | 0.4 |
| umap | 2.0 | 0.5 | 0.5 |
| dge | 0.6 | 0.6 | 0.6 |
| tsne_default | 28.5 | 25.2 | 26.2 |
| tsne_fft | 6.7 | 2.1 | 2.0 |
| tsne_quick (qd) | 5.1 | 4.0 | 3.7 |
| **total** | **49** | **38** | **38** |
| total without tSNE | 8 | 7 | 6 |
| **peak footprint GB** | **3.0** | **4.0** | **3.0** |
| on-disk store GB | 0.3 | 0.3 | 0.3 |

### PBMC 500k (R, old stack)

| step | R native CPU | R native wgpu | R native MLX |
|---|---|---|---|
| load | 12.1 | 11.9 | 10.8 |
| qc | 1.3 | 1.3 | 1.3 |
| hvg | 0.6 | 0.6 | 0.6 |
| pca | 1.6 | 0.8 | 0.7 |
| harmony | 1.8 | 1.3 | 0.7 |
| knn_snn | 4.6 | 2.5 | 2.2 |
| cluster | 2.4 | 2.5 | 2.5 |
| cluster_fast (qd) | 7.8 | 1.9 | 1.6 |
| umap | 19.4 | 2.4 | 2.3 |
| dge | 2.3 | 2.3 | 2.2 |
| tsne_default | 156.7 | 142.5 | 142.2 |
| tsne_fft | 31.5 | 8.6 | 8.7 |
| tsne_quick (qd) | 27.0 | 19.3 | 20.6 |
| **total** | **261** | **196** | **195** |
| total without tSNE | 46 | 26 | 23 |
| **peak footprint GB** | **7.3** | **8.7** | **8.2** |
| on-disk store GB | 1.3 | 1.3 | 1.3 |

### PBMC full (R, old stack)

| step | R native CPU | R native wgpu | R native MLX |
|---|---|---|---|
| load | 24.1 | 23.5 | 20.4 |
| qc | 2.3 | 2.5 | 2.4 |
| hvg | 0.8 | 0.8 | 0.8 |
| pca | 3.6 | 1.8 | 1.5 |
| harmony | 3.2 | 2.1 | 1.1 |
| knn_snn | 10.0 | 5.4 | 4.9 |
| cluster | 5.3 | 5.3 | 5.2 |
| cluster_fast (qd) | 24.7 | 4.9 | 3.9 |
| umap | 39.6 | 5.3 | 5.0 |
| dge | 4.2 | 4.1 | 4.2 |
| tsne_default | 365.6 | 334.8 | 332.7 |
| tsne_fft | 104.0 | 18.8 | 30.6 |
| tsne_quick (qd) | 82.5 | 48.1 | 47.9 |
| **total** | **645** | **452** | **457** |
| total without tSNE | 93 | 51 | 46 |
| **peak footprint GB** | **11.3** | **16.8** | **14.9** |
| on-disk store GB | 2.6 | 2.6 | 2.6 |

### What it shows

- **On the current stack the GPU barely pays.** Without tSNE wgpu and MLX
  are slightly slower than the native CPU at 100k and 1.1x to 1.2x faster at
  500k and 1M (splat 1M: 37 s against 34 and 32 s). The CPU path got faster: the R
  rows on the old stack took 115 s at 1M on the CPU.
- **Load caps the gain.** It is 15 to 17 s of the 32 to 37 s at 1M and runs
  the same CPU code in every row. The GPU wins where it runs: kNN 6.9 against
  4.1 to 4.4 s, UMAP 4.9 against 2.6 to 2.7 s, Harmony 1.6 against 1.0 to
  1.2 s at 1M. At 100k PCA and Harmony are slower on the GPU (0.3 against
  0.6 to 0.9 s).
- **FFT tSNE is 3x to 4x faster on the GPU** (splat 1M: 105 s against 26 s).
  The default Barnes-Hut optimiser runs on the CPU in every row, so it barely
  moves (splat 1M: 481 s native CPU, 439 to 504 s on the GPU rows).
- **The GPU rows need more memory.** Peak footprint up to 1.6x the native
  CPU's (splat 1M: 8.8 GB against 14.3 and 13.0 GB). Not split by step.
- **Docker costs bixverse-py little.** The same CPU pipeline runs 1.08x to
  1.16x faster natively without tSNE (splat 1M from mtx: 37 s against 43 s).
  The R pipeline on its old stack paid 1.3x to 1.7x.
