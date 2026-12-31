# Results: up to 1M cells

Seconds per step, one repeat each. **OOM** marks the step where the container
was killed; **TIMEOUT** where no step finished for 45 min; **error 1** where
omicverse disk refuses its tSNE ([methods](methods.md#caveats)). Peak GB is cgroup
anon plus shared memory over the whole run, tSNE included. On-disk store GB is
what a run leaves in its scratch volume. Everything above the
[native runs](#native-runs-cpu-against-gpu) ran in Docker (8 cores, 24 GB);
the native runs (CPU, wgpu, MLX) are another environment and memory metric, so
they have their own tables. Setup, versions and caveats:
[methods](methods.md). The 10M run is in [results_10m](results_10m.md); what
is still to run is in [todo](todo.md).

Stack: bixverse 0.11.0 (R, manifoldsR 0.9.0), bixverse-py 0.7.0 (manifolds-rs
0.11.0), Scanpy 1.13.0 (V2 preset), scbix 0.3.1, scrapper 1.8.0, Seurat 6.0.1,
CyteArc 1.5.0, brisc 0.3.0, omicverse 2.5.0. Inputs are `DGE.mtx.gz`, the
gzipped h5ad and, for bixverse (R), bixverse-py, Scanpy and Scanpy + scbix, a Zarr
copy; every run starts from a cold file cache.

"bixverse (R)" is the R package, "bixverse-py" the Python one. Both wrap the same
Rust.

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
[methods](methods.md#caveats). Scanpy + scbix is Scanpy with the file readers,
kNN, UMAP, DGE and tSNE swapped for scbix's ([methods](methods.md#setup)).

## Simulation

Splat data with 24 batches, 12 groups and uneven group composition per batch,
fitted to the PBMC data ([methods](methods.md#data)).

![Time without tSNE and peak memory on the simulation](figures/scaling_splat.png)

![Wall time per step on the simulation, against the fastest per step](figures/steps_heatmap_splat.png)

![Peak memory per step on the simulation, against the leanest per step](figures/steps_memory_heatmap_splat.png)

### 100k cells (96,342 after QC)

<details>
<summary>Seconds per step, every framework and input</summary>

| step | bixverse (R) mtx | bixverse (R) h5ad | bixverse (R) zarr | bixverse-py mtx | bixverse-py h5ad | bixverse-py zarr | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy + scbix mtx | Scanpy + scbix h5ad | Scanpy + scbix zarr | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 2.4 | 2.2 | 2.4 | 2.0 | 1.6 | 1.9 | 20.1 | 4.0 | 2.3 | 17.2 | 4.1 | 2.2 | 2.1 | 1.9 | 33.3 | 5.4 | 36.2 | 7.9 | 15.2 | 48.1 | 11.8 | 1.1 | 2.4 | 10.3 |
| qc | 0.1 | 0.2 | 0.2 | 0.1 | 0.1 | 0.1 | 0.6 | 0.6 | 0.5 | 2.9 | 0.7 | 0.5 | 0.6 | 0.5 | 0.2 | 0.2 | 1.7 | 1.7 | 1.2 | 0.0 | 0.0 | 0.0 | 0.5 | 0.7 |
| normalise | n/a | n/a | n/a | n/a | n/a | n/a | 1.5 | 1.5 | 1.5 | 0.0 | 0.0 | 1.5 | 1.5 | 1.6 | 0.1 | 0.1 | 0.1 | 0.1 | 0.4 | 2.9 | 2.5 | 0.0 | n/a | n/a |
| hvg | 0.3 | 0.4 | 0.4 | 0.2 | 0.2 | 0.2 | 2.1 | 2.0 | 2.1 | 12.5 | 3.6 | 2.0 | 2.0 | 2.0 | 0.1 | 0.1 | 2.9 | 2.9 | 2.8 | 2.1 | 2.0 | 0.1 | 2.0 | 0.8 |
| pca | 0.6 | 0.5 | 0.5 | 0.4 | 0.5 | 0.5 | 2.0 | 2.0 | 2.0 | 7.5 | 3.1 | 2.0 | 2.0 | 2.0 | 2.7 | 2.5 | 6.0 | 6.0 | 54.9 | 5.5 | 5.5 | 0.4 | 5.8 | 10.9 |
| harmony | 0.6 | 0.8 | 0.8 | 0.5 | 0.6 | 0.6 | 5.6 | 5.5 | 5.6 | 5.6 | 5.7 | 5.6 | 5.6 | 5.6 | 12.1 | 12.0 | 11.3 | 11.0 | 11.5 | 14.4 | 11.8 | 0.4 | 80.2 | 75.9 |
| knn_snn | 0.6 | 0.5 | 0.5 | 0.5 | 0.5 | 0.5 | 65.0 | 65.3 | 67.3 | 64.9 | 65.5 | 20.9 | 20.9 | 20.9 | 6.3 | 6.3 | 7.5 | 7.4 | 7.5 | 24.3 | 24.5 | 0.9 | 0.9 | 0.9 |
| cluster | 0.5 | 0.5 | 0.6 | 0.4 | 0.4 | 0.4 | 2.8 | 2.8 | 2.9 | 2.7 | 2.8 | 2.8 | 2.7 | 2.9 | 13.5 | 12.6 | 17.3 | 17.1 | 18.0 | 14.4 | 14.7 | 0.2 | 0.2 | 0.2 |
| cluster_fast (qd) | 0.3 | 0.3 | 0.3 | 0.2 | 0.3 | 0.3 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | 17.5 | 17.6 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 0.7 | 0.6 | 0.6 | 0.6 | 0.6 | 0.5 | 13.2 | 13.0 | 13.4 | 12.6 | 13.2 | 0.7 | 0.7 | 0.7 | 38.2 | 37.7 | 45.3 | 44.7 | 44.8 | 83.7 | 83.6 | 0.7 | 7.8 | 7.8 |
| dge | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 | 8.6 | 8.7 | 8.7 | 264.1 | 86.0 | 0.5 | 0.5 | 0.5 | 3.2 | 3.2 | 9.8 | 9.6 | 62.0 | 6.2 | 6.0 | 0.0 | 0.2 | 0.5 |
| tsne_default | 13.6 | 13.8 | 13.7 | 13.7 | 13.7 | 13.7 | 139.8 | 142.7 | 147.3 | 143.4 | 160.1 | 16.0 | 16.7 | 16.6 | n/a | n/a | 125.0 | 131.9 | 130.7 | n/a | n/a | n/a | 147.7 | 161.0 |
| tsne_fft | 9.0 | 8.4 | 8.7 | 8.3 | 8.8 | 8.2 | 35.2 | 35.7 | 35.9 | 35.9 | 36.0 | 9.0 | 9.5 | 9.5 | n/a | n/a | 29.5 | 30.0 | 30.0 | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 5.2 | 5.0 | 5.0 | 5.0 | 5.3 | 5.1 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | 29.6 | 29.6 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **34** | **33** | **34** | **32** | **32** | **32** | **296** | **284** | **290** | **569** | **381** | **64** | **65** | **65** | **139** | **110** | **293** | **270** | **379** | **201** | **162** | **4** | **248** | **269** |
| total without tSNE | 6 | 6 | 6 | 5 | 5 | 5 | 121 | 105 | 106 | 390 | 185 | 39 | 39 | 39 | 110 | 80 | 138 | 109 | 218 | 201 | 162 | 4 | 100 | 108 |
| **peak GB** | **1.2** | **1.1** | **1.1** | **1.1** | **1.0** | **1.0** | **6.2** | **3.2** | **3.3** | **4.9** | **4.6** | **3.3** | **2.5** | **2.5** | **5.6** | **5.7** | **8.9** | **8.9** | **2.4** | **8.3** | **7.8** | **1.2** | **6.9** | **3.6** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| on-disk store GB | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.2 | 0.8 | 0.8 | 0.0 | 0.0 | 0.0 |

</details>

### 500k cells (482,409 after QC)

<details>
<summary>Seconds per step, every framework and input</summary>

| step | bixverse (R) mtx | bixverse (R) h5ad | bixverse (R) zarr | bixverse-py mtx | bixverse-py h5ad | bixverse-py zarr | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy + scbix mtx | Scanpy + scbix h5ad | Scanpy + scbix zarr | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 9.1 | 7.8 | 8.6 | 8.1 | 6.7 | 7.7 | **OOM** | 19.7 | 9.5 | 78.0 | 17.9 | 10.6 | 10.1 | 7.9 | 172.6 | 21.0 | 182.7 | 34.2 | 76.6 | 204.2 | 34.6 | 4.5 | 9.6 | 48.1 |
| qc | 0.4 | 0.4 | 0.4 | 0.1 | 0.1 | 0.1 | - | 2.7 | 2.7 | 13.3 | 3.0 | 2.7 | 2.7 | 2.6 | 1.0 | 1.0 | 8.7 | 8.6 | 4.2 | 0.1 | 0.1 | 0.1 | 2.3 | 3.0 |
| normalise | n/a | n/a | n/a | n/a | n/a | n/a | - | 3.0 | 3.1 | 0.0 | 0.0 | 3.1 | 3.1 | 3.0 | 0.4 | 0.4 | 0.7 | 0.7 | 1.9 | 12.4 | 12.2 | 0.2 | n/a | n/a |
| hvg | 0.6 | 0.4 | 0.4 | 0.3 | 0.3 | 0.3 | - | 4.6 | 4.6 | 53.3 | 14.6 | 4.7 | 4.9 | 5.2 | 0.4 | 0.5 | 15.5 | 16.0 | 12.4 | 6.5 | 6.4 | 0.3 | 4.2 | 3.2 |
| pca | 1.2 | 1.3 | 1.3 | 1.1 | 1.2 | 1.1 | - | 10.0 | 10.1 | 28.4 | 9.2 | 10.1 | 10.2 | 10.2 | 17.9 | 17.4 | **OOM** | **OOM** | 289.4 | 24.2 | 24.1 | 2.0 | **OOM** | 50.3 |
| harmony | 1.5 | 1.4 | 1.5 | 1.4 | 1.4 | 1.3 | - | 7.6 | 7.5 | 7.4 | 7.6 | 7.4 | 7.6 | 7.4 | 62.9 | 62.9 | - | - | 59.4 | 47.7 | 47.4 | 0.9 | - | 487.2 |
| knn_snn | 3.3 | 3.4 | 3.3 | 3.3 | 3.3 | 3.3 | - | 69.3 | 68.2 | 68.1 | 71.4 | 25.7 | 25.9 | 25.6 | 39.3 | 39.2 | - | - | 43.6 | 153.3 | 152.9 | 6.3 | - | 8.3 |
| cluster | 1.5 | 1.5 | 1.5 | 1.5 | 1.5 | 1.5 | - | 19.2 | 19.8 | 19.0 | 20.0 | 20.1 | 19.5 | 21.7 | 94.3 | 90.7 | - | - | 109.5 | 16.1 | 16.2 | 0.7 | - | 1.3 |
| cluster_fast (qd) | 1.8 | 1.8 | 1.8 | 1.6 | 1.7 | 1.7 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | 194.4 | 191.9 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 2.8 | 2.8 | 2.8 | 2.5 | 2.7 | 2.6 | - | 57.9 | 57.5 | 58.2 | 60.6 | 3.1 | 3.2 | 3.2 | 173.6 | 176.7 | - | - | 246.0 | 421.8 | 422.6 | 3.1 | - | 39.4 |
| dge | 1.7 | 1.7 | 1.7 | 1.5 | 1.5 | 1.5 | - | 20.1 | 20.0 | 1122.9 | 313.2 | 2.4 | 2.4 | 2.4 | 17.9 | 18.0 | - | - | 302.6 | 12.5 | 12.5 | 0.1 | - | 1.9 |
| tsne_default | 82.7 | 83.9 | 84.3 | 81.1 | 82.2 | 82.1 | - | 1213.4 | 1275.3 | 1272.2 | 1288.0 | 103.8 | 115.4 | 103.6 | n/a | n/a | - | - | 1282.1 | n/a | n/a | n/a | - | **error 1** |
| tsne_fft | 51.8 | 50.9 | 51.4 | 50.2 | 49.0 | 49.0 | - | 151.7 | 149.4 | 162.0 | 151.4 | 61.5 | 65.1 | 63.8 | n/a | n/a | - | - | 142.3 | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 35.4 | 36.5 | 36.1 | 34.5 | 34.7 | 34.5 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | 187.9 | 185.8 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **192** | **192** | **193** | **186** | **185** | **185** | failed | **1579** | **1628** | **2883** | **1957** | **255** | **270** | **257** | **768** | **614** | failed | failed | **2570** | **899** | **729** | **18** | failed | failed |
| total without tSNE | 22 | 21 | 21 | 20 | 19 | 19 | failed | 214 | 203 | 1449 | 517 | 90 | 90 | 89 | 580 | 428 | failed | failed | 1146 | 899 | 729 | 18 | failed | 643 |
| **peak GB** | **4.5** | **4.5** | **4.4** | **4.3** | **4.3** | **4.3** | **23.9** | **12.8** | **12.8** | **15.0** | **14.3** | **12.7** | **12.8** | **11.8** | **23.9** | **23.9** | **23.9** | **23.9** | **6.0** | **10.4** | **11.2** | **5.9** | **23.9** | **4.7** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 3.6 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 2.2 | 2.3 | 3.9 | 2.9 | 0.0 | 0.0 | 0.0 | 0.0 | 2.7 | 0.0 |
| on-disk store GB | 1.4 | 1.4 | 1.4 | 1.4 | 1.4 | 1.4 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 6.2 | 4.2 | 4.2 | 0.0 | 0.0 | 0.0 |

</details>

### 1M cells (964,763 after QC)

<details>
<summary>Seconds per step, every framework and input</summary>

| step | bixverse (R) mtx | bixverse (R) h5ad | bixverse (R) zarr | bixverse-py mtx | bixverse-py h5ad | bixverse-py zarr | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy + scbix mtx | Scanpy + scbix h5ad | Scanpy + scbix zarr | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 17.8 | 14.7 | 14.6 | 20.9 | 13.5 | 14.1 | **OOM** | 46.0 | 24.9 | 151.3 | 25.3 | 27.7 | 25.6 | 25.3 | **OOM** | **OOM** | **OOM** | **OOM** | 159.3 | 436.4 | 63.0 | 9.0 | 30.4 | 95.4 |
| qc | 0.5 | 0.7 | 0.7 | 0.3 | 0.3 | 0.3 | - | 5.9 | 5.8 | 25.4 | 4.5 | 5.8 | 5.8 | 5.7 | - | - | - | - | 8.5 | 0.1 | 0.1 | 0.1 | 4.8 | 6.1 |
| normalise | n/a | n/a | n/a | n/a | n/a | n/a | - | 5.1 | 5.0 | 0.0 | 0.0 | 4.9 | 5.0 | 5.0 | - | - | - | - | 3.9 | 26.4 | 26.5 | 0.4 | n/a | n/a |
| hvg | 0.8 | 0.7 | 0.7 | 0.7 | 0.6 | 0.6 | - | 10.7 | 9.1 | 103.0 | 22.3 | 10.9 | 10.3 | 9.1 | - | - | - | - | 24.6 | 11.5 | 11.4 | 0.4 | **OOM** | 6.4 |
| pca | 2.3 | 2.3 | 2.3 | 2.2 | 2.2 | 2.2 | - | 20.5 | 20.7 | 54.1 | 13.8 | 20.7 | 20.5 | 20.5 | - | - | - | - | 484.3 | 48.7 | 48.6 | 3.9 | - | 100.9 |
| harmony | 2.3 | 2.3 | 2.3 | 2.2 | 2.2 | 2.2 | - | 9.6 | 9.8 | 9.6 | 9.9 | 9.7 | 9.7 | 9.8 | - | - | - | - | 118.2 | 233.5 | 232.8 | 1.8 | - | 1009.8 |
| knn_snn | 7.8 | 7.5 | 7.6 | 7.6 | 7.7 | 7.6 | - | 74.7 | 74.3 | 74.8 | 75.9 | 34.2 | 34.6 | 33.9 | - | - | - | - | 93.3 | 373.0 | 372.0 | 14.8 | - | 22.9 |
| cluster | 2.8 | 3.4 | 3.0 | 3.0 | 2.9 | 3.0 | - | 42.0 | 43.9 | 47.8 | 51.5 | 42.6 | 44.0 | 49.2 | - | - | - | - | 303.0 | 19.8 | 20.4 | 1.2 | - | 2.9 |
| cluster_fast (qd) | 4.3 | 4.3 | 4.2 | 4.4 | 4.5 | 4.4 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | - | - | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 5.8 | 5.8 | 5.8 | 5.7 | 5.6 | 5.6 | - | 112.7 | 113.1 | 111.2 | 110.7 | 6.9 | 6.7 | 6.9 | - | - | - | - | 530.7 | 867.0 | 870.2 | 6.8 | - | 78.5 |
| dge | 4.0 | 4.0 | 4.1 | 3.6 | 3.6 | 3.6 | - | 35.1 | 34.4 | 2125.4 | 472.4 | 4.7 | 4.6 | 4.6 | - | - | - | - | 611.7 | 22.1 | 21.8 | 0.2 | - | 3.5 |
| tsne_default | 209.8 | 211.9 | 216.1 | 206.2 | 197.1 | 207.7 | - | **TIMEOUT** | **TIMEOUT** | **TIMEOUT** | **TIMEOUT** | 301.2 | 302.7 | 302.5 | n/a | n/a | - | - | **TIMEOUT** | n/a | n/a | n/a | - | **error 1** |
| tsne_fft | 135.8 | 134.5 | 135.5 | 133.7 | 131.8 | 140.0 | - | - | - | - | - | 209.5 | 199.9 | 200.7 | n/a | n/a | - | - | - | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 102.8 | 102.9 | 104.1 | 101.5 | 101.0 | 98.1 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | - | - | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **493** | **491** | **497** | **488** | **469** | **485** | failed | failed | failed | failed | failed | **679** | **669** | **673** | failed | failed | failed | failed | failed | **2039** | **1667** | **39** | failed | failed |
| total without tSNE | 44 | 41 | 41 | 46 | 39 | 39 | failed | 362 | 341 | 2703 | 786 | 168 | 167 | 170 | failed | failed | failed | failed | 2337 | 2039 | 1667 | 39 | failed | 1326 |
| **peak GB** | **8.3** | **8.2** | **8.2** | **8.0** | **7.9** | **7.9** | **23.9** | **23.9** | **23.9** | **18.5** | **18.1** | **23.9** | **23.9** | **23.9** | **23.9** | **23.9** | **23.9** | **23.9** | **10.9** | **10.3** | **12.2** | **16.2** | **23.9** | **8.9** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 3.6 | 3.3 | 2.1 | 0.0 | 0.0 | 3.1 | 4.0 | 4.0 | 3.9 | 3.8 | 3.7 | 3.8 | 0.0 | 0.0 | 0.0 | 0.0 | 4.0 | 0.0 |
| on-disk store GB | 2.7 | 2.7 | 2.7 | 2.7 | 2.7 | 2.7 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 12.5 | 8.5 | 8.5 | 0.0 | 0.0 | 0.0 |

</details>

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
| bixverse (R) | 11 | 0.980 | 0.960 | 0.255 | 0.868 | 0.305 | 0.430 | 0.971 | 0.263 | 0.989 | 0.975 | 0.977 | 0.978 | 0.895 | 0.975 |
| bixverse-py | 11 | 0.980 | 0.960 | 0.254 | 0.868 | 0.277 | 0.430 | 0.971 | 0.263 | 0.989 | 0.975 | 0.977 | 0.978 | 0.895 | 0.975 |
| bixverse-py wgpu (native) | 11 | 0.980 | 0.960 | 0.267 | 0.862 | 0.284 | 0.430 | 0.971 | 0.268 | 0.989 | 0.974 | 0.978 | 0.979 | 0.895 | 0.975 |
| bixverse-py MLX (native) | 11 | 0.979 | 0.960 | 0.264 | 0.978 | 0.298 | 0.430 | 0.971 | 0.264 | 0.989 | 0.974 | 0.978 | 0.979 | 0.895 | 0.975 |
| Scanpy | 11 | 0.967 | 0.939 | 0.237 | - | - | 0.430 | 0.953 | 0.231 | 0.988 | 0.960 | 0.963 | - | 0.891 | 0.975 |
| Scanpy + scbix | 10 | 0.957 | 0.934 | 0.151 | - | - | 0.430 | 0.953 | 0.230 | 0.988 | 0.960 | 0.963 | - | 0.891 | 0.975 |
| Scanpy dask | 10 | 0.953 | 0.931 | 0.151 | - | - | 0.430 | 0.952 | 0.233 | 0.988 | 0.959 | 0.962 | - | 0.891 | 0.975 |
| scrapper | 10 | 0.974 | 0.956 | 0.216 | 0.968 | 0.206 | 0.402 | 0.946 | 0.173 | 0.956 | 0.957 | - | 0.958 | 0.939 | 0.896 |
| Seurat std | 13 | 0.812 | 0.911 | 0.269 | - | - | 0.430 | 0.971 | 0.268 | 0.989 | 0.972 | 0.978 | - | 0.876 | 0.975 |
| Seurat BPCells | 13 | 0.788 | 0.907 | 0.270 | - | - | 0.430 | 0.971 | 0.268 | 0.989 | 0.972 | 0.978 | - | 0.876 | 0.975 |
| CyteArc | 10 | 0.960 | 0.932 | 0.143 | - | - | 0.377 | 0.952 | 0.129 | 0.972 | 0.958 | - | - | 0.927 | 0.881 |
| brisc | 11 | 0.977 | 0.958 | 0.280 | - | - | 0.430 | 0.974 | 0.358 | 0.981 | 0.977 | - | - | 0.291 | 0.984 |
| omicverse | 14 | 0.703 | 0.848 | 0.126 | - | - | 0.430 | 0.954 | 0.204 | 1.009 | 0.956 | 0.964 | - | 0.804 | 0.975 |
| omicverse disk | 15 | 0.692 | 0.838 | 0.140 | - | - | 0.430 | 0.953 | 0.203 | 1.010 | 0.961 | 0.964 | - | 0.804 | 0.975 |

#### 500k

| tool | clusters | ARI | NMI | rare F1 | ARI (qd) | rare F1 (qd) | HVG prec. | Harmony purity | rare purity | batch mix | UMAP purity | tSNE purity | tSNE (qd) purity | DGE R-prec. | DGE R-prec. shared |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| bixverse (R) | 12 | 0.869 | 0.930 | 0.304 | 0.789 | 0.311 | 0.426 | 0.969 | 0.297 | 0.982 | 0.974 | 0.977 | 0.978 | 0.894 | 0.976 |
| bixverse-py | 12 | 0.871 | 0.930 | 0.301 | 0.861 | 0.321 | 0.426 | 0.969 | 0.297 | 0.982 | 0.974 | 0.977 | 0.978 | 0.894 | 0.976 |
| bixverse-py wgpu (native) | 12 | 0.868 | 0.931 | 0.327 | 0.819 | 0.340 | 0.426 | 0.970 | 0.305 | 0.981 | 0.973 | 0.979 | 0.979 | 0.894 | 0.976 |
| bixverse-py MLX (native) | 12 | 0.885 | 0.935 | 0.340 | 0.887 | 0.336 | 0.426 | 0.970 | 0.307 | 0.981 | 0.973 | 0.978 | 0.979 | 0.894 | 0.976 |
| Scanpy | 10 | 0.959 | 0.937 | 0.159 | - | - | 0.428 | 0.954 | 0.263 | 0.982 | 0.961 | 0.966 | - | 0.890 | 0.976 |
| Scanpy + scbix | 11 | 0.972 | 0.945 | 0.239 | - | - | 0.428 | 0.955 | 0.265 | 0.982 | 0.963 | 0.967 | - | 0.890 | 0.976 |
| Scanpy dask | 10 | 0.959 | 0.937 | 0.163 | - | - | 0.428 | 0.954 | 0.266 | 0.982 | 0.961 | 0.967 | - | 0.890 | 0.976 |
| scrapper | 11 | 0.858 | 0.928 | 0.221 | 0.969 | 0.209 | 0.401 | 0.949 | 0.207 | 0.949 | 0.958 | - | 0.959 | 0.940 | 0.905 |
| Seurat BPCells | 15 | 0.702 | 0.878 | 0.315 | - | - | 0.428 | 0.970 | 0.309 | 0.981 | 0.972 | 0.980 | - | 0.694 | 0.966 |
| CyteArc | 12 | 0.878 | 0.920 | 0.345 | - | - | 0.400 | 0.958 | 0.176 | 0.966 | 0.964 | - | - | 0.934 | 0.883 |
| brisc | 17 | 0.979 | 0.960 | 0.336 | - | - | 0.427 | 0.975 | 0.406 | 0.975 | 0.980 | - | - | 0.321 | 0.987 |
| omicverse disk | 11 | 0.761 | 0.853 | 0.128 | - | - | 0.440 | 0.947 | 0.204 | 1.003 | 0.955 | - | - | 0.805 | 0.975 |

#### 1M

| tool | clusters | ARI | NMI | rare F1 | ARI (qd) | rare F1 (qd) | HVG prec. | Harmony purity | rare purity | batch mix | UMAP purity | tSNE purity | tSNE (qd) purity | DGE R-prec. | DGE R-prec. shared |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| bixverse (R) | 12 | 0.868 | 0.934 | 0.352 | 0.811 | 0.338 | 0.436 | 0.969 | 0.290 | 0.982 | 0.974 | 0.977 | 0.978 | 0.897 | 0.975 |
| bixverse-py | 13 | 0.793 | 0.912 | 0.346 | 0.981 | 0.348 | 0.436 | 0.969 | 0.290 | 0.982 | 0.974 | 0.977 | 0.978 | 0.897 | 0.975 |
| bixverse-py wgpu (native) | 13 | 0.807 | 0.915 | 0.351 | 0.869 | 0.350 | 0.436 | 0.969 | 0.289 | 0.982 | 0.973 | 0.978 | 0.979 | 0.897 | 0.975 |
| bixverse-py MLX (native) | 13 | 0.788 | 0.911 | 0.345 | 0.981 | 0.347 | 0.436 | 0.969 | 0.287 | 0.982 | 0.973 | 0.978 | 0.979 | 0.897 | 0.975 |
| Scanpy | 10 | 0.963 | 0.942 | 0.167 | - | - | 0.437 | 0.956 | 0.280 | 0.982 | 0.965 | - | - | 0.894 | 0.975 |
| Scanpy + scbix | 10 | 0.963 | 0.942 | 0.163 | - | - | 0.437 | 0.956 | 0.281 | 0.982 | 0.965 | 0.969 | - | 0.894 | 0.975 |
| Scanpy dask | 10 | 0.964 | 0.943 | 0.161 | - | - | 0.437 | 0.955 | 0.274 | 0.982 | 0.944 | - | - | 0.894 | 0.975 |
| Seurat BPCells | 14 | 0.764 | 0.898 | 0.345 | - | - | 0.437 | 0.968 | 0.281 | 0.982 | 0.971 | - | - | 0.628 | 0.912 |
| CyteArc | 10 | 0.968 | 0.945 | 0.184 | - | - | 0.402 | 0.958 | 0.185 | 0.963 | 0.965 | - | - | 0.934 | 0.879 |
| brisc | 31 | 0.870 | 0.930 | 0.338 | - | - | 0.436 | 0.974 | 0.365 | 0.976 | 0.977 | - | - | 0.336 | 0.987 |
| omicverse disk | 11 | 0.688 | 0.844 | 0.085 | - | - | 0.436 | 0.947 | 0.203 | 1.005 | 0.955 | - | - | 0.814 | 0.976 |

### What it shows

- **bixverse-py and brisc are in a league of their own.** From h5ad without
  tSNE: bixverse-py 5, 19 and 39 s, brisc 4, 18 and 39 s. Next come
  Scanpy + scbix (39, 90 and 167 s), Scanpy (105, 214 and 362 s, h5ad) and
  scrapper (80 and 428 s, OOM at 1M). bixverse-py is 9x to 22x faster than
  in-memory Scanpy, at a third of its memory at 500k and 1M (4.3 against
  12.8 GB, 7.9 against 23.9 GB).
- **R or Python, same thing.** bixverse (R) takes 6, 21 and 41 s from h5ad
  against 5, 19 and 39 s for bixverse-py, and peaks 0.1 to 0.4 GB higher. PCA,
  Harmony, kNN and UMAP are level; the rest of the gap is load, QC and DGE.
- **brisc gets there in memory, bixverse-py out of core.** Their totals are
  level; how they get there differs. brisc loads in 4.5 s at 500k against
  6.7 s and its Leiden and DGE take under a second (its DGE is no test).
  bixverse-py wins PCA from 500k and the kNN (3.3 against 6.3 s at 500k,
  7.7 against 14.8 s at 1M) and peaks lower at 1M (7.9 against 16.2 GB).
- **scbix takes Scanpy's slow steps out.** Same Scanpy pipeline, five steps
  swapped. At 100k: h5ad load 4.0 to 2.1 s, kNN 65 to 21 s, UMAP 13 to 0.7 s,
  DGE 8.7 to 0.5 s and Barnes-Hut tSNE 143 to 17 s. The total with tSNE drops
  from 284 to 65 s at 100k and from 1,579 to 270 s at 500k, and scbix finishes
  1M where Scanpy times out in tSNE. Scanpy's QC, PCA and Leiden stay, so it
  stays 4x to 8x behind bixverse-py without tSNE.
- **scbix reads what Scanpy can't.** The mtx loads in 2.2 s at 100k against
  20.1 s, and it gets through 500k and 1M where Scanpy OOMs at load. From h5ad
  it takes about half of Scanpy's time at every size. From Zarr there's little
  in it: 1.9 against 2.3 s at 100k, level at 1M (25 s). The load step
  includes Scanpy's cell and gene filters in both, not timed apart.
- **At 1M the in-memory heavyweights run out of road.** scrapper and Seurat
  standard OOM at load (Seurat already in PCA at 500k), omicverse in memory OOMs
  in HVG. Scanpy from h5ad and Zarr and Scanpy + scbix from every input reach
  the 24 GB cap with 2 to 4 GB of swap, so one finished run each is no promise;
  Scanpy times out in tSNE. bixverse-py peaks at 7.9 GB, omicverse disk at 8.9
  GB, CyteArc at 12.2 GB, BPCells at 10.9 GB and brisc at 16.2 GB.
- **Quality: a parity check.** bixverse (R) and bixverse-py score the same on every
  embedding and on DGE, within the spread of the established frameworks: Harmony purity 0.969 to 0.971 (others 0.946 to
  0.975), DGE R-precision on the shared genes 0.975 to 0.976, level with
  Scanpy and Seurat. brisc keeps the most of the rare group (rare purity 0.36
  to 0.41 against 0.26 to 0.30 for bixverse-py and 0.13 to 0.31 for the rest) but its DGE ranks detectable markers poorly
  (0.29 to 0.34 against 0.63 to 0.94), since it is not a test. Scanpy +
  scbix scores like Scanpy, bar one Leiden cluster fewer at 100k (rare F1 0.15
  against 0.24) and one more at 500k (0.24 against 0.16).
- **Cluster counts move, and ARI with them.** bixverse-py finds 11 clusters
  at 100k (ARI 0.98), 12 at 500k (0.87) and 13 at 1M (0.79). At 1M that is a
  coin toss: its mtx and Zarr runs and all three bixverse (R) runs find 12 (0.87). brisc's sNN fragments into 31
  clusters at 1M (ARI 0.87). The Scanpy rows find 10 or 11 (0.95 to
  0.97). omicverse's ARI sits at 0.69 to 0.76 at similar Harmony purity.
- **DGE: bixverse-py in seconds with a proper test.** 0.3 to 3.6 s for its
  Wilcoxon and 0.5 to 4.7 s for scbix's, against 3 to 18 s for scrapper (AUC),
  6 to 22 s for CyteArc, 9 to 35 s for in-memory Scanpy, 62 to 612 s for
  BPCells and 264 to 2,125 s for Scanpy dask's Wilcoxon (86 to 472 s from
  Zarr). brisc's 0.0 to
  0.2 s is no test.
- **tSNE: bixverse-py and scbix are 9x to 16x faster than Scanpy on Barnes-Hut,
  2x to 4x on FFT.** Barnes-Hut at 500k: 81 to 115 s against 1,213 to 1,288 s
  for the Scanpy rows and 1,282 s for BPCells. FFT: 49 to 65 s against 149 to
  162 s. Both build their kNN with kmknn, an exact search, at every size.
- **Disk: bixverse-py's store is the smallest.** 0.3, 1.4 and 2.7 GB, against
  0.8, 4.2 and 8.5 GB for CyteArc (counts cell- and gene-major) and 1.2, 6.2
  and 12.5 GB for BPCells (including the gene-major copy its DGE writes).

## PBMC

Parse 1M PBMC and random subsamples, the same stack as the simulation. On PBMC
the DGE groups are the 24 samples.

![Time without tSNE and peak memory on PBMC](figures/scaling_pbmc.png)

![Wall time per step on PBMC, against the fastest per step](figures/steps_heatmap_pbmc.png)

![Peak memory per step on PBMC, against the leanest per step](figures/steps_memory_heatmap_pbmc.png)

### 100k cells (69,412 after QC)

<details>
<summary>Seconds per step, every framework and input</summary>

| step | bixverse (R) mtx | bixverse (R) h5ad | bixverse (R) zarr | bixverse-py mtx | bixverse-py h5ad | bixverse-py zarr | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy + scbix mtx | Scanpy + scbix h5ad | Scanpy + scbix zarr | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 4.3 | 2.6 | 2.7 | 3.4 | 1.7 | 2.0 | 22.4 | 4.3 | 2.6 | 17.7 | 4.5 | 3.8 | 2.1 | 1.9 | 37.4 | 5.6 | 39.5 | 8.3 | 16.7 | 55.6 | 19.7 | 1.0 | 2.6 | 10.6 |
| qc | 1.0 | 1.1 | 1.1 | 0.1 | 0.1 | 0.1 | 0.7 | 0.8 | 0.7 | 3.0 | 0.8 | 0.7 | 0.8 | 0.7 | 0.2 | 0.2 | 1.8 | 1.8 | 1.1 | 0.1 | 0.1 | 0.1 | 0.5 | 0.7 |
| normalise | n/a | n/a | n/a | n/a | n/a | n/a | 1.5 | 1.5 | 1.5 | 0.0 | 0.0 | 1.5 | 1.5 | 1.5 | 0.1 | 0.1 | 0.1 | 0.1 | 0.5 | 2.9 | 2.5 | 0.0 | n/a | n/a |
| hvg | 0.2 | 0.3 | 0.2 | 0.2 | 0.2 | 0.2 | 2.0 | 2.0 | 2.0 | 12.9 | 4.0 | 2.0 | 2.0 | 2.0 | 0.1 | 0.1 | 3.3 | 3.3 | 3.6 | 4.5 | 4.4 | 0.2 | 1.9 | 0.7 |
| pca | 0.4 | 0.4 | 0.4 | 0.4 | 0.4 | 0.4 | 1.7 | 1.8 | 1.8 | 7.9 | 3.5 | 1.8 | 1.8 | 1.8 | 2.4 | 2.5 | 4.5 | 4.5 | 66.3 | 4.0 | 4.0 | 0.3 | 4.7 | 10.3 |
| harmony | 1.0 | 1.0 | 1.0 | 0.8 | 0.8 | 0.8 | 5.6 | 5.6 | 5.5 | 5.5 | 5.6 | 5.6 | 5.6 | 5.8 | 12.4 | 12.4 | 12.1 | 12.1 | 12.6 | 32.3 | 29.2 | 0.2 | 55.6 | 54.3 |
| knn_snn | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 | 65.1 | 66.3 | 65.3 | 64.9 | 65.7 | 20.8 | 20.9 | 20.7 | 4.2 | 4.2 | 5.2 | 5.4 | 5.6 | 16.7 | 16.5 | 0.6 | 0.6 | 0.6 |
| cluster | 0.5 | 0.5 | 0.5 | 0.4 | 0.4 | 0.4 | 1.9 | 1.9 | 1.9 | 1.9 | 2.5 | 2.4 | 1.9 | 2.4 | 9.0 | 9.6 | 15.2 | 15.3 | 15.5 | 14.6 | 14.4 | 0.2 | 0.2 | 0.2 |
| cluster_fast (qd) | 0.4 | 0.3 | 0.4 | 0.2 | 0.2 | 0.2 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | 10.2 | 10.5 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 0.4 | 0.4 | 0.4 | 0.4 | 0.4 | 0.4 | 10.9 | 11.1 | 11.5 | 10.9 | 11.3 | 0.5 | 0.5 | 0.6 | 27.8 | 27.8 | 33.6 | 33.8 | 33.7 | 58.0 | 58.5 | 0.4 | 6.4 | 6.4 |
| dge | 0.5 | 0.5 | 0.5 | 0.3 | 0.3 | 0.3 | 8.1 | 8.5 | 8.3 | 408.9 | 140.9 | 0.5 | 0.6 | 0.5 | 5.6 | 5.5 | 14.0 | 15.0 | 128.0 | 8.3 | 8.1 | 0.0 | 0.4 | 0.8 |
| tsne_default | 9.6 | 9.6 | 9.6 | 10.1 | 9.7 | 9.7 | 94.7 | 96.8 | 109.9 | 94.0 | 98.6 | 10.8 | 11.1 | 11.1 | n/a | n/a | 62.9 | 66.5 | 63.1 | n/a | n/a | n/a | 90.4 | **error 1** |
| tsne_fft | 6.4 | 6.4 | 6.3 | 6.0 | 6.0 | 6.0 | 32.3 | 31.4 | 31.7 | 32.5 | 31.1 | 6.5 | 6.5 | 6.6 | n/a | n/a | 21.6 | 21.6 | 22.3 | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 3.5 | 3.4 | 3.4 | 3.6 | 3.4 | 3.3 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | 20.9 | 20.9 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **28** | **27** | **27** | **26** | **24** | **24** | **247** | **232** | **243** | **660** | **369** | **57** | **55** | **55** | **120** | **89** | **214** | **188** | **369** | **197** | **157** | **3** | **163** | failed |
| total without tSNE | 9 | 7 | 7 | 6 | 5 | 5 | 120 | 104 | 101 | 534 | 239 | 40 | 38 | 38 | 99 | 68 | 129 | 100 | 284 | 197 | 157 | 3 | 73 | 85 |
| **peak GB** | **1.5** | **0.9** | **0.9** | **0.8** | **0.9** | **0.9** | **4.6** | **3.0** | **3.1** | **4.9** | **4.4** | **3.4** | **2.2** | **2.2** | **5.5** | **4.9** | **8.8** | **7.7** | **2.4** | **8.2** | **10.7** | **1.3** | **5.5** | **1.3** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| on-disk store GB | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 | 0.3 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.2 | 0.9 | 0.9 | 0.0 | 0.0 | 0.0 |

</details>

### 500k cells (346,259 after QC)

<details>
<summary>Seconds per step, every framework and input</summary>

| step | bixverse (R) mtx | bixverse (R) h5ad | bixverse (R) zarr | bixverse-py mtx | bixverse-py h5ad | bixverse-py zarr | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy + scbix mtx | Scanpy + scbix h5ad | Scanpy + scbix zarr | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 17.2 | 8.2 | 9.2 | 15.6 | 7.2 | 9.2 | **OOM** | 20.5 | 10.2 | 80.5 | 18.0 | 18.4 | 9.9 | 9.2 | 206.9 | 22.2 | **OOM** | **OOM** | 82.8 | 264.1 | 72.9 | 4.7 | 10.9 | 50.8 |
| qc | 2.2 | 2.2 | 2.1 | 0.3 | 0.3 | 0.3 | - | 3.6 | 3.7 | 13.5 | 3.2 | 3.6 | 3.6 | 3.6 | 1.0 | 1.0 | - | - | 4.3 | 0.1 | 0.1 | 0.2 | 2.2 | 3.2 |
| normalise | n/a | n/a | n/a | n/a | n/a | n/a | - | 2.8 | 3.0 | 0.0 | 0.0 | 2.8 | 2.8 | 2.9 | 0.4 | 0.4 | - | - | 2.2 | 11.1 | 11.1 | 0.2 | n/a | n/a |
| hvg | 0.5 | 0.5 | 0.5 | 0.4 | 0.4 | 0.5 | - | 4.2 | 4.3 | 54.6 | 14.5 | 4.3 | 4.3 | 4.3 | 0.4 | 0.4 | - | - | 13.5 | 15.5 | 15.3 | 0.3 | 4.0 | 3.1 |
| pca | 1.1 | 1.1 | 1.1 | 1.1 | 1.1 | 1.4 | - | 7.2 | 7.4 | 28.9 | 9.0 | 7.2 | 7.3 | 7.3 | 14.9 | 14.9 | - | - | 342.8 | 17.5 | 17.4 | 1.2 | 23.9 | 50.0 |
| harmony | 1.9 | 1.9 | 1.8 | 1.6 | 1.6 | 1.9 | - | 6.7 | 6.9 | 6.8 | 7.7 | 6.8 | 6.9 | 6.9 | 55.8 | 63.4 | - | - | 59.9 | 116.2 | 116.7 | 0.9 | 371.9 | 366.3 |
| knn_snn | 2.1 | 2.1 | 2.1 | 2.1 | 1.9 | 2.1 | - | 66.9 | 68.0 | 67.4 | 68.8 | 23.3 | 23.8 | 23.7 | 25.8 | 25.8 | - | - | 30.5 | 74.3 | 73.8 | 3.9 | 5.2 | 5.0 |
| cluster | 1.4 | 1.5 | 1.4 | 1.5 | 1.4 | 1.5 | - | 12.7 | 13.2 | 12.9 | 12.9 | 15.3 | 13.0 | 15.3 | 63.3 | 76.6 | - | - | 92.7 | 15.5 | 15.5 | 1.3 | 1.2 | 1.2 |
| cluster_fast (qd) | 1.2 | 1.2 | 1.2 | 1.0 | 1.1 | 1.1 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | 116.2 | 116.3 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 1.9 | 1.8 | 1.8 | 1.8 | 1.8 | 2.0 | - | 44.8 | 44.9 | 44.6 | 44.7 | 2.1 | 2.1 | 2.1 | 123.2 | 123.2 | - | - | 188.8 | 290.5 | 293.5 | 2.3 | 27.0 | 27.9 |
| dge | 1.9 | 2.0 | 2.0 | 1.5 | 1.5 | 1.7 | - | 17.9 | 17.7 | 2045.4 | 554.5 | 2.1 | 2.1 | 2.1 | 31.0 | 30.9 | - | - | 636.8 | 20.8 | 20.5 | 0.1 | 6.8 | 2.2 |
| tsne_default | 48.3 | 47.4 | 47.2 | 47.0 | 46.8 | 49.6 | - | 786.5 | 784.2 | 818.3 | 784.8 | 59.9 | 61.1 | 62.3 | n/a | n/a | - | - | 524.4 | n/a | n/a | n/a | 806.1 | **error 1** |
| tsne_fft | 27.0 | 26.3 | 26.7 | 25.8 | 26.5 | 27.1 | - | 104.8 | 106.3 | 107.8 | 105.2 | 30.8 | 31.5 | 31.3 | n/a | n/a | - | - | 94.8 | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 15.8 | 15.9 | 15.5 | 15.7 | 15.1 | 15.7 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | 116.4 | 117.0 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **121** | **111** | **112** | **114** | **106** | **113** | failed | **1079** | **1070** | **3281** | **1623** | **177** | **168** | **171** | **639** | **476** | failed | failed | **2074** | **826** | **637** | **15** | **1259** | failed |
| total without tSNE | 30 | 21 | 22 | 26 | 17 | 21 | failed | 187 | 179 | 2355 | 733 | 86 | 76 | 77 | 523 | 359 | failed | failed | 1454 | 826 | 637 | 15 | 453 | 510 |
| **peak GB** | **4.9** | **5.1** | **5.2** | **4.8** | **4.9** | **4.9** | **23.9** | **12.0** | **12.5** | **14.9** | **14.7** | **12.7** | **14.2** | **13.5** | **23.9** | **21.6** | **23.9** | **23.9** | **5.1** | **8.9** | **11.1** | **7.5** | **23.0** | **3.7** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 3.4 | 0.0 | 3.8 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 4.0 | 0.0 |
| on-disk store GB | 1.3 | 1.3 | 1.3 | 1.3 | 1.3 | 1.3 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 5.8 | 4.1 | 4.1 | 0.0 | 0.0 | 0.0 |

</details>

### Full data set (684,932 after QC)

<details>
<summary>Seconds per step, every framework and input</summary>

| step | bixverse (R) mtx | bixverse (R) h5ad | bixverse (R) zarr | bixverse-py mtx | bixverse-py h5ad | bixverse-py zarr | Scanpy mtx | Scanpy h5ad | Scanpy zarr | Scanpy dask | Scanpy dask zarr | Scanpy + scbix mtx | Scanpy + scbix h5ad | Scanpy + scbix zarr | scrapper mtx | scrapper h5ad | Seurat std mtx | Seurat std h5ad | Seurat BPCells | CyteArc mtx | CyteArc h5ad | brisc h5ad | omicverse h5ad | omicverse disk |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| load | 32.3 | 15.5 | 16.6 | 32.9 | 13.5 | 16.1 | **OOM** | 60.7 | **OOM** | 152.9 | 33.5 | **OOM** | 34.3 | 40.0 | **OOM** | **OOM** | **OOM** | **OOM** | 170.4 | 518.7 | 135.5 | 9.4 | **OOM** | 99.2 |
| qc | 3.1 | 3.4 | 3.6 | 0.5 | 0.6 | 0.6 | - | 7.6 | - | 25.7 | 6.2 | - | 7.2 | 7.2 | - | - | - | - | 10.9 | 0.1 | 0.1 | 0.3 | - | 6.2 |
| normalise | n/a | n/a | n/a | n/a | n/a | n/a | - | 4.6 | - | 0.0 | 0.0 | - | 4.5 | 4.6 | - | - | - | - | 6.1 | 21.9 | 22.3 | 0.4 | n/a | n/a |
| hvg | 0.8 | 0.8 | 0.8 | 0.7 | 0.7 | 0.7 | - | 10.3 | - | 103.6 | 27.5 | - | 9.2 | 9.2 | - | - | - | - | 30.6 | 28.4 | 28.1 | 0.5 | - | 6.1 |
| pca | 2.3 | 2.3 | 2.3 | 2.1 | 2.1 | 2.1 | - | 14.8 | - | 53.7 | 15.9 | - | 14.8 | 14.6 | - | - | - | - | 656.6 | 33.6 | 33.5 | 2.8 | - | 94.1 |
| harmony | 2.7 | 2.7 | 2.6 | 2.6 | 2.6 | 2.5 | - | 9.4 | - | 8.6 | 8.7 | - | 8.7 | 8.6 | - | - | - | - | 140.2 | 244.7 | 236.5 | 1.6 | - | 746.3 |
| knn_snn | 4.8 | 4.8 | 4.8 | 4.5 | 4.5 | 4.3 | - | 72.1 | - | 71.8 | 72.6 | - | 28.8 | 28.2 | - | - | - | - | 64.7 | 171.8 | 171.6 | 9.3 | - | 13.7 |
| cluster | 2.6 | 2.6 | 2.7 | 2.6 | 2.6 | 2.7 | - | 29.8 | - | 29.8 | 34.3 | - | 30.7 | 33.7 | - | - | - | - | 200.6 | 17.3 | 17.6 | 2.7 | - | 2.5 |
| cluster_fast (qd) | 2.7 | 2.7 | 2.7 | 2.6 | 2.8 | 2.8 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | - | - | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| umap | 4.0 | 3.8 | 3.9 | 3.6 | 3.7 | 4.0 | - | 77.1 | - | 76.9 | 77.3 | - | 4.6 | 4.4 | - | - | - | - | 423.0 | 583.3 | 584.0 | 4.2 | - | 55.6 |
| dge | 4.4 | 4.4 | 4.5 | 3.5 | 3.5 | 3.6 | - | 30.0 | - | **TIMEOUT** | 1197.0 | - | 4.2 | 4.1 | - | - | - | - | 1311.0 | 36.1 | 36.4 | 0.2 | - | 4.4 |
| tsne_default | 101.1 | 103.6 | 102.7 | 100.9 | 100.9 | 105.5 | - | 1956.2 | - | - | 1872.4 | - | 159.5 | 157.7 | n/a | n/a | - | - | 1363.2 | n/a | n/a | n/a | - | **error 1** |
| tsne_fft | 61.4 | 56.9 | 55.5 | 54.9 | 54.3 | 55.6 | - | 242.8 | - | - | 242.2 | - | 94.4 | 92.0 | n/a | n/a | - | - | 198.6 | n/a | n/a | n/a | n/a | n/a |
| tsne_quick (qd) | 35.5 | 35.4 | 36.4 | 33.8 | 33.8 | 35.0 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | - | - | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| **total** | **255** | **236** | **237** | **243** | **223** | **233** | failed | **2515** | failed | failed | **3588** | failed | **401** | **404** | failed | failed | failed | failed | **4576** | **1656** | **1266** | **31** | failed | failed |
| total without tSNE | 57 | 40 | 42 | 53 | 34 | 37 | failed | 316 | failed | failed | 1473 | failed | 147 | 155 | failed | failed | failed | failed | 3014 | 1656 | 1266 | 31 | failed | 1028 |
| **peak GB** | **8.4** | **8.3** | **8.4** | **8.0** | **8.1** | **8.2** | **23.9** | **23.9** | **23.9** | **18.0** | **20.5** | **23.9** | **23.9** | **23.9** | **23.9** | **23.5** | **23.9** | **23.9** | **9.6** | **8.7** | **11.1** | **17.8** | **23.9** | **6.9** |
| peak swap GB | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 3.6 | 4.0 | 2.7 | 0.0 | 0.0 | 4.0 | 4.0 | 4.0 | 3.8 | 3.9 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 3.1 | 0.0 |
| on-disk store GB | 2.6 | 2.6 | 2.6 | 2.6 | 2.6 | 2.6 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 11.5 | 8.1 | 8.1 | 0.0 | 0.0 | 0.0 |

</details>

brisc keeps a few more cells than the rest (69,454, 346,448 and 685,299): its
MT cut is <= 5% where the others use < 5%.

### What it shows

![Speed-up per step against in-memory Scanpy at 500k](figures/speedup_vs_scanpy_500k.png)

![Speed-up per step against Scanpy with Dask on Zarr on the full data set](figures/speedup_vs_scanpy_dask_full.png)

- **On real data brisc and bixverse-py are level again.** 3, 15 and 31 s
  without tSNE for brisc, 5, 17 and 34 s for bixverse-py from h5ad. brisc
  loads faster and skips the DGE test, bixverse-py wins UMAP (3.7 against
  4.2 s on the full data) and the kNN, and peaks at 8.1 GB against 17.8 GB.
- **bixverse (R) trails bixverse-py a little here.** 7, 21 and 40 s from h5ad
  without tSNE against 5, 17 and 34 s. Close to half of it is QC (3.4 against 0.6 s
  on the full data): the R package streams every cell for the MT proportions
  ([methods](methods.md#caveats)).
- **Everything else that holds the counts in memory dies or hits the cap.** On
  the full data Scanpy from mtx and Zarr, Scanpy + scbix from mtx, scrapper,
  Seurat standard and omicverse in memory OOM at load. Scanpy from h5ad gets
  through at the 24 GB cap in 316 s without tSNE, Scanpy + scbix in 147 s from
  h5ad and 155 s from Zarr. All three used up the 4 GB of swap, so read them as
  "finished once". The out-of-core designs finish: Scanpy dask from Zarr in
  1,473 s (from h5ad it times out in DGE), CyteArc in 1,266 s from h5ad (1,656 s
  from mtx), omicverse disk in 1,028 s to its tSNE error, Seurat + BPCells in
  3,014 s.
- **Against in-memory Scanpy** at 500k: bixverse-py from h5ad is 11x faster
  without tSNE (17 s against 187 s) at 40% of the memory (4.9 against
  12.0 GB). Scanpy + scbix takes 76 s.
- **Each out-of-core design pays somewhere.** bixverse-py writes its store at
  load (14 s from h5ad on the full data) and is fast after. Dask on Zarr
  spends 1,197 s in its Wilcoxon. BPCells re-evaluates its lazy chain on every
  pass (PCA 657 s, UMAP 423 s) and its DGE takes 1,311 s, the transpose to
  gene-major included. CyteArc converts up front (136 s from h5ad, 519 s from
  mtx), then spends 584 s in UMAP and 237 s in Harmony. omicverse disk spends
  746 s in Harmony.
- **scrapper survives 500k from mtx on swap.** The mtx row reaches the cap and
  finishes in 523 s without tSNE; the h5ad row peaks at 21.6 GB
  without swapping.

## Warm start

Reconnecting to data a cold run already converted (`WARM=1 scripts/run.sh`),
load step only, on the simulation. Not part of the comparison, which starts
from scratch every time. bixverse (R) and bixverse-py reopen their store
(`load_existing`); BPCells reopens the pre-filtered, pre-QC matrix and builds
the Seurat object; CyteArc reopens its store with every cell. Cold load s is
the mtx load step of the cold run; BPCells at 1M timed out later in that run,
its load step stands.

![Cold against warm load](figures/warm_start.png)

| data | framework | cold load s | warm load s | warm peak GB |
|---|---|---|---|---|
| Splat 100k | bixverse (R) | 2.4 | 0.3 | 0.3 |
| Splat 100k | bixverse-py | 2.0 | 0.1 | 0.0 |
| Splat 100k | Seurat BPCells | 15.2 | 2.0 | 0.5 |
| Splat 100k | CyteArc | 48.1 | 3.2 | 0.1 |
| Splat 500k | bixverse (R) | 9.1 | 0.6 | 0.3 |
| Splat 500k | bixverse-py | 8.1 | 0.3 | 0.2 |
| Splat 500k | Seurat BPCells | 76.6 | 9.8 | 0.6 |
| Splat 500k | CyteArc | 204.2 | 3.1 | 0.1 |
| Splat 1M | bixverse (R) | 17.8 | 0.9 | 0.4 |
| Splat 1M | bixverse-py | 20.9 | 0.8 | 0.1 |
| Splat 1M | Seurat BPCells | 159.3 | 20.2 | 0.8 |
| Splat 1M | CyteArc | 436.4 | 3.2 | 0.1 |

## Native runs: CPU against GPU

![Time without tSNE and peak footprint, native CPU against GPU](figures/native_scaling.png)

![Speed-up per step of the GPU rows over the native CPU](figures/native_gpu_speedup.png)

bixverse-gpu needs Metal, and Docker on macOS has no Metal access, so the wgpu
and MLX rows run natively (`TOOL=py scripts/run_native.sh`). Set against the
Docker rows that would mix the GPU in with the VM, so the GPU rows are compared
against the same bixverse-py pipeline run natively on the CPU
(`BACKEND=cpu`), with the Docker run's parameters: 8 threads, NNDescent for
the sNN graph, kmknn for the CPU tSNE kNN. Input is `DGE.mtx.gz`. bixverse-py
0.7.0 and bixverse-gpu 0.7.0 on Python 3.12; the MLX row is bixverse-gpu
built with `--features mlx`, with UMAP and tSNE still on wgpu. Simulation only;
the native 10M runs are in [results_10m](results_10m.md#native-runs-cpu-against-gpu).

Peak memory here is the macOS peak footprint from `/usr/bin/time -l`, without
a memory cap, so it doesn't compare with the Docker tables. macOS 27.0.1,
M1 Max.

Seconds without tSNE and peak footprint:

| run | splat 100k | splat 500k | splat 1M |
|---|---|---|---|
| native CPU | 4 s, 1.7 GB | 19 s, 5.5 GB | 38 s, 8.8 GB |
| native wgpu | 5 s, 2.5 GB | 16 s, 7.5 GB | 32 s, 12.6 GB |
| native MLX | 5 s, 2.7 GB | 15 s, 7.5 GB | 31 s, 14.3 GB |

### splat 100k

| step | native CPU | native wgpu | native MLX |
|---|---|---|---|
| load | 1.8 | 1.8 | 1.8 |
| qc | 0.0 | 0.0 | 0.0 |
| hvg | 0.1 | 0.1 | 0.1 |
| pca | 0.3 | 0.9 | 0.6 |
| harmony | 0.3 | 0.8 | 0.7 |
| knn_snn | 0.5 | 0.6 | 0.6 |
| cluster | 0.3 | 0.3 | 0.3 |
| cluster_fast (qd) | 0.2 | 0.2 | 0.2 |
| umap | 0.5 | 0.4 | 0.4 |
| dge | 0.3 | 0.3 | 0.3 |
| tsne_default | 12.0 | 11.7 | 11.4 |
| tsne_fft | 7.2 | 2.7 | 2.6 |
| tsne_quick (qd) | 4.1 | 3.0 | 3.1 |
| **total** | **28** | **23** | **22** |
| total without tSNE | 4 | 5 | 5 |
| **peak footprint GB** | **1.7** | **2.5** | **2.7** |
| on-disk store GB | 0.3 | 0.3 | 0.3 |

### splat 500k

| step | native CPU | native wgpu | native MLX |
|---|---|---|---|
| load | 8.2 | 7.5 | 7.4 |
| qc | 0.1 | 0.1 | 0.1 |
| hvg | 0.4 | 0.4 | 0.3 |
| pca | 1.0 | 1.1 | 0.9 |
| harmony | 1.0 | 0.7 | 0.6 |
| knn_snn | 3.0 | 2.2 | 1.9 |
| cluster | 1.2 | 1.2 | 1.2 |
| cluster_fast (qd) | 1.2 | 0.6 | 0.8 |
| umap | 2.4 | 1.3 | 1.3 |
| dge | 1.4 | 1.4 | 1.5 |
| tsne_default | 75.6 | 60.8 | 59.4 |
| tsne_fft | 42.2 | 10.3 | 10.5 |
| tsne_quick (qd) | 28.7 | 14.9 | 15.0 |
| **total** | **165** | **102** | **100** |
| total without tSNE | 19 | 16 | 15 |
| **peak footprint GB** | **5.5** | **7.5** | **7.5** |
| on-disk store GB | 1.4 | 1.4 | 1.4 |

### splat 1M

| step | native CPU | native wgpu | native MLX |
|---|---|---|---|
| load | 15.5 | 15.1 | 15.0 |
| qc | 0.1 | 0.1 | 0.2 |
| hvg | 0.6 | 0.6 | 0.6 |
| pca | 2.0 | 2.1 | 1.8 |
| harmony | 1.6 | 1.2 | 1.0 |
| knn_snn | 7.0 | 4.3 | 4.2 |
| cluster | 2.6 | 2.6 | 2.6 |
| cluster_fast (qd) | 3.0 | 1.3 | 1.4 |
| umap | 5.1 | 2.9 | 2.7 |
| dge | 3.2 | 3.3 | 3.2 |
| tsne_default | 190.0 | 133.6 | 132.4 |
| tsne_fft | 107.5 | 24.2 | 24.4 |
| tsne_quick (qd) | 82.4 | 37.6 | 35.1 |
| **total** | **418** | **228** | **223** |
| total without tSNE | 38 | 32 | 31 |
| **peak footprint GB** | **8.8** | **12.6** | **14.3** |
| on-disk store GB | 2.8 | 2.8 | 2.8 |

### What it shows

- **Without tSNE the GPU barely pays.** wgpu and MLX are slightly slower
  than the native CPU at 100k and 1.2x faster at 500k and 1M (splat
  1M: 38 s against 32 and 31 s).
- **Load caps the gain.** It is 15 to 16 s of the 31 to 38 s at 1M and runs
  the same CPU code in every row. The GPU wins where it runs: kNN 7.0 against
  4.2 to 4.3 s, UMAP 5.0 against 2.7 to 2.9 s, Harmony 1.6 against 1.0 to
  1.2 s at 1M. At 100k PCA and Harmony are slower on the GPU (0.3 against
  0.6 to 0.9 s).
- **FFT tSNE is 3x to 4x faster on the GPU** (splat 1M: 107 s against 24 s).
  The default Barnes-Hut optimiser runs on the CPU in every row and only its kNN
  moves to the GPU: level at 100k, 1.4x faster at 1M (190 s against 132 to 134 s).
- **The GPU rows need more memory.** Peak footprint up to 1.6x the native CPU's
  (2.7 against 1.7 GB at 100k; splat 1M: 8.8 GB against 12.6 and 14.3 GB). Not
  split by step.
- **Docker costs bixverse-py little.** The same CPU pipeline runs 1.06x to 1.22x
  faster natively without tSNE (splat 1M from mtx: 38 s against 46 s).
