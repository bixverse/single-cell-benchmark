# Methods

## Setup

- **Machine**: M1 Max, Docker Desktop, containers capped at
  `--cpus=8 --memory=24g`. The VM itself has ~23.4 GB plus ~4 GB swap, and that
  is the limit that actually bites. Slightly stricter than an Air. The 10M runs
  use a bigger VM (48.9 GiB) and `MEM=46g MEMSWAP=46g`, so they do not compare
  with the 1M tables; see [results_10m](results_10m.md).
- **GPU**: Docker has no Metal access, so the GPU rows run natively on macOS
  (`scripts/run_native.sh`, `TOOL=py`), on macOS 27.0.1 with Python 3.12.
  Two backends of bixverse-gpu: wgpu (the GPU row) and MLX (the MLX row).
  Native runs skip the VM, so their I/O and compute are faster than in
  Docker; the GPU rows are therefore compared against the bixverse-py CPU
  pipeline run natively too (`BACKEND=cpu`, same parameters as the Docker
  run), in their own tables. Simulation and Parse 10M only. No memory cap there. Peak
  memory is the process's peak footprint from `/usr/bin/time -l`: dirty
  anonymous and compressed memory plus the process's Metal allocations, but
  not clean file-backed pages, so like cgroup anon it does not charge the
  mapped bixverse store. It is not the same metric as cgroup anon.
- **MLX**: experimental, and not what a user gets from a plain install. The
  MLX backend is opt-in at build time: it needs mlx-c installed as a system
  library (`brew install mlx-c`, here mlx-c 0.7.0 against MLX 0.32.3) and
  bixverse-gpu built from source with `--features mlx` (tag `py-v0.7.0`); the
  PyPI wheel has no MLX. Apple Silicon only. PCA,
  Harmony, the kNN and the fast clustering's k-means run on MLX. UMAP and tSNE
  stay on wgpu, as the Python GPU embeddings have no MLX path in these runs;
  Leiden, DGE and the loaders are the same CPU code as the GPU row.
- **Memory**: cgroup `anon` sampled once a second (`docker/monitor.sh`). Page
  cache is excluded, so streaming tools are not charged for their files. This
  favours the out-of-core rows (bixverse, Seurat BPCells, Scanpy Dask,
  CyteArc, omicverse disk): the file pages they read or map do not count, while an
  in-memory row pays for every byte it holds. The cgroup cap counts cached
  pages too and reclaims them under pressure, so it still bounds every run.
  The monitor also logs `shmem` and `file_mapped`, to catch tools that hold
  data in shared memory rather than anon.
- **Cold reads**: every run script (`run.sh`, `run_native.sh`)
  empties the macOS file cache with `purge` before each run, so every load reads its input from disk. The cache
  that matters sits on the macOS side of the bind mount: dropping the VM's
  page cache did nothing (brisc at 100k loads in 0.7 s warm, 0.7 s after a VM
  drop, 1.6 to 1.9 s after `purge`). `purge` needs root, so it runs through a
  sudoers entry, `<user> ALL=(root) NOPASSWD: /usr/sbin/purge`; `COLD=0`
  skips it.
- **Disk**: `run.sh` records what a run leaves in its scratch volume
  (`scratch_kb`): the bixverse store and the BPCells matrix dirs. Input files
  are not counted. For bixverse and CyteArc that is the store written at load
  (CyteArc's holds the counts twice, cell-major and gene-major). For
  BPCells it also holds the gene-major copy of the normalised data that the
  DGE step writes (see Workflow): the store alone, measured right after load
  (`LOAD_ONLY=1`), is 3.7 GB on 1M simulated cells, against 12.5 GB after a
  full run.
- **Watchdog**: a run is killed when no step finishes for `STEP_TIMEOUT`
  seconds (45 min by default; 60 min for the 10M runs, 4 h for CyteArc and
  Seurat + BPCells there). The tables mark it as
  **TIMEOUT**.
- **Repeats**: one per run. Treat differences of a few seconds as noise.
- **bixverse**: loaders run at their default `csc_mem_gb = 8`; the sNN kNN is
  NNDescent at every size (`BIX_KNN=nndescent`, the harness default). Every
  framework's sNN kNN is approximate (Annoy, hnswlib or NNDescent), so this is
  like for like. The GPU and MLX rows use their GPU kNN.
- **bixverse-py**: the same Rust through the Python bindings
  (`pipelines/bixverse_pipeline.py`), same steps and parameters as the R
  pipeline, UMAP with `randomised = False` as manifoldsR's default. Its own
  image (`docker/bixverse-py.Dockerfile`, Python 3.12): bixverse and manifolds-rs
  from the PyPI wheels.
- **bixverse in R** (`pipelines/bixverse.R`, `bixverse_gpu.R`) stays in the
  harness but has no rows until the R packages are refreshed and rerun
  ([todo](todo.md)).
- **Scanpy + scbix**: Scanpy with five steps swapped for
  [scbix](https://github.com/bixverse/scbix) 0.3.1, which wraps the bixverse
  Rust around AnnData: the h5ad, Zarr and mtx readers (`scbix.io`), the kNN
  (`sc.pp.neighbors` with `scbix.knn.NNDescentIndex`, ann-search NNDescent),
  UMAP (`scbix.tl.umap`, manifolds-rs on Scanpy's graph), DGE
  (`scbix.tl.rank_genes_groups`, Wilcoxon with tie correction) and both tSNEs
  (`scbix.tl.tsne`, the manifolds-rs engine of bixverse-py, Barnes-Hut and
  `fft_3k`, kmknn as for bixverse-py). Every other step is the Scanpy row's
  code. Its own image (`docker/scbix.Dockerfile`, the Scanpy image plus scbix);
  everything from PyPI wheels. The filters after the read are Scanpy's and count
  as load. Its image has zarr 3.5.0, the Scanpy image 3.4.2; the effect is not
  measured. Written by bixverse's author too.
- **Scanpy Dask**: X read lazily from the h5ad in 50k cell CSR chunks, threaded
  scheduler. `sc.pp.calculate_qc_metrics` peaks at 16.6 GB transiently on 500k
  cells under Dask, whatever the chunk size, and kills the full data set. The
  Dask row therefore computes the three per-cell QC sums with `map_blocks`
  instead (6.2 GB peak, same cells kept). Everything else is stock Scanpy.
  It needs an h5ad; for an MTX-only source the conversion is not timed.
- **CyteArc**: imports the mtx or h5ad into its Zarr store at load
  (`MtxToZarr`, `H5adToZarr`), then streams every count pass from it. Its own
  Python 3.13 image (`docker/cytearc.Dockerfile`). Memory budget and workers
  at its defaults, which read the cgroup limits: 17.6 GB (75% of the cap) and
  8 workers. The budget plans block sizes; it is not a hard cap. Every result
  is written to the store as an artifact, and that I/O is in the step times.
  The harness calls the explicit chain (`features.hvgs`, `features.normalize`,
  `reduction.pca`, ...) rather than the `ds.pipeline.rna` recipe, which adds
  cell cycle, doublet scores and four Leiden resolutions; the order and the
  inputs of each call follow the recipe.
- **brisc**: in memory. The whole count matrix is read at load and stays in
  RAM; QC tabulates which cells pass rather than subsetting. Its own Python
  3.12 image (`docker/brisc.Dockerfile`), wheels from PyPI. `num_threads = 8`
  is set at load, as its default `os.cpu_count()` sees the VM's 10 cores, not
  the cap. h5ad only: its MTX reader wants the 10x layout. The simulated h5ad
  stores X chunked, which sends brisc to its fallback reader (forked h5py
  workers into shared buffers) instead of its threaded one; on an unchunked
  copy the warm load at 100k drops from 0.7 to 0.4 s. Since the gzip switch
  every h5ad is chunked, the Parse ones included. All rows read the same
  file, so the harness keeps it.
- **omicverse**: two rows from the same h5ad. `omicverse h5ad` reads it into
  memory; `omicverse disk` (`INPUT=disk`, `ov.read(storage="disk")`) streams X
  from it through anndataoom. Its own Python
  3.12 image (`docker/omicverse.Dockerfile`) with CPU torch, which its Harmony
  imports, and anndataoom built from its v0.1.9 tag, as it has no linux/arm64
  wheel. omicverse tracks you on import
  ([omicverse#1139](https://github.com/omicverse/omicverse/issues/1139)), so
  the image sets the opt-out and `run.sh` gives the container no network.

## Data

**Simulation**: [splatter-sc](https://github.com/bixverse/splatter-sc)
v0.1.1, a streaming Rust port of splatter's Splat simulator. It writes the
Parse layout (`DGE.mtx.gz` with `parse_gzip`) and an h5ad, plus the truth
(`cells_truth.tsv.gz`: batch and group per cell; `genes_truth.tsv.gz`: DE
factors per group). The h5ad follows `anndata.write_h5ad(compression="gzip")`
(dtypes, filters, h5py's chunk guess, resizable `X`) except the `X/data` and
`X/indices` chunk length: splatter-sc streams `X` and sizes its chunks from
the expected nonzeros, 0.9% to 2.8% off what h5py picks for the final count.

1. `scripts/estimate_splat.R` fits `splatter::splatEstimate` (splatter 1.32.0)
   on 5,000 PBMC cells that pass the benchmark QC, so means, library sizes and
   dispersion look like the PBMC data (`sim/splat_fit.json`).
2. `scripts/sim_params.py` adds the structure: 24 batches, 12 groups, seed 42.
   Group composition varies per batch (`batch.groupProb`): the smallest group
   sits in only 6 batches (about 1% of cells), another is missing from 8.
   `de.prob = 0.03`, `de.facLoc = 1.5`, `batch.facScale = 0.5`. The fitted
   `bcv.common` (0.36) buries splatter's default DE (`facLoc = 0.1` gives
   ARI 0.004); these values were tuned on 10k cells to leave visible batch
   effects and non-trivial clustering.
3. Three sizes, the same parameters: 100k, 500k and 1M cells (96,342, 482,409
   and 964,763 after QC). The simulation has no MT genes, so the MT filter
   is a no-op there. No MALAT1 either.

**Parse 1M PBMC**: 987,585 cells, 60,664 genes, 24 samples, plus random 100k
and 500k cell subsamples (`scripts/subsample.py`, seed 42). The mtx rows read
the subsampled mtx; the h5ad rows read `scripts/to_h5ad.py` output. That
conversion runs once, outside the timings, and is in memory; every h5ad row
(bixverse, bixverse-py, Scanpy, Scanpy + scbix, Scanpy Dask, scrapper,
Seurat, CyteArc, brisc, omicverse) is spared it. The zarr rows read
`scripts/to_zarr.py` output (`write_zarr` defaults: sharded, zstd level 0),
also converted outside the timings. Only the mtx rows pay for parsing text.

**Compressed inputs**: every data set ships as `DGE.mtx.gz` (gzip level 6,
splatter-sc's default and what `subsample.py` writes) and `DGE.h5ad` (gzip
level 4 without shuffle on every dataset, what `sc.write` and
`write_h5ad(compression="gzip")` give). That's how count matrices sit on most
people's disks, so decompression is part of the load. Before the switch the
inputs were plain `DGE.mtx` and uncompressed h5ads, 80.5 GB for the six data
sets against 20.2 GB now; the counts are identical, checked value by value.
Every Docker row has been rerun on the compressed inputs.

| data set | `DGE.mtx` | `DGE.mtx.gz` | h5ad uncompressed | h5ad gzip |
|---|---|---|---|---|
| splat_100k | 1.43 GB | 0.33 GB | 0.87 GB | 0.28 GB |
| splat_500k | 7.62 GB | 1.68 GB | 4.33 GB | 1.38 GB |
| splat_1m | 15.38 GB | 3.35 GB | 8.67 GB | 2.76 GB |
| parse_100k | 1.57 GB | 0.36 GB | 0.97 GB | 0.28 GB |
| parse_500k | 8.37 GB | 1.81 GB | 4.82 GB | 1.40 GB |
| parse_full | 16.68 GB | 3.58 GB | 9.54 GB | 2.75 GB |

Sizes in 10^9 bytes. Every mtx reader in the stack reads the `.gz` directly
(`Matrix::readMM`, BPCells `import_matrix_market`, `sc.read_mtx`, CyteArc's
`MtxReader`, bixverse from 0.8.4), checked against the plain file on 10k
simulated cells. CyteArc's `inspect_mtx` lists every mtx in the directory, so
its pipeline picks `DGE.mtx.gz` by name.

## Versions

Every row, PBMC and simulation, runs on the same stack.

| framework | versions |
|---|---|
| bixverse-py | bixverse 0.7.0 and manifolds-rs 0.11.0 (PyPI), Python 3.12 |
| bixverse-py GPU / MLX (native) | bixverse 0.7.0 and bixverse-gpu 0.7.0 (PyPI; the MLX row built from tag `py-v0.7.0` with `--features mlx`), manifolds-rs 0.11.0, Python 3.12 |
| Scanpy | 1.13.0 with the `ScanpyV2Preview` preset (anndata 0.13.4, dask 2026.8.0, illico 0.7.1, umap-learn 0.6.0, pynndescent 0.7.0, numba 0.68.1, openTSNE 1.0.4, scikit-learn 1.9.1), Python 3.13 |
| Scanpy + scbix | the Scanpy row plus scbix 0.3.1, ann-search 0.8.2 and manifolds-rs 0.11.0 (PyPI); anndata 0.14.0, zarr 3.5.0 |
| scrapper | 1.8.0 |
| Seurat | 6.0.1 (SeuratObject 5.4.0, BPCells 0.3.1, harmony 2.0.5, presto 1.1.0, uwot 0.2.5) |
| CyteArc | 1.5.0 (PyPI), Python 3.13 |
| brisc | 0.3.0 (PyPI), Python 3.12, OpenBLAS |
| omicverse | 2.5.0 (anndataoom 0.1.9, anndataoom-fast 0.1.6), Python 3.12 |

## Workflow

Same steps and parameters everywhere, each along the framework's standard
in-memory or out-of-core workflow from its vignettes. Some frameworks
document other routes for large data that are not benchmarked here:
scrapper's batch correction via `block =` plus MNN, Seurat's sketching.

1. **load**: pre-filter as bixverse does it. Genes in at least 5 cells first,
   then cells with at least 100 genes and 250 UMIs. bixverse fuses the
   log-normalisation into this streaming pass, so it has no separate
   normalise step. brisc keeps every gene and cell at load: its QC cuts
   (250 genes, 750 UMIs) cover the cell pre-filter, and the 5-cell gene set
   is counted at load and only used to restrict its markers.
2. **qc**: MT < 5%, total UMIs >= 750, detected genes >= 250. brisc's `qc`
   runs with its MALAT1 filter off (not part of the harness QC) and its MT
   filter off where there are no MT genes, as both raise otherwise. brisc
   finds MT genes by var name, so on PBMC its QC swaps the symbols in (null
   symbols take the Ensembl id, repeats a suffix). Its cut is <= 5% against
   < 5% elsewhere: brisc keeps 0.05% more cells on PBMC full (685,299 against
   684,932), CyteArc 3 more.
3. **normalise**: library size to 1e4 and log1p (bixverse, Scanpy, Seurat);
   centred size factors and log2 (scrapper defaults); CyteArc's default,
   library size to 1000 over the HVGs and log1p, computed lazily, so it runs
   after HVG selection and its cost lands in PCA. brisc's default, log1pPF
   (Ahlmann-Eltze and Huber 2023), after HVG selection, since its HVGs come
   from the raw counts. omicverse has no separate step: `ov.pp.preprocess`
   normalises and picks the HVGs in one call, timed as hvg. Its default is a
   library size of 5e5 without the highly expressed genes, then log1p.
4. **hvg**: 2000 genes, each framework's default method. Scanpy's preset
   picks `seurat_v3_paper` on the raw counts, so its HVG step runs before
   normalisation. brisc: Seurat v3 on
   raw counts, genes in at least 5 cells, no batch column (as for Scanpy; its
   tutorial passes one for multi-batch data).
   omicverse: Pearson residuals on the raw counts (`shiftlog|pearson`), with
   `identify_robust = False`, as its gene filter would drop genes from the DGE
   ranking.
5. **pca**: 30 components on the HVGs (scrapper via `runPca(subset =)`, as in
   its vignette). Scanpy and scrapper centre only; Seurat, bixverse and
   CyteArc also scale to unit variance. So does brisc, with a floor on the
   standard deviation (read from the 0.2.6 source). omicverse follows its
   tutorials: subset to the HVGs, scale to unit variance clipped at 10, PCA on
   the scaled layer. Scaling and subsetting are timed here.
6. **harmony**: by sample. Scanpy runs its own `sc.pp.harmony_integrate`
   (Scanpy 1.13 no longer calls harmonypy); Seurat calls `setThreads(8)`, as
   its threaded kernels (from 5.6.0) default to one thread. bixverse runs `harmony_sc`, its v2 Harmony. CyteArc
   runs its own Harmony2 (`reduction.harmony`), brisc its own `harmonize`.
   omicverse runs its bundled NumPy Harmony, which follows harmonypy 0.2.0.
7. **knn_snn**: k = 15. scrapper builds the kNN once (`findKNN` with Annoy)
   and hands it to both `buildSnnGraph` and `runUmap`, as
   `runAllNeighborSteps` in its vignette does; the harness calls the steps one
   by one to keep the per-step times. CyteArc: hnswlib index, k = 15
   neighbours and its fuzzy connectivity graph. brisc: its approximate
   `neighbors` at k = 15 (its default is 20), then `shared_neighbors`.
   omicverse: inverted-file kNN from anndataoom-fast and the UMAP-style
   connectivity graph.
8. **cluster**: Leiden, resolution 1. The graphs differ, so the cluster counts
   do not compare: Scanpy, CyteArc and omicverse cluster a UMAP-style fuzzy
   graph, Seurat and bixverse a Jaccard sNN pruned at 1/15 and 1/16, scrapper a rank-weighted sNN
   without pruning, brisc an sNN that keeps pairs sharing at least 3
   neighbours. brisc's default minimum cluster size is 5, so tiny fragments
   survive: at 1M it reports 31 clusters, of which 19 hold 114 cells between
   them. omicverse's default Leiden is a C++ port of brisc's, not leidenalg.
   - `cluster_fast (qd)`: k-means on the Harmony embedding down to
     4 x sqrt(n) centroids, a graph over the centroids (k = 15), Leiden at
     resolutions 1 and 2 on the same k-means, and each cell takes its
     centroid's label. The step time covers k-means and both Leiden runs.
     sqrt(n), the IVF and bluster `TwoStepParam` default, left the rare group
     merged with three neighbours at 100k (rare F1 0.09); 4 x sqrt(n) separates
     it (0.29 against 0.25 for plain Leiden on bixverse-py). Coarsening still trades resolution for speed:
     a group needs a few centroids of its own to survive. bixverse
     `fast_cluster_sc` (`fast_cluster_gpu_sc` on the GPU and MLX rows, k-means
     on the device); the centroid graph and k-means settings are each
     package's defaults otherwise. scrapper has no single call for it, so the
     harness composes `clusterKmeans`, `buildSnnGraph` on the centroids and
     `clusterGraph`, as bluster's `TwoStepParam` does. An extra row: not in
     the totals. CyteArc and brisc have no equivalent; omicverse is not run
     with one.
9. **umap**: defaults. CyteArc's step includes its k-means initialisation
   (`embeddings.initialization`) on the Harmony coordinates, as its recipe does.
   brisc's default follows umap-learn 0.6: Adam, on all 8 threads.
   omicverse's default is a multi-threaded C++ port of umap-learn's.
10. **dge**: one-vs-rest markers, each framework's default test: bixverse
    `find_all_markers_sc` (Wilcoxon, `min_prop = 0.05`; `find_all_markers`
    in bixverse-py), Scanpy `rank_genes_groups` (the preset's Wilcoxon with
    tie correction, through illico, which runs on Dask too), Scanpy + scbix
    its Wilcoxon (tie correction on), Seurat `FindAllMarkers` (presto),
    scrapper `scoreMarkers` (AUC), CyteArc `markers.search` (Mann-Whitney,
    scored by AUC as for scrapper; genes in at least 5 cells, groups frozen
    from the cell column with `snapshot_cluster_labels`). On BPCells, `FindAllMarkers` does not use
    presto but `BPCells::marker_features` once per group, which wants
    gene-major storage and otherwise warns and transposes on every call. The
    BPCells row therefore transposes the normalised data layer once with
    `transpose_storage_order`, as the warning advises, inside the DGE step:
    its time and its disk copy count against BPCells. It cut DGE from 404 to
    260 s on the 500k simulation and from 1,348 to 1,137 s on the full PBMC
    data, at 0.4 to 1.4 GB more peak memory and three times the disk. brisc's
    `find_markers` is not a test: it scores each gene by its detection rate
    in the group and the fold change of that rate against the rest, with no
    p-values. The harness takes every gene (`all_genes = True`) in at least
    5 cells and ranks on that fold change; a gene detected only in the group
    has an infinite fold change and is set just above the largest finite
    one. Ranking on detection rate instead scored worse at 100k (DGE AUROC
    0.69 against 0.95). omicverse's `find_markers` runs COSG, its default and
    the only method that streams from disk. COSG is a specificity score, not a
    test, and gives no p-values. The tutorials would run it on the HVG subset
    and rank only those 2,000 genes, so the harness passes the full gene set.
    On the simulation the groups are
    the true ones, so this tests the DE engine rather than the clustering. On
    PBMC they are the 24 samples, the same workload for everyone. Parse 10M
    tests five cytokines against PBS instead, see [results_10m](results_10m.md).
    CyteArc runs DGE before UMAP, its slowest step, so a timeout there only
    loses UMAP.
11. **tsne**: perplexity 30, each tSNE builds its own kNN at k = 3 x
    perplexity.
    - `tsne_default`: each framework's standard Barnes-Hut.
    - `tsne_fft`: FFT where it exists (bixverse `fft_3k`, `fft_3k_gpu` on the
      GPU, Seurat's FIt-SNE, openTSNE for Scanpy, manifolds-rs `fft_3k` for
      Scanpy + scbix).
    - `tsne_quick (qd)`: the quick-and-dirty Barnes-Hut of qdtsne (depth-capped
      tree) at scrapper's defaults: theta 1, 500 iterations, 250 early
      exaggeration at 12, max depth 7, and qdtsne's leaf approximation
      (repulsion once per leaf). bixverse's `bh_qd` uses it by default;
      scrapper's `runTsne` needs `leaf.approximation = TRUE`, which the harness
      sets (it cuts scrapper's step from 151 to 132 s on the 500k simulation).
      bixverse's own defaults (1,000 iterations) are overridden to match. scrapper and
      bixverse (`manifoldsR::tsne(approx_type = "bh_qd")`, and `"bh_qd"` on
      the GPU). Not a standard tSNE.
    - CyteArc has no tSNE row. Its only tSNE is SG-t-SNE-Pi on the
      connectivity graph (no perplexity), comparable to none of the above, and
      its `sgtsnepi` dependency has no linux/arm64 wheel.
    - brisc has no tSNE.
    - omicverse `tsne_default` is scikit-learn's, with `n_jobs = 8`.

On the simulation the score inputs (clusters, HVGs, embeddings, markers) are
written right after DGE, so a tSNE timeout only loses the tSNE rows.

The warm start (`WARM=1`) times only the reconnect: `load_existing` for
bixverse, `open_matrix_dir` plus `CreateSeuratObject` for Seurat + BPCells,
`DataStore` on the existing store for CyteArc. It needs a cold run of the same
tool and data set first, and lives in `<tool>_warm`. CyteArc's cold run is
load-only (`LOAD_ONLY=1`), since only the store is reopened.

Inside tSNE, bixverse-py and Scanpy + scbix build their kNN with kmknn at
every size, bixverse-py's default (`BIX_TSNE_KNN=kmknn`, the harness
default). Every other tool's tSNE runs its default kNN:

| tSNE | implementation | kNN |
|---|---|---|
| Scanpy `tsne_default` | scikit-learn `TSNE` (MulticoreTSNE not installed) | `NearestNeighbors(algorithm = "auto")`, exact |
| Scanpy `tsne_fft` | openTSNE 1.0.4 | `neighbors = "auto"`: Annoy from 1,000 points |
| Seurat `tsne_default` | Rtsne 0.17 | exact VP tree (bhtsne) |
| Seurat `tsne_fft` | FIt-SNE via `fftRtsne` | Annoy (`ann_not_vptree = TRUE`) |
| scrapper `tsne_quick` | qdtsne | Annoy (`BNPARAM = AnnoyParam()`) |
| Scanpy + scbix | manifolds-rs (`scbix.tl.tsne`) | kmknn |
| bixverse-py GPU / MLX | bixverse-gpu | GPU IVF (its default) |

For UMAP, bixverse, Scanpy and scrapper reuse the k = 15 neighbours; Seurat
rebuilds them.

## Quality scores

`scripts/score.py` scores every run on a simulated data set against the
truth. Embedding scores use a 50k cell subsample at larger sizes.

- **Clustering**: ARI and NMI against the true groups; per-group F1 of the
  best-matching cluster, and its value for the smallest group (rare F1).
- **Embeddings** (PCA, Harmony, UMAP, tSNE): share of the 15 nearest
  neighbours in the same true group (purity), overall and for the rare group.
  For PCA and Harmony also: group silhouette; batch mixing, the batch entropy
  of each cell's neighbours over that of 15 random cells of its own group
  (1 is perfect mixing given the uneven composition); and a probe ARI from
  the same Leiden on every embedding.
- **HVGs**: share of the selected genes that are DE in some group.
- **DGE**: true up-regulated markers per group (`DEFacGroup > 1`). AUROC and
  R-precision over all genes, where genes a tool did not report rank last, so
  its filters count; the same on the genes every tool reported (shared), so
  only the ranking counts; and against detectable markers only, those
  detected in at least 10% of their own group's cells.

Probe ARI from a single Leiden run swings by up to 0.1 on near-identical
embeddings, as does native ARI between Seurat standard and BPCells, which run
the same code. Purity and batch mixing are the stable scores.

Parse 10M has no truth. `scripts/score_10m.py` scores its clusters against
Parse's `cell_type` annotation, with the same ARI, NMI and F1 plus purity (share
of cells whose type is the most common one in their cluster).

## Caveats

- **Written by bixverse's author.** The harness, the parameter choices and
  this text come from the maintainer of bixverse; the caveats below try to
  name every place that favours it.
- **One repeat, one machine, one simulation seed.** Apple Silicon under
  Docker, not a real 24 GB laptop. Reruns of the same bixverse configuration
  moved the load step by up to 35 s, mostly in the MTX reader's file passes.
- **gzip doesn't split.** Every mtx reader has to inflate one gzip stream, so
  that part of the load runs on one thread whatever the parser does after.
  The h5ad readers inflate chunk by chunk. How much either costs is not
  measured yet.
- **Peak memory includes tSNE.** It is the whole-run peak.
- **Docker on macOS runs in a VM.** bixverse-py from mtx runs 1.06x to 1.22x
  faster natively without tSNE (46 against 38 s at 1M), and 1.7x at 10M from
  h5ad (862 against 520 s), most of it in the load. The other frameworks likely
  pay a similar VM tax; only bixverse was run both ways. On a Linux host it
  should be smaller; not measured.
- **Native 10M runs straight after a Docker run load slowly.** Two native CPU
  runs started right after a 10M Docker run loaded in 365 and 346 s, with three
  times the page faults. A third, 25 min later and with the Docker VM shut down,
  took 216 s. Memory still held by the VM would fit, but we haven't tested it.
  The table has the third run, the other two are in
  `results/parse_10m/bixverse_py_native_after_docker_*`.
- **Not every row ran on the same day.** The bixverse-py and scbix rows were rerun
  on 28 December 2026 for new versions, every other row is older. Same machine and
  harness.
- **Splat is the easy case.** No gene-gene structure beyond the DE, no
  continuous states, convex groups of similar density, and a multiplicative
  batch effect on every gene. The quality scores rank pipelines on that, not
  on real data.
- **Uncorrected batch mixing is not a quality score.** HVG selectors that
  keep well-expressed genes (scrapper) see more of Splat's per-gene
  batch effect, as well as more of the group signal.
- **Cluster counts flip between 11, 12 and 13.** Across rows and reruns with
  the same embedding quality, Leiden returns a different count, and ARI moves
  with it (about 0.87 with 12 clusters against 0.79 with 13 at 1M; 0.98 with
  11 against 0.89 with 12 at 100k). It is not tested across Leiden seeds.
- **Harness code.** The R pre-filter for scrapper and Seurat standard counts
  detections from the sparse slots, but subsetting the matrix still copies
  it; part of their in-memory OOMs may be ours. The Scanpy Dask QC is
  hand-written (see Setup). CyteArc keeps 3 to 5 more PBMC cells than the
  other rows (69,415, 346,264 and 684,935); its QC columns are its own, and
  whether they count genes before or after the 5-cell gene filter is not
  checked. Same cells on the simulation.
- **BPCells DGE includes a transpose.** See Workflow, step 10. Without it
  `FindAllMarkers` on BPCells transposes once per group and is slower; with
  it the step writes a gene-major copy of the data (7.7 GB on the full PBMC
  data). The split between transpose and marker test is not timed.
- **brisc's DGE is not a test.** It ranks by detection rate and fold change
  in detection rate with no test at all, so its 0.0 to 0.2 s DGE step does
  not compare with the others, and it ranks detectable markers poorly
  (R-precision 0.29 to 0.34 against 0.63 to 0.94 for the rest). Marked * in
  the step heatmaps.
- **Scanpy Dask's Wilcoxon is slow.** illico's Wilcoxon on Dask takes 264 s
  at 100k and 1,123 s at 500k on the simulation, against 9 and 20 s in
  memory, and times out in DGE on the full PBMC data. From Zarr it takes 86
  and 313 s.
- **omicverse's markers are not a test either.** Its 0.2 to 6.8 s DGE step is
  a COSG score and does not compare with the Wilcoxon rows. Marked * in the
  step heatmaps.
- **omicverse's disk row needs a workaround.** Its disk tutorial subsets to the
  HVGs and then scales, which crashes in 2.5.0 (`RuntimeError: no original
  implementation recorded for chunked_mean_var`). The harness passes
  `backend = "python"` to `ov.pp.scale` in disk mode, which
  may be slower than the C++ kernel; not measured. Everything else
  runs its default backend.
- **omicverse in memory stops at the cap.** On the simulation it OOMs at 500k
  in PCA and at 1M in HVG selection; on PBMC it finishes 500k at 23.0 GB and
  OOMs at load on the full set. Our full gene copy for the markers adds to the
  peak, but dropping its counts layer did not save the 500k simulation run.
  In memory, scaling writes a dense float64 layer (read from the 2.5.0
  source); whether that sets the peak is not measured.
- **omicverse's disk tSNE needs the whole object in memory**, although it only
  uses the Harmony embedding. At 100k on the simulation it fits; on PBMC and
  from 500k up omicverse refuses (it estimates 24 to 87 GB), so those runs exit
  with an error after DGE. That is what a standard caller gets, and it is left
  in.
- **omicverse's Harmony is single-threaded NumPy on the CPU.** It takes 64%
  to 76% of the disk row's time without tSNE. Its faster CUDA and MLX paths
  need a GPU that Docker does not give it. This works against omicverse.
- **The gzip h5ads count against omicverse's disk row.** It streams X from the
  compressed file instead of its own store, so it can pay for decompression on
  each pass. How much is not measured.
- **omicverse's clustering varies between runs.** At 100k the disk row gave 13
  clusters in one run and 15 in another. Its ARI is lower than Scanpy's (0.70
  against 0.97 at 100k) at similar Harmony purity; the cause is not checked.
- **`cluster_fast` on the CPU barely beats the Leiden it replaces, if at all.**
  bixverse-py takes 0.3 against 0.4 s at 100k, 1.6 s for both at 500k and 4.2
  against 3.3 s at 1M on the simulation, and 1.1 against 1.4 s at 500k on PBMC;
  scrapper 192 against 91 s at 500k on the simulation. It is
  in the tables as an option, not in the totals.
- **scrapper survives 500k on swap.** Both scrapper rows on the simulation and the
  mtx row on PBMC reach the 24 GB cap at 500k and finish by swapping, so those
  times include swap traffic. The PBMC h5ad row peaks at 21.6 GB without swap.
- **No scrapper HDF5 row.** scrapper on an `HDF5Array::H5ADMatrix` takes
  15 min at 100k from the gzip h5ad and times out in DGE at 1M.
- **No OSCA row.** The Bioconductor stack (scuttle, scran, scater) on the
  same HDF5-backed matrix does not finish HVG at any size from 500k up within
  45 min, and its forked workers OOM at 100k in PCA and DGE. Its row-wise
  kernels (`modelGeneVar`, `scoreMarkers`) see a delayed, non-pristine matrix
  after `logNormCounts`, so beachmat falls back to R-level block processing,
  and HDF5Array's CSC extractor loads every column for each row block of the
  cell-major file. scran 1.40 and scuttle 1.22 deprecate these functions in
  favour of scrapper.
- **Scanpy pays a first-run cost.** Each run is a fresh container, so numba
  compiles its kernels every time; the numba cache is partial and lost with
  the container. This is what a user running the pipeline once sees, and it
  is left in. Scanpy's kNN takes 65 s at 100k and 69 s at 500k, a fixed cost
  that inflates its 100k totals and the speed-ups against it there. With
  scbix's NNDescent the step takes 21 and 26 s; how much of either is
  compilation or Scanpy's graph construction is not measured.
- **CyteArc pays a first-run cost too.** Its kNN and Leiden compile numba
  kernels on first use, and each container run pays it, as for Scanpy.
- **tSNE settings are each framework's own.** Iteration counts and learning
  rates are not matched; `sc.tl.tsne` hard-codes `learning_rate = 1000`.
- **UMAP settings are each framework's own.** Epochs, optimiser and graph
  weights are not matched.
- **UMAP optimisation is single-threaded in Seurat, scrapper and CyteArc.** uwot under
  Seurat (`n_sgd_threads = 0`), scrapper's `runUmap`
  (`parallel.optimization = FALSE`) and CyteArc's `embeddings.umap`
  (`parallel=False`) run it on one thread by default. Everyone else uses all 8:
  bixverse and scbix (`adam_parallel`), brisc (Adam), omicverse, and Scanpy, whose
  `ScanpyV2Preview` preset picks umap-learn 0.6's Adam. `sc.tl.umap` passes
  `parallel=False` there, but that kernel ignores it: about 7 cores busy on 60k
  simulated cells. This favours the multi-threaded ones.
- **Harmony is not one implementation.** Seurat runs the R harmony package
  (with `project.dim = TRUE`); Scanpy, scrapper, bixverse, CyteArc and brisc
  their own; omicverse a bundled port of an older harmonypy.
- **Per-step times of the lazy rows shift work between steps.** Scanpy Dask,
  BPCells, scrapper, CyteArc and omicverse defer computation, so a step can pay for work
  queued earlier. Compare their totals, not single steps.
- **brisc runs on OpenBLAS.** MKL is x86-only and Accelerate macOS-only, so
  linux/arm64 gets OpenBLAS, which brisc's docs call slower. This works
  against brisc; by how much is not measured.
- **brisc's peak and its max RSS disagree.** The tables count cgroup anon
  plus shmem, 16.2 GB at 1M for brisc 0.3.0, while its main process's max
  RSS is 12.4 GiB (1.2 GB against 1.5 GiB at 100k). Which buffers make the
  gap is not checked.
- **Defaults differ** in scaling, normalisation and graph construction; see
  Workflow.

## Running it

```bash
# PBMC
uv run scripts/subsample.py ~/Desktop/parse_pbmc_1m data/parse_100k 100000
uv run scripts/to_h5ad.py data/parse_100k

# Parse 10M: the h5ad from Parse as data/parse_10m/DGE.h5ad. run.sh sets the
# batch, the DGE contrasts and no tSNE for parse_10m* itself
uv run scripts/prep_10m.py data/parse_10m   # DGE.zarr and the csv side files
MEM=46g MEMSWAP=46g STEP_TIMEOUT=3600 INPUT=dask_zarr TAG=dask_zarr scripts/run.sh scanpy parse_10m
TOOL=py BACKEND=cpu scripts/run_native.sh parse_10m   # or wgpu, mlx

# simulation (splatter-sc 0.1.1: cargo install splatter-sc --version 0.1.1).
# The configs in sim/ are committed; they came from these two lines
Rscript scripts/estimate_splat.R data/parse_100k sim/splat_fit.json   # needs splatter
python3 scripts/sim_params.py sim/splat_fit.json 100000 data/splat_100k > sim/splat_100k.json
splatter-sc sim/splat_100k.json   # and splat_10k (smoke test), splat_500k, splat_1m

# images, and the native library for the GPU row
docker build -f docker/r.Dockerfile -t scbench-r .
docker build -f docker/py.Dockerfile -t scbench-py .
docker build -f docker/cytearc.Dockerfile -t scbench-cytearc .
docker build -f docker/brisc.Dockerfile -t scbench-brisc .
docker build -f docker/omicverse.Dockerfile -t scbench-omicverse .
docker build -f docker/bixverse-py.Dockerfile -t scbench-bixverse-py .
docker build -f docker/scbix.Dockerfile -t scbench-scbix .
# bixverse and manifoldsR sources packed into vendor/ (see the
# header of docker/r-local.Dockerfile)
docker build -f docker/r-local.Dockerfile -t scbench-r:local .
# native venvs for TOOL=py: pyenv from PyPI, pyenv-mlx the same plus
# bixverse-gpu built with MLX (needs mlx-c); see the header of scripts/run_native.sh

# cold reads: every run script calls `sudo -n /usr/sbin/purge` first (COLD=0 skips it).
# Once, in a real terminal:  sudo visudo -f /etc/sudoers.d/purge
#   and add:                 <user> ALL=(root) NOPASSWD: /usr/sbin/purge

# tool: bixverse | bixverse_py | scanpy | scanpy_scbix | cytearc | brisc | omicverse | scrapper | seurat_standard | seurat_bpcells
# INPUT: mtx | h5ad | zarr (bixverse_py, scanpy) | dask | dask_zarr (scanpy); scanpy_scbix mtx | h5ad | zarr; brisc h5ad only; omicverse h5ad | disk.
# DGE_METHOD overrides Scanpy's and omicverse's marker method
[COLD=0] [INPUT=h5ad] [BIX_KNN=nndescent] [BIX_TSNE_KNN=kmknn] [TAG=suffix] [STEP_TIMEOUT=2700] [R_IMAGE=scbench-r:local] scripts/run.sh <tool> <dataset>
INPUT=mtx|h5ad|zarr TAG=<input> scripts/run.sh scanpy_scbix <dataset>
TOOL=py BACKEND=wgpu|mlx|cpu scripts/run_native.sh <dataset>   # bixverse-py on Metal (wgpu, MLX) and its native CPU control
LOAD_ONLY=1 TAG=disk scripts/run.sh bixverse_py <dataset>   # on-disk store only
INPUT=h5ad TAG=h5ad scripts/run.sh brisc <dataset>
INPUT=disk TAG=disk scripts/run.sh omicverse <dataset>   # streams the h5ad; INPUT=h5ad TAG=h5ad reads it into memory

# warm start: reconnect to what the last cold run left in the scratch volume
WARM=1 scripts/run.sh bixverse_py splat_100k       # or seurat_bpcells, cytearc

uv run scripts/tables.py results   # add parse_10m for the 10M tables
uv run scripts/score.py results/splat_100k data/splat_100k   # writes quality.csv
INPUT=h5ad TAG=h5ad_24g MEM=24g MEMSWAP=24g STEP_TIMEOUT=3600 scripts/run.sh bixverse_py parse_10m   # the 24 GiB run
uv run scripts/score_10m.py results/parse_10m data/parse_10m   # the same for Parse 10M

# figures in docs/figures (ggplot2, patchwork)
uv run scripts/tables.py --long results > docs/figures/results_long.csv
uv run scripts/tables.py --warm results > docs/figures/warm_long.csv
uv run scripts/tables.py --native-long results > docs/figures/native_long.csv
Rscript scripts/plots.R
```
