# single-cell-benchmark

**Want to analyse 10 million cells in 24 GB of memory? Think that's not possible?
Well...**

bixverse-py takes 9.7M PBMCs from a gzipped h5ad through QC, HVG, PCA, Harmony,
kNN, Leiden, DGE and UMAP in about 13 minutes. On a MacBook, in Docker with 8
cores and a hard 24 GiB cap, no swap, no GPU. Peak: 22 GiB. [Here's how everyone
else does](#parse-10m-pbmc).

## Description

How far do single cell frameworks get on a MacBook Air class machine, and do
they still get the right answer? The same eleven step workflow in every
framework (load, QC, normalise, HVG, PCA, Harmony, kNN/sNN, Leiden, UMAP, DGE,
tSNE), in Docker capped at 24 GB and 8 cores to mimic a small laptop.

The main data are Splat simulations of 100k, 500k and 1M cells with
[splatter-sc](https://github.com/bixverse/splatter-sc), fitted to real PBMC
data: 24 batches, 12 groups, a rare group in a quarter of the batches. The
truth is known, so every run is scored on clustering, embeddings, batch
integration, HVGs and markers, not just timed. The Parse Biosciences 1M PBMC
data set (987,585 cells) is the real-data check on speed and memory.

Every data set comes as two compressed inputs, the way they sit on most
people's disks: `DGE.mtx.gz` (gzip level 6) and `DGE.h5ad` (gzip level 4, no
shuffle, the layout `sc.write` and `anndata.write_h5ad(compression="gzip")`
give). Decompression counts as part of the load, and every run starts from a
cold file cache. All six data sets take 19 GB on disk.

The benchmarks ran within Docker on a MacBook M1 Max. The out-of-core designs
also get the Parse 10M PBMC data set, see [below](#parse-10m-pbmc).

## Headline

[![Wall time per step on the 1M simulation, split by framework, coloured against the fastest run per step](docs/figures/steps_heatmap_splat_1m.png)](docs/figures/steps_heatmap_splat_1m.png)

Seconds per step at 1M cells, every input format. Other sizes, peak memory and
the real data are in [results](docs/results_1m.md).

Stack: bixverse 0.11.0 (the R package), bixverse-py 0.7.0, Scanpy 1.13.0, scbix
0.3.1, scrapper 1.8.0, Seurat 6.0.1, CyteArc 1.5.0, brisc 0.3.0, omicverse
2.5.0. One repeat, one seed.

### Speed and memory

Seconds without tSNE and peak GB over the whole run (tSNE included), from h5ad
except BPCells, which only has an mtx row. Best per column in bold.

| framework | 100k, s | 500k, s | 1M, s | 100k, GB | 500k, GB | 1M, GB |
|---|--:|--:|--:|--:|--:|--:|
| bixverse (R) | 6 | 21 | 41 | 1.1 | 4.5 | 8.2 |
| bixverse-py | 5 | 19 | **39** | **1.0** | **4.3** | **7.9** |
| brisc | **4** | **18** | **39** | 1.2 | 5.9 | 16.2 |
| Scanpy + scbix | 39 | 90 | 167 | 2.5 | 12.8 | 23.9 |
| Scanpy | 105 | 214 | 362† | 3.2 | 12.8 | 23.9 |
| Scanpy dask | 390 | 1,449 | 2,703† | 4.9 | 15.0 | 18.5 |
| scrapper | 80 | 428 | OOM at load | 5.7 | 23.9 | - |
| Seurat std | 109 | OOM at pca | OOM at load | 8.9 | - | - |
| Seurat BPCells (mtx) | 218 | 1,146 | 2,337† | 2.4 | 6.0 | 10.9 |
| CyteArc | 162 | 729 | 1,667 | 7.8 | 11.2 | 12.2 |
| omicverse disk | 108 | 643† | 1,326† | 3.6 | 4.7 | 8.9 |

† Finished everything but tSNE: a timeout, or an error for omicverse disk. The
peak covers the run up to there.

omicverse in memory finishes 100k only (100 s, 6.9 GB). The GPU runs (wgpu and
MLX) need Metal, so they run natively and sit in
[their own tables](docs/results_1m.md#native-runs-cpu-against-gpu), against
the same CPU pipeline run natively.

### Quality

Against the simulation's truth, across the sizes each tool finished. A parity
check, not a ranking.

| framework | Harmony purity | ARI | rare F1 |
|---|---|---|---|
| bixverse (R) | 0.969 to 0.971 | 0.87 to 0.98 | 0.26 to 0.35 |
| bixverse-py | 0.969 to 0.971 | 0.79 to 0.98 | 0.25 to 0.35 |
| brisc | 0.974 to 0.975 | 0.87 to 0.98 | 0.28 to 0.34 |
| Scanpy + scbix | 0.953 to 0.956 | 0.96 to 0.97 | 0.15 to 0.24 |
| Scanpy | 0.953 to 0.956 | 0.96 to 0.97 | 0.16 to 0.24 |
| Scanpy dask | 0.952 to 0.955 | 0.95 to 0.96 | 0.15 to 0.16 |
| scrapper | 0.946 to 0.949 | 0.86 to 0.97 | 0.22 |
| Seurat std | 0.971 | 0.81 | 0.27 |
| Seurat BPCells | 0.968 to 0.971 | 0.70 to 0.79 | 0.27 to 0.34 |
| CyteArc | 0.952 to 0.958 | 0.88 to 0.97 | 0.14 to 0.34 |
| omicverse disk | 0.947 to 0.953 | 0.69 to 0.76 | 0.09 to 0.14 |

### What it shows

- **bixverse-py and brisc are in a league of their own.** Level with each other
  from 500k, 9x to 27x faster than in-memory Scanpy. brisc is in memory and
  loads faster; bixverse-py is out of core, wins the kNN (and PCA from 500k),
  and needs a third of Scanpy's memory from 500k and half of brisc's at 1M.
- **R or Python, same thing.** Both bixverse packages wrap the same Rust:
  6, 21 and 41 s in R against 5, 19 and 39 s in Python.
- **scbix takes Scanpy's slow steps out.** Swapping Scanpy's readers, kNN,
  UMAP, DGE and tSNE for scbix's makes the whole run 4x to 6x faster (284 to 65 s
  at 100k, 1,579 to 270 s at 500k, tSNE included) and gets it through 1M, where
  Scanpy times out in tSNE. It also reads the mtx at 500k and 1M, where Scanpy
  OOMs. Same scores as Scanpy, give or take one Leiden cluster.
- **At 1M the in-memory heavyweights run out of road.** scrapper and Seurat
  standard OOM at load (Seurat already in PCA at 500k), omicverse in memory
  in HVG. Scanpy and Scanpy + scbix reach the 24 GB cap with swap.
- **The speed doesn't cut corners.** bixverse-py lands within the spread of
  the other frameworks, or a hair above: Harmony purity 0.97 (others 0.95
  to 0.98), ARI 0.79 to 0.98 (others 0.69 to 0.98), DGE on the shared genes
  level with Scanpy and Seurat. brisc has the cleanest Harmony embedding and
  the highest rare group purity. Every framework runs its own defaults on
  one seed of one simulator, so the scores are a parity check, not a ranking.
- **DGE in seconds, with a test.** 0.3 to 3.6 s for bixverse-py's Wilcoxon,
  against 3 to 18 s for scrapper, 6 to 22 s for CyteArc, 9 to 35 s for
  Scanpy and 62 to 612 s for BPCells. brisc's 0.0 to 0.2 s ranks by detection
  rate with no test and ranks detectable markers much worse (R-precision 0.29
  to 0.34 against 0.63 to 0.94); omicverse's COSG is no test either.
- **CyteArc finishes every size at up to 12 GB, slowly.** 162, 729 and
  1,667 s from h5ad; UMAP is half of its time.
- **Smallest on disk.** bixverse-py's store takes 2.7 GB at 1M, against 8.5 GB
  for CyteArc's (counts cell- and gene-major) and 12.5 GB for BPCells (with
  the gene-major copy its DGE step writes); the gzipped h5ad is 2.6 GB.

## Real data check: PBMC

The Parse 1M PBMC data and random subsamples, same stack, laid out as above. The
mtx and Zarr rows are in [results](docs/results_1m.md#pbmc).

| framework | 100k, s | 500k, s | full, s | 100k, GB | 500k, GB | full, GB |
|---|--:|--:|--:|--:|--:|--:|
| bixverse (R) | 7 | 21 | 40 | **0.9** | 5.1 | 8.3 |
| bixverse-py | 5 | 17 | 34 | **0.9** | 4.9 | 8.1 |
| brisc | **3** | **15** | **31** | 1.3 | 7.5 | 17.8 |
| Scanpy + scbix | 38 | 76 | 147 | 2.2 | 14.2 | 23.9 |
| Scanpy | 104 | 187 | 316 | 3.0 | 12.0 | 23.9 |
| Scanpy dask | 534 | 2,355 | TIMEOUT at dge | 4.9 | 14.9 | - |
| scrapper | 68 | 359 | OOM at load | 4.9 | 21.6 | - |
| Seurat std | 100 | OOM at load | OOM at load | 7.7 | - | - |
| Seurat BPCells (mtx) | 284 | 1,454 | 3,014 | 2.4 | 5.1 | 9.6 |
| CyteArc | 157 | 637 | 1,266 | 10.7 | 11.1 | 11.1 |
| omicverse disk | 85† | 510† | 1,028† | 1.3 | **3.7** | **6.9** |

† Finished everything but tSNE, so the peak leaves tSNE out. omicverse in
memory takes 73 s and 5.5 GB at 100k, 453 s and 23.0 GB at 500k, and dies at
load on the full set.

The real data agree with the simulation. On the full set brisc (31 s) and
bixverse-py from h5ad (34 s) are level, bixverse-py at under half the memory.
Scanpy from h5ad and Scanpy + scbix from h5ad and Zarr get through at the 24 GB
cap with the swap used up, one run each; brisc aside, every other in-memory path
dies at load. The out-of-core survivors take 17 to 50 min:
CyteArc, omicverse disk (to its tSNE error), Scanpy dask from Zarr and Seurat
with BPCells. Against in-memory Scanpy at 500k bixverse-py is 11x faster at 40%
of the memory. Per-step tables, the per-step memory heatmaps, the warm start
and the scaling figures are in [results](docs/results_1m.md).

## Parse 10M PBMC

[![Wall time and peak memory at 10M cells in Docker](docs/figures/parse_10m_overview.png)](docs/figures/parse_10m_overview.png)

The next step up: the [Parse 10M
PBMC](https://www.parsebiosciences.com/datasets/10-million-human-pbmcs-in-a-single-experiment/)
data set, 9.7M cells from 12 donors treated with 90 cytokines, in one gzipped
h5ad (44 GB on disk, about 226 GB of counts in memory). Out-of-core designs
only, plus one brisc attempt, in Docker with 8 cores and a 46 GiB cap (49 GB):
Harmony on the donors, Leiden, DGE for five cytokines against PBS, UMAP. One run
per row. Only bixverse-py was also run under a 24 GiB cap.

| framework | outcome | time | peak, GiB |
|---|---|--:|--:|
| bixverse-py | finished | 14 min | 22.1 |
| bixverse-py, 24 GiB cap | finished | **13 min** | 21.9 |
| CyteArc† | finished | 6.5 h | **20.3** |
| Scanpy dask (Zarr) | OOM in Leiden | after 28 min | 45.9 |
| Seurat BPCells† | OOM in Leiden | after 3.5 h | 45.9 |
| brisc | crashed at load | after 4 min | - |

† 4 h per step, as they don't finish with the 60 min everyone else gets.
Scanpy's Zarr conversion is not timed.

bixverse-py is 27x faster than CyteArc at about the same memory. Against Parse's
cell types the two are level on ARI (0.36 to 0.39 and 0.38), but CyteArc's
clusters are purer (0.86 against 0.74 to 0.79): bixverse-py mixes more naive and
memory T cells. We haven't tested why
([candidates](docs/results_10m.md#why-is-cytearc-cleaner)). Natively on macOS
bixverse-py takes 8.7 min on the CPU, 8.2 on wgpu and 7.5 on MLX, so the GPU
barely pays here either. Per-step tables, memory over the runs, the native runs
and the caveats are in [results_10m](docs/results_10m.md).

## Warning: omicverse tracks you on import

omicverse tracks you on import without asking. The benchmark turns it off
(`OMICVERSE_DISABLE_ANALYTICS=1`, and no network for the container). Details
in [omicverse#1139](https://github.com/omicverse/omicverse/issues/1139).

## Caveats

- The benchmark is written by bixverse's author. The methods list every bias
  found, including the ones that favour bixverse.
- One repeat, one machine (M1 Max under Docker, VM limit ~23.4 GB plus ~4 GB
  swap), one simulation seed. Reruns moved bixverse's load by up to 35 s.
- Splat is the easy case: no gene-gene structure, convex groups, a batch
  effect on every gene. The quality scores rank pipelines on that, not on
  real data.
- Defaults differ between frameworks (scaling before PCA, normalisation,
  graph construction), so cluster counts do not compare.
- Peak memory is cgroup anon plus shared memory, without the page cache,
  which favours the out-of-core rows. The native GPU rows report the macOS
  peak footprint without a cap, so they get their own tables.
- Docker on macOS runs in a VM: bixverse-py runs 1.06x to 1.22x faster
  natively without tSNE up to 1M cells, and 1.7x at 10M, most of it in the load.
  The other frameworks likely pay a similar tax; only bixverse was run both ways.
- scbix is written by bixverse's author too.
- Defaults that favour bixverse: its UMAP optimiser (also under scbix) is
  multi-threaded where Seurat's, scrapper's and CyteArc's run on one thread.
  Scanpy's is multi-threaded too. UMAP settings (epochs, optimiser, graph weights) are each
  framework's own.
- omicverse's Harmony is single-threaded NumPy on the CPU; its CUDA and MLX
  paths can't run in Docker. That works against omicverse.
- Seurat with BPCells transposes its data to gene-major order inside the DGE
  step, as BPCells advises for `FindAllMarkers`; the time and the extra disk
  count against it.
- Two DGE steps are not tests: brisc ranks by detection rate, omicverse by
  COSG score.
- Harness workarounds: Scanpy dask computes its QC sums by hand, because
  `calculate_qc_metrics` blows up under Dask, and needs an h5ad; the MTX
  conversion is not timed. brisc finds MT genes by var name, so on PBMC the
  harness swaps the gene symbols in for its QC.
- scrapper reaches 500k by swapping at the 24 GB cap, except from h5ad on PBMC
  (21.6 GB, no swap).
- Every mtx reader has to inflate one gzip stream, and gzip doesn't split, so
  that part of the load runs on one thread whatever the parser does after.
- The splat h5ads come straight from splatter-sc. They match anndata's layout
  except the `X` chunk length, which splatter-sc sizes from its nonzero
  estimate: within 3% of what h5py would pick.

Details in [methods](docs/methods.md).

Think a framework is run the wrong way here, or along a slower path than it
should be? Please [open an issue](https://github.com/bixverse/single-cell-benchmark/issues)
with the call you'd use instead. The pipelines are in `pipelines/`.

## Docs

- [Results up to 1M](docs/results_1m.md): per-step tables, memory heatmaps
  and quality scores for every size, the
  native GPU runs, and what they show.
- [Results at 10M](docs/results_10m.md): the Parse 10M PBMC runs in
  Docker, and natively on the CPU and GPU.
- [To do](docs/todo.md): the native R runs and what's open at 10M.
- [Methods](docs/methods.md): setup, versions, the simulation, workflow
  parameters, how the scores work, full caveats, how to run it.

## Running it

```bash
# simulation (splatter-sc 0.1.1): writes DGE.mtx.gz and a gzipped DGE.h5ad
python3 scripts/sim_params.py sim/splat_fit.json 100000 data/splat_100k > sim/splat_100k.json
splatter-sc sim/splat_100k.json
# PBMC
uv run scripts/subsample.py ~/Desktop/parse_pbmc_1m data/parse_100k 100000
uv run scripts/to_h5ad.py data/parse_100k

docker build -f docker/r.Dockerfile -t scbench-r .
docker build -f docker/bixverse-r.Dockerfile -t scbench-bixverse-r .
docker build -f docker/py.Dockerfile -t scbench-py .
scripts/run.sh <tool> splat_100k       # bixverse | bixverse_py | scanpy | scanpy_scbix | scrapper | seurat_standard | seurat_bpcells | cytearc | brisc | omicverse
uv run scripts/tables.py results
uv run scripts/score.py results/splat_100k data/splat_100k
```

Options and the native GPU runs: [methods](docs/methods.md#running-it).

---

<p align="center">
  <a href="https://github.com/bixverse">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/bixverse/.github/main/profile/assets/bixverse-dark.png">
      <img alt="Part of bixverse" src="https://raw.githubusercontent.com/bixverse/.github/main/profile/assets/bixverse-light.png" width="240">
    </picture>
  </a>
</p>
