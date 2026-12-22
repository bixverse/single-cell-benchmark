# single-cell-benchmark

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

The benchmarks ran within Docker on a MacBook M1 Max. Next up: the Parse 10M
PBMC data set, see [below](#work-in-progress-parse-10m-pbmc).

## Headline

Seconds without tSNE and peak memory (whole run, tSNE included) from h5ad, or
where the run died, plus quality against the truth across the sizes each tool
finished. Stack: bixverse-py 0.6.1, Scanpy 1.13.0, scbix 0.3.0, scrapper
1.8.0, Seurat 6.0.1, CyteArc 1.5.0, brisc 0.3.0, omicverse 2.5.0. The
bixverse R row is an older stack (bixverse 0.9.0, 2026-11-12) until the R
refresh. One repeat, one seed.

| framework | 100k | 500k | 1M | Harmony purity | ARI | rare F1 |
|---|---|---|---|---|---|---|
| bixverse-py | 5 s, 1.0 GB | 19 s, 4.3 GB | 39 s, 7.9 GB | 0.969 to 0.971 | 0.87 to 0.98 | 0.25 to 0.35 |
| brisc | 4 s, 1.2 GB | 18 s, 5.9 GB | 39 s, 16.2 GB | 0.974 to 0.975 | 0.87 to 0.98 | 0.28 to 0.34 |
| bixverse (R, old stack) | 11 s, 1.2 GB | 50 s, 4.3 GB | 109 s, 8.1 GB | 0.969 to 0.970 | 0.86 to 0.98 | 0.26 to 0.35 |
| Scanpy + scbix | 41 s, 2.5 GB | 97 s, 12.8 GB | 182 s, 23.9 GB | 0.953 to 0.956 | 0.96 | 0.15 to 0.16 |
| Scanpy | 105 s, 3.2 GB | 214 s, 12.8 GB | 362 s, 23.9 GB, TIMEOUT in tSNE | 0.953 to 0.956 | 0.96 to 0.97 | 0.16 to 0.24 |
| Scanpy dask | 390 s, 4.9 GB | 1449 s, 15.0 GB | 2703 s, 18.5 GB, TIMEOUT in tSNE | 0.952 to 0.955 | 0.95 to 0.96 | 0.15 to 0.16 |
| scrapper | 80 s, 5.7 GB | 428 s, 23.9 GB | OOM at load | 0.946 to 0.949 | 0.86 to 0.97 | 0.22 |
| Seurat std | 109 s, 8.9 GB | OOM at pca | OOM at load | 0.971 | 0.81 | 0.27 |
| Seurat BPCells | 218 s, 2.4 GB | 1146 s, 6.0 GB | 2337 s, 10.9 GB, TIMEOUT in tSNE | 0.968 to 0.971 | 0.70 to 0.79 | 0.27 to 0.34 |
| CyteArc | 162 s, 7.8 GB | 729 s, 11.2 GB | 1667 s, 12.2 GB | 0.952 to 0.958 | 0.88 to 0.97 | 0.14 to 0.34 |
| omicverse disk | 108 s, 3.6 GB | 643 s, 4.7 GB | 1326 s, 8.9 GB | 0.947 to 0.953 | 0.69 to 0.76 | 0.09 to 0.14 |

omicverse in memory finishes 100k only (100 s, 6.9 GB). The GPU runs (wgpu and
MLX) need Metal, so they run natively and sit in
[their own tables](docs/results_1m.md#native-runs-cpu-against-gpu), against
the same CPU pipeline run natively.

- **bixverse-py and brisc are in a league of their own.** Level with each
  other, 9x to 21x faster than in-memory Scanpy at a third of its memory from
  500k. brisc is in memory and loads faster; bixverse-py is out of core, wins
  PCA and the kNN, and peaks at half brisc's memory at 1M.
- **scbix takes Scanpy's slow steps out.** Swapping Scanpy's kNN, UMAP, DGE
  and tSNE for scbix's makes the whole run 3x to 4x faster (284 to 88 s at
  100k, 1,579 to 425 s at 500k, tSNE included) and gets it through 1M, where
  Scanpy times out in tSNE. Same scores as Scanpy.
- **At 1M the in-memory heavyweights run out of road.** scrapper and Seurat
  standard OOM at load (Seurat already in PCA at 500k), omicverse in memory
  in HVG. Scanpy and Scanpy + scbix reach the 24 GB cap with swap.
- **The speed doesn't cut corners.** bixverse-py lands within the spread of
  the established frameworks on every score: Harmony purity 0.97 (others 0.95
  to 0.98), ARI 0.87 to 0.98 (others 0.69 to 0.98), DGE on the shared genes
  level with Scanpy and Seurat. brisc has the cleanest Harmony embedding and
  keeps the most of the rare group. Every framework runs its own defaults on
  one seed of one simulator, so the scores are a parity check, not a ranking.
- **DGE in seconds, with a test.** 0.3 to 4.1 s for bixverse-py's Wilcoxon,
  against 3 to 18 s for scrapper, 6 to 22 s for CyteArc, 9 to 35 s for
  Scanpy and 62 to 612 s for BPCells. brisc's 0.0 to 0.2 s ranks by detection
  rate with no test and ranks detectable markers much worse (R-precision 0.29
  to 0.34 against 0.63 to 0.94); omicverse's COSG is no test either.
- **CyteArc finishes every size at up to 12 GB, slowly.** 162, 729 and
  1,667 s from h5ad; UMAP is half of its time.
- **Smallest on disk.** bixverse's store takes 2.7 GB at 1M, against 8.5 GB
  for CyteArc's (counts cell- and gene-major) and 12.5 GB for BPCells (with
  the gene-major copy its DGE step writes); the gzipped h5ad is 2.8 GB.

## Real data check: PBMC

Seconds without tSNE and peak memory on the Parse 1M PBMC data and random
subsamples, or where the run died. Same stack.

| framework | 100k | 500k | full |
|---|---|---|---|
| bixverse-py mtx | 6 s, 0.9 GB | 27 s, 4.8 GB | 52 s, 8.1 GB |
| bixverse-py h5ad | 5 s, 0.9 GB | 17 s, 4.9 GB | 34 s, 8.2 GB |
| brisc h5ad | 3 s, 1.3 GB | 15 s, 7.5 GB | 31 s, 17.8 GB |
| bixverse mtx (R, old stack) | 14 s, 1.3 GB | 60 s, 5.1 GB | 123 s, 8.4 GB |
| bixverse h5ad (R, old stack) | 11 s, 0.9 GB | 46 s, 5.3 GB | 90 s, 8.5 GB |
| Scanpy + scbix h5ad | 39 s, 2.6 GB | 87 s, 13.0 GB | OOM at load |
| Scanpy mtx | 120 s, 4.6 GB | OOM at load | OOM at load |
| Scanpy h5ad | 104 s, 3.0 GB | 187 s, 12.0 GB | 316 s, 23.9 GB |
| Scanpy zarr | 101 s, 3.1 GB | 179 s, 12.5 GB | OOM at load |
| Scanpy dask | 534 s, 4.9 GB | 2355 s, 14.9 GB | TIMEOUT at dge |
| Scanpy dask zarr | 239 s, 4.4 GB | 733 s, 14.7 GB | 1473 s, 20.5 GB |
| scrapper mtx | 99 s, 5.5 GB | 523 s, 23.9 GB | OOM at load |
| scrapper h5ad | 68 s, 4.9 GB | 359 s, 21.6 GB | OOM at load |
| Seurat std mtx | 129 s, 8.8 GB | OOM at load | OOM at load |
| Seurat std h5ad | 100 s, 7.7 GB | OOM at load | OOM at load |
| Seurat BPCells | 284 s, 2.4 GB | 1454 s, 5.1 GB | 3014 s, 9.6 GB |
| CyteArc mtx | 197 s, 8.2 GB | 826 s, 8.9 GB | 1656 s, 8.7 GB |
| CyteArc h5ad | 157 s, 10.7 GB | 637 s, 11.1 GB | 1266 s, 11.1 GB |
| omicverse h5ad | 73 s, 5.5 GB | 453 s, 23.0 GB | OOM at load |
| omicverse disk | 85 s, 1.3 GB | 510 s, 3.7 GB | 1028 s, 6.9 GB |

The real data agree with the simulation. On the full set brisc (31 s) and
bixverse-py from h5ad (34 s) are level, bixverse-py at under half the memory.
Scanpy from h5ad gets through at the 24 GB cap; the other in-memory paths die
at load. The out-of-core survivors take 17 to 50 min: CyteArc, omicverse disk
(to its tSNE error), Scanpy dask from Zarr and Seurat with BPCells. Against
in-memory Scanpy at 500k bixverse-py is 11x faster at 40% of the memory.
Per-step tables, the per-step memory heatmaps, the warm start and the scaling
figures are in [results](docs/results_1m.md).

## Work in progress: Parse 10M PBMC

The next step up: the [Parse 10M PBMC](https://www.parsebiosciences.com/datasets/10-million-human-pbmcs-in-a-single-experiment/)
data set, 9.7M cells from 12 donors treated with 90 cytokines, in one gzipped
h5ad (44 GB on disk, about 226 GB of counts in memory). Out-of-core designs
only, plus one brisc attempt, at a 48 GB cap and 5 h per run: Harmony on the
donors, Leiden scored against Parse's cell types, DGE for a handful of
cytokines against PBS, UMAP last. Then bixverse on the CPU against wgpu and
MLX. Plan and status in [results_10m](docs/results_10m.md).

## Warning: omicverse tracks you on import

omicverse sends usage tracking on every `import omicverse`. There's no opt-in
and no notice, and we found no mention of it in its README or docs. In 2.5.0
(`omicverse/_settings.py` and `omicverse/utils/_analytics_sender.py`), the
import starts a background thread that

- asks `ip-api.com` where you are, over plain HTTP;
- sends your public IP, city, postcode, coordinates, internet provider and
  organisation, OS and Python version, plus a hash of your hostname, OS and
  architecture, to `omicverse.org/analytics`. A comment in the code says that
  domain proxies to a collector on `omicos.cn`;
- swallows every error, so you never see any of it.

We saw no expression data, file names or function calls in the payload. This
comes from reading the source, not from capturing traffic.

Tracking people without asking is bad faith. If you use omicverse, opt out
before the import:

```bash
export OMICVERSE_DISABLE_ANALYTICS=1
```

That only works from 2.5.0: earlier releases don't know the variable. We've
reported it in
[omicverse#1139](https://github.com/omicverse/omicverse/issues/1139).

`docker/omicverse.Dockerfile` sets it, so the benchmark runs don't send
anything.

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
- Docker on macOS runs in a VM: bixverse-py runs 1.08x to 1.16x faster
  natively without tSNE. The other frameworks likely pay a similar tax; only
  bixverse was run both ways.
- The R rows (bixverse, its native GPU rows) are an older stack until the R
  refresh; scbix is written by bixverse's author too.
- Defaults that favour bixverse: its UMAP optimiser (also under scbix) is
  multi-threaded where Scanpy's, Seurat's, scrapper's and CyteArc's run on
  one thread. UMAP settings (epochs, optimiser, graph weights) are each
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
- scrapper reaches 500k only by swapping at the 24 GB cap.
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
- [Results at 10M](docs/results_10m.md): the Parse 10M PBMC run, in progress.
- [To do](docs/todo.md): the R refresh and the 10M runs.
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
