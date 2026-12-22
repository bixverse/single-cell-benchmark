# To do

## R bixverse refresh

The R bixverse rows predate the current R packages and are shown as an old
stack until rerun. Every other row is current.

- R bixverse in Docker (`bixverse` mtx and h5ad, `bixverse_warm`): last run
  2026-11-12 (bixverse 0.9.0, manifoldsR 0.6.0), all six data sets. The warm
  start figure uses these rows.
- R bixverse native, wgpu and MLX (`bixverse_native`, `bixverse_gpu`,
  `bixverse_mlx`): last run 2026-10-28 (bixverse 0.8.4, bixverse.gpu 0.6.2),
  all six data sets. The native figures already show the bixverse-py rows.
- Then: rescore the simulation (`score.py`), `tables.py`, `plots.R`, and the
  R rows and "old stack" notes in the README, results and methods.

## 10M

[Results at 10M](results_10m.md) has one test run (bixverse-py natively on
MLX). Still to run, per the plan there: bixverse (R and Python, Docker),
Scanpy dask, CyteArc, Seurat + BPCells and brisc on `parse_10m`, then bixverse
natively on the CPU against wgpu and MLX. `bench_10m` is not run.
