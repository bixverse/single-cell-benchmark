# To do

## R bixverse refresh

The R bixverse rows are out of the results until the R packages are
refreshed. Their last runs (Docker 2026-11-12 on bixverse 0.9.0; native CPU,
wgpu and MLX 2026-10-28 on bixverse 0.8.4 and bixverse.gpu 0.6.2) are in the
git history.

- Rerun `bixverse` (mtx, h5ad) and its warm start in Docker on all six data
  sets, and `scripts/run_native.sh` with the R backend on the simulation.
- Add their columns back to `COLUMNS`, `NATIVE` and `WARM` in
  `scripts/tables.py` and to the column order in `scripts/plots.R`.
- Rescore the simulation (`score.py`), regenerate the figures, and add the
  rows to the README, results and methods.

## 10M

Plan, settings and earlier attempts in [Results at 10M](results_10m.md).

- Run `results/queue_10m.sh`: brisc, bixverse-py, Scanpy dask from Zarr,
  CyteArc, Seurat + BPCells.
- Then bixverse-py natively on the CPU against wgpu and MLX, without the markers
  on `cell_type`, which the pipeline no longer runs.
- Add `parse_10m` to `scripts/tables.py`, and write the scores (ARI against
  `cell_type`, donor mixing).
- bixverse (R) once it is refreshed.
