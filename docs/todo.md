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

The Docker and native runs are in [Results at 10M](results_10m.md).

- Save the Harmony embedding and score the donor mixing.
- Find out why bixverse-py mixes more naive and memory T cells than CyteArc.
- Rerun MLX: one run put most MAIT cells in a CD4 memory cluster.
- bixverse (R) once it is refreshed.
