# To do

## R bixverse

- Native runs (CPU, wgpu, MLX) on the simulation: check
  `pipelines/bixverse_gpu.R` against the current bixverse.gpu, run
  `scripts/run_native.sh` with the R backend and add the rows to `NATIVE` in
  `scripts/tables.py`.

## 10M

The Docker and native runs are in [Results at 10M](results_10m.md).

- Save the Harmony embedding and score the donor mixing.
- Find out why bixverse-py mixes more naive and memory T cells than CyteArc.
- bixverse (R): `pipelines/bixverse.R` has no 10M path yet (donor batches,
  cytokines against PBS).
