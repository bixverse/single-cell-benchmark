# /// script
# requires-python = ">=3.12"
# dependencies = ["anndata==0.13.4", "zarr==3.4.2", "pandas<3", "h5py"]
# ///
"""Convert a dir's DGE.h5ad to DGE.zarr, the store sc.write(ext="zarr") gives.

anndata 0.13 defaults: Zarr v3, auto shards, zstd level 0, consolidated
metadata. Pinned to the versions in the Scanpy image.
"""

import sys
from pathlib import Path

import anndata as ad

d = Path(sys.argv[1]).expanduser()
adata = ad.read_h5ad(d / "DGE.h5ad")
adata.write_zarr(d / "DGE.zarr")
print(adata)
