# /// script
# requires-python = ">=3.12"
# dependencies = ["anndata==0.13.4", "zarr==3.4.2", "pandas<3", "h5py"]
# ///
"""Side files and DGE.zarr for the Parse 10M h5ad, which is larger than RAM.

Usage: prep_10m.py <data_dir>, holding the Parse file as DGE.h5ad. Writes
all_genes.csv and cell_metadata.csv for the R pipelines, and DGE.zarr in the
layout of to_zarr.py, with X copied shard by shard.
"""

import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import zarr
from zarr.codecs import ZstdCodec

CHUNK, PER_SHARD = 259592, 963  # what anndata 0.13 picked for splat_1m


def copy(args):
    src, dst, key = args
    with h5py.File(src) as f:
        a = f["X"][key]
        n = a.shape[0]
        shard = CHUNK * min(PER_SHARD, -(-n // CHUNK))
        z = zarr.open_group(dst, mode="r+")["X"].create_array(
            key, shape=(n,), dtype=a.dtype, chunks=(CHUNK,), shards=(shard,), compressors=ZstdCodec(level=0)
        )
        for s in range(0, n, shard):
            z[s : s + shard] = a[s : s + shard]
    return key


if __name__ == "__main__":
    d = Path(sys.argv[1]).expanduser()
    src, dst = d / "DGE.h5ad", d / "DGE.zarr"
    t = time.time()
    with h5py.File(src) as f:
        obs, var = ad.io.read_elem(f["obs"]), ad.io.read_elem(f["var"])
        g = zarr.open_group(dst, mode="w-")
        g.attrs.update({"encoding-type": "anndata", "encoding-version": "0.1.0"})
        x = g.create_group("X")
        x.attrs.update(
            {
                "encoding-type": "csr_matrix",
                "encoding-version": "0.1.0",
                "shape": [int(v) for v in f["X"].attrs["shape"]],
            }
        )
        ad.io.write_elem(g, "obs", obs)
        ad.io.write_elem(g, "var", var)
    pd.DataFrame(
        {"bc_wells": obs.index, "donor": obs["donor"].values, "cell_type": obs["cell_type"].values}
    ).to_csv(d / "cell_metadata.csv", index=False)
    pd.DataFrame({"gene_id": var.index, "gene_name": var.index}).to_csv(d / "all_genes.csv", index=False)

    with ProcessPoolExecutor(3) as ex:
        for k in ex.map(copy, [(src, dst, k) for k in ("data", "indices", "indptr")]):
            print(k, round(time.time() - t), "s", flush=True)
    zarr.consolidate_metadata(dst)

    # spot check: the whole indptr, both ends and 40 random blocks of the rest
    rng = np.random.default_rng(0)
    with h5py.File(src) as f:
        g = zarr.open_group(dst, mode="r")
        assert np.array_equal(f["X/indptr"][:], g["X/indptr"][:])
        n = f["X/data"].shape[0]
        for s in [0, max(0, n - 10**6), *rng.integers(0, n, 40)]:
            for k in ("data", "indices"):
                assert np.array_equal(f["X"][k][s : s + 10**6], g["X"][k][s : s + 10**6]), (k, s)
    print("verified", round(time.time() - t), "s")
