# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1.30"]
# ///
"""Score the Parse 10M clusterings against Parse's cell_type annotation.

Usage: score_10m.py <results/parse_10m> <data/parse_10m>

Same ARI, NMI and F1 as score.py, from contingency tables. The labels are an
annotation, not a truth. Writes quality.csv and ari_between_runs.csv (ARI between
the runs) and prints both as markdown.
"""

import sys
from itertools import combinations
from math import log
from pathlib import Path

import polars as pl

results, data = Path(sys.argv[1]), Path(sys.argv[2])
RUNS = {
    "bixverse-py (Docker)": "bixverse_py_h5ad",
    "bixverse-py (Docker, 24 GiB)": "bixverse_py_h5ad_24g",
    "bixverse-py (Docker, 24 GiB, rerun)": "bixverse_py_h5ad_24g_rerun",
    "bixverse-py (native CPU)": "bixverse_py_native",
    "bixverse-py (native wgpu)": "bixverse_py_gpu",
    "bixverse-py (native MLX)": "bixverse_py_mlx",
    "CyteArc (Docker)": "cytearc_h5ad_4h",
}


def table(df: pl.DataFrame, a: str, b: str) -> pl.DataFrame:
    n = df.group_by(a, b).len("n")
    return n.with_columns(pl.col("n").sum().over(a).alias("na"), pl.col("n").sum().over(b).alias("nb"))


def ari(t: pl.DataFrame, a: str, b: str) -> float:
    def pairs(s: pl.Series) -> int:
        return sum(n * (n - 1) // 2 for n in s.to_list())

    rows, cols = pairs(t.unique(a)["na"]), pairs(t.unique(b)["nb"])
    total = int(t["n"].sum())
    expected = rows * cols / (total * (total - 1) // 2)
    return (pairs(t["n"]) - expected) / ((rows + cols) / 2 - expected)


def nmi(t: pl.DataFrame, a: str, b: str) -> float:
    total = int(t["n"].sum())
    mi = sum(n / total * log(n * total / (na * nb)) for n, na, nb in t.select("n", "na", "nb").iter_rows())

    def entropy(s: pl.Series) -> float:
        return -sum(n / total * log(n / total) for n in s.to_list())

    return mi / ((entropy(t.unique(a)["na"]) + entropy(t.unique(b)["nb"])) / 2)


meta = pl.read_csv(data / "cell_metadata.csv", columns=["bc_wells", "donor", "cell_type"])
rows, per_type, labels = [], [], None
for name, d in RUNS.items():
    for step, file in [("Leiden", "clusters.csv"), ("cluster_fast", "clusters_fast.csv")]:
        if not (results / d / file).exists():
            continue
        cl = pl.read_csv(results / d / file)
        cl = cl.rename({cl.columns[0]: "bc_wells", cl.columns[1]: "cluster"})
        df = cl.join(meta, on="bc_wells")
        assert df.height == cl.height and df["cell_type"].null_count() == 0
        t = table(df, "cell_type", "cluster")
        f1 = (
            t.with_columns(f1=2 * pl.col("n") / (pl.col("na") + pl.col("nb")))
            .group_by("cell_type")
            .agg(pl.col("f1").max(), pl.col("na").first().alias("cells"))
        )
        rows.append({
            "run": name, "step": step, "cells": df.height, "n_clusters": df["cluster"].n_unique(),
            "ari": ari(t, "cell_type", "cluster"), "nmi": nmi(t, "cell_type", "cluster"),
            # share of cells whose type is the most common one in their cluster
            "purity": t.group_by("cluster").agg(pl.col("n").max())["n"].sum() / df.height,
            "f1_mean": f1["f1"].mean(), "f1_min": f1["f1"].min(),
            "ari_donor": ari(table(df, "donor", "cluster"), "donor", "cluster"),
        })
        if step == "Leiden":
            per_type.append(f1.select("cell_type", "cells", pl.col("f1").alias(name)))
            cl = cl.rename({"cluster": name})
            labels = cl if labels is None else labels.join(cl, on="bc_wells")

quality = pl.DataFrame(rows).with_columns(pl.selectors.float().round(3))
quality.write_csv(results / "quality.csv")
names = [r["run"] for r in rows if r["step"] == "Leiden"]
between = pl.DataFrame([
    {"run_a": a, "run_b": b, "ari": round(ari(table(labels, a, b), a, b), 3)} for a, b in combinations(names, 2)
])
between.write_csv(results / "ari_between_runs.csv")
types = per_type[0]
for p in per_type[1:]:
    types = types.join(p.drop("cells"), on="cell_type")
types = types.sort("cells", descending=True).with_columns(pl.selectors.float().round(2))
with pl.Config(tbl_formatting="MARKDOWN", tbl_hide_column_data_types=True, tbl_hide_dataframe_shape=True,
               tbl_cols=-1, tbl_rows=-1, tbl_width_chars=1000, fmt_str_lengths=60):
    print(quality, between, types, sep="\n\n")
