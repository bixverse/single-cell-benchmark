FROM python:3.13-slim

RUN apt-get update && apt-get install -y --no-install-recommends time procps build-essential libfftw3-dev \
    && rm -rf /var/lib/apt/lists/*
COPY --from=ghcr.io/astral-sh/uv:latest /uv /usr/local/bin/uv
# scanpy2 extra: illico wilcoxon, scikit-misc for seurat_v3 HVG; Harmony is native (numba)
RUN uv pip install --system "scanpy[scanpy2,leiden]==1.13.0" umap-learn==0.6.0 openTSNE "dask[array]" distributed

COPY docker/monitor.sh docker/entrypoint.sh /bench/
ENTRYPOINT ["/bench/entrypoint.sh"]
