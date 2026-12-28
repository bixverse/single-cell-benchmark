# The scanpy image (py.Dockerfile) plus scbix for the load, kNN, UMAP, DGE and tSNE.
#   docker build -f docker/scbix.Dockerfile -t scbench-scbix .
FROM python:3.13-slim

RUN apt-get update && apt-get install -y --no-install-recommends time procps build-essential libfftw3-dev \
    && rm -rf /var/lib/apt/lists/*
COPY --from=ghcr.io/astral-sh/uv:latest /uv /usr/local/bin/uv
RUN uv pip install --system "scanpy[scanpy2,leiden]==1.13.0" umap-learn==0.6.0 openTSNE "dask[array]" distributed \
        "scbix[knn,manifolds]==0.3.1" manifolds-rs==0.11.0 ann-search==0.8.2 \
    && python -c 'import scbix, ann_search, manifolds_rs'

COPY docker/monitor.sh docker/entrypoint.sh /bench/
ENTRYPOINT ["/bench/entrypoint.sh"]
