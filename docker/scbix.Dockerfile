# The scanpy image (py.Dockerfile) plus scbix for kNN, UMAP and DGE.
#   docker build -f docker/scbix.Dockerfile -t scbench-scbix .
FROM python:3.13-slim

RUN apt-get update && apt-get install -y --no-install-recommends time procps build-essential libfftw3-dev curl git \
    && rm -rf /var/lib/apt/lists/*
COPY --from=ghcr.io/astral-sh/uv:latest /uv /usr/local/bin/uv
ENV RUSTUP_HOME=/opt/rustup CARGO_HOME=/opt/cargo PATH=/opt/cargo/bin:$PATH
RUN curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal

# manifolds-rs (py-v0.10.0) and ann-search (py-v0.8.1) from source: their
# aarch64 wheels leave NEON intrinsics (vaddvq_f32, ...) undefined and fail on import
RUN uv pip install --system "scanpy[scanpy2,leiden]==1.13.0" umap-learn==0.6.0 openTSNE "dask[array]" distributed \
        "scbix[knn,manifolds]==0.3.0" \
        "manifolds-rs[anndata] @ git+https://github.com/bixverse/manifolds-rs@57b6ec6b442dd71a7f855054a71dd71fbe0fbed1#subdirectory=python" \
        "ann-search @ git+https://github.com/bixverse/ann-search-rs@1ef899b77894d460a71c26fac7ee64e65c7f0de7#subdirectory=python" \
    && python -c 'from importlib.metadata import version as v; import scbix, ann_search, manifolds_rs; assert v("scbix") == "0.3.0" and v("manifolds-rs") == "0.10.0" and v("ann-search") == "0.8.1"' \
    && rm -rf /opt/cargo/registry /opt/cargo/git /root/.cache

COPY docker/monitor.sh docker/entrypoint.sh /bench/
ENTRYPOINT ["/bench/entrypoint.sh"]
