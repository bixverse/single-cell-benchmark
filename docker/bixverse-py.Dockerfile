# bixverse Python bindings over the same bixverse-rs crates as the R package,
# from the PyPI wheels.
#   docker build -f docker/bixverse-py.Dockerfile -t scbench-bixverse-py .
FROM python:3.12-slim

RUN apt-get update && apt-get install -y --no-install-recommends time procps \
    && rm -rf /var/lib/apt/lists/*
COPY --from=ghcr.io/astral-sh/uv:latest /uv /usr/local/bin/uv
RUN uv pip install --system "bixverse[embed]==0.5.1" "manifolds-rs==0.8.0"

COPY docker/monitor.sh docker/entrypoint.sh /bench/
ENTRYPOINT ["/bench/entrypoint.sh"]
