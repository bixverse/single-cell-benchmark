# bixverse Python bindings over the same bixverse-rs crates as the R package.
# bixverse from the PyPI wheel; manifolds-rs from source, because its
# manylinux2014 aarch64 wheel fails to import (undefined symbol vaddvq_f32):
#   git -C <manifolds-rs> archive --format=tar.gz --prefix=manifolds-rs/ -o $PWD/vendor/manifolds-rs.tar.gz py-v0.8.0
#   docker build -f docker/bixverse-py.Dockerfile -t scbench-bixverse-py .
FROM python:3.12-slim

RUN apt-get update && apt-get install -y --no-install-recommends time procps build-essential curl \
    && rm -rf /var/lib/apt/lists/*
COPY --from=ghcr.io/astral-sh/uv:latest /uv /usr/local/bin/uv
ENV RUSTUP_HOME=/opt/rustup CARGO_HOME=/opt/cargo PATH=/opt/cargo/bin:$PATH
RUN curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal

COPY vendor/manifolds-rs.tar.gz /tmp/
RUN cd /tmp && tar xzf manifolds-rs.tar.gz \
    && uv pip install --system /tmp/manifolds-rs/python "bixverse[embed]==0.5.1" \
    && python -c 'import manifolds_rs, bixverse; from importlib.metadata import version as v; assert v("bixverse") == "0.5.1" and v("manifolds-rs") == "0.8.0"' \
    && rm -rf /tmp/manifolds-rs* /opt/cargo/registry

COPY docker/monitor.sh docker/entrypoint.sh /bench/
ENTRYPOINT ["/bench/entrypoint.sh"]
