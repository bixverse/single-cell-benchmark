#   docker build -f docker/bixverse-py.Dockerfile -t scbench-bixverse-py .
FROM python:3.12-slim

RUN apt-get update && apt-get install -y --no-install-recommends time procps build-essential curl git \
    && rm -rf /var/lib/apt/lists/*
COPY --from=ghcr.io/astral-sh/uv:latest /uv /usr/local/bin/uv
ENV RUSTUP_HOME=/opt/rustup CARGO_HOME=/opt/cargo PATH=/opt/cargo/bin:$PATH
RUN curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal

# the manifolds-rs 0.10.0 aarch64 wheel leaves NEON intrinsics (vaddvq_f32, ...)
# undefined and fails on import, so it builds from py-v0.10.0
RUN uv pip install --system "bixverse[embed]==0.6.1" \
        "manifolds-rs @ git+https://github.com/bixverse/manifolds-rs@57b6ec6b442dd71a7f855054a71dd71fbe0fbed1#subdirectory=python" \
    && python -c 'from importlib.metadata import version as v; import bixverse, manifolds_rs; assert v("bixverse") == "0.6.1" and v("manifolds-rs") == "0.10.0"' \
    && rm -rf /opt/cargo/registry /opt/cargo/git /root/.cache

COPY docker/monitor.sh docker/entrypoint.sh /bench/
ENTRYPOINT ["/bench/entrypoint.sh"]
