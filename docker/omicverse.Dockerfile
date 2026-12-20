# anndataoom (a hard dependency, the engine of storage="disk") has no aarch64
# Linux wheel, and its 0.1.9 sdist misses the vendored workspace manifest, so it
# builds from the v0.1.9 tag. Its vendored HDF5 needs cmake.
FROM python:3.12-slim AS build
RUN apt-get update && apt-get install -y --no-install-recommends build-essential cmake curl pkg-config \
    && rm -rf /var/lib/apt/lists/*
COPY --from=ghcr.io/astral-sh/uv:latest /uv /usr/local/bin/uv
RUN curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal
RUN PATH=/root/.cargo/bin:$PATH uv pip install --system --no-deps --target /wheel \
    "anndataoom @ https://github.com/omicverse/anndata-oom/archive/04eeeb14fda85309df80ce3b176d5b6bca2637f1.tar.gz"

FROM python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends time procps build-essential \
    && rm -rf /var/lib/apt/lists/*
COPY --from=ghcr.io/astral-sh/uv:latest /uv /usr/local/bin/uv
COPY --from=build /wheel /usr/local/lib/python3.12/site-packages
# omicverse's Harmony imports torch, which it does not declare
RUN uv pip install --system torch --index-url https://download.pytorch.org/whl/cpu \
    && uv pip install --system omicverse==2.5.0 anndataoom==0.1.9 anndataoom-fast==0.1.6
# importing omicverse otherwise sends the host's IP, location and a host hash out
ENV OMICVERSE_DISABLE_ANALYTICS=1

COPY docker/monitor.sh docker/entrypoint.sh /bench/
ENTRYPOINT ["/bench/entrypoint.sh"]
