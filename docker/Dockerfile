# ── Stage 1: Build ────────────────────────────────────────────────────────────
FROM ubuntu:22.04 AS builder

ARG HTSLIB_VERSION=1.21
ARG DEBIAN_FRONTEND=noninteractive

RUN apt-get -o Acquire::Check-Valid-Until=false update && apt-get install -y \
    curl \
    build-essential \
    pkg-config \
    clang \
    libclang-dev \
    libbz2-dev \
    liblzma-dev \
    libcurl4-openssl-dev \
    zlib1g-dev \
    libssl-dev \
    libdeflate-dev \
    && rm -rf /var/lib/apt/lists/*

# Build htslib from source at a pinned version
RUN curl -fsSL \
    https://github.com/samtools/htslib/releases/download/${HTSLIB_VERSION}/htslib-${HTSLIB_VERSION}.tar.bz2 \
    | tar -xj \
    && cd htslib-${HTSLIB_VERSION} \
    && ./configure --prefix=/usr/local \
    && make -j"$(nproc)" \
    && make install \
    && cd .. \
    && rm -rf htslib-${HTSLIB_VERSION}

# Install Rust toolchain: rust-toolchain.toml's version (copied below, so cargo also reads it), not whatever
# stable is on the day the image builds.
RUN curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs \
    | sh -s -- -y --default-toolchain 1.99.0 --profile minimal
ENV PATH="/root/.cargo/bin:${PATH}"

# Build the kintsugi binary
WORKDIR /build
# The build context carries no .git, so the commit the report and provenance name is passed in:
#   docker build --build-arg KINTSUGI_GIT_COMMIT=$(git rev-parse HEAD) \
#     --build-arg KINTSUGI_GIT_DIRTY=$(test -z "$(git status --porcelain --untracked-files=no)" && echo no || echo yes) ...
# Without them the binary reports the commit as `unknown`.
ARG KINTSUGI_GIT_COMMIT=
ARG KINTSUGI_GIT_DIRTY=
COPY Cargo.toml Cargo.lock build.rs rust-toolchain.toml ./
COPY src/ src/
# Files the binary compiles in from outside src/ (include_str!); tests/docker_context.rs keeps this
# list complete. v0.1.31's image failed to build without it.
COPY docs/LIMITATIONS.md docs/LIMITATIONS.md
RUN cargo build --release --locked --jobs "$(nproc)"

# ── Stage 2: Runtime ──────────────────────────────────────────────────────────
FROM ubuntu:22.04

ARG DEBIAN_FRONTEND=noninteractive

RUN apt-get -o Acquire::Check-Valid-Until=false update && apt-get install -y \
    libbz2-1.0 \
    liblzma5 \
    libcurl4 \
    zlib1g \
    libssl3 \
    libdeflate0 \
    && rm -rf /var/lib/apt/lists/*

# Copy htslib shared libraries from builder
COPY --from=builder /usr/local/lib/libhts* /usr/local/lib/
RUN ldconfig

# Copy the kintsugi binary
COPY --from=builder /build/target/release/kintsugi /usr/local/bin/kintsugi

# The license travels with the image: at its root, and as the OCI license label (the full text
# is /LICENSE; it is not a standard SPDX license, hence the LicenseRef).
COPY LICENSE /LICENSE
LABEL org.opencontainers.image.licenses="LicenseRef-Kintsugi-NonCommercial"

ENTRYPOINT ["kintsugi"]
