FROM ubuntu:24.04

LABEL maintainer="Broad Institute"
LABEL description="Phasing comparison pipeline for measuring switch error rates between two callsets"

ARG BCFTOOLS_VERSION=1.23
ARG HTSLIB_VERSION=1.23

ENV BCFTOOLS_VERSION=$BCFTOOLS_VERSION
ENV HTSLIB_VERSION=$HTSLIB_VERSION
ENV DEBIAN_FRONTEND=noninteractive

# Build dependencies
RUN apt-get update && \
    apt-get install -y \
        build-essential autoconf automake make perl \
        zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev libssl-dev \
        libperl-dev libgsl0-dev git curl \
        python3 python3-pip python3-venv && \
    rm -rf /var/lib/apt/lists/*

# Build htslib + bcftools from source with GCS support
RUN mkdir /tmp/src && cd /tmp/src && \
    git clone --recurse-submodules https://github.com/samtools/htslib.git --branch $HTSLIB_VERSION && \
    git clone https://github.com/samtools/bcftools.git --branch $BCFTOOLS_VERSION

# Apply retry/resilience patch for libcurl HTTP backend (https://github.com/samtools/htslib/pull/1987)
RUN cd /tmp/src/htslib && \
    curl -L https://github.com/samtools/htslib/pull/1987.diff | git apply

# Apply silent truncation fix for synced reader I/O errors (https://github.com/samtools/bcftools/pull/2503)
RUN cd /tmp/src/bcftools && \
    curl -L https://github.com/samtools/bcftools/pull/2503.diff | git apply

RUN cd /tmp/src/htslib && \
    autoreconf --install && \
    ./configure --enable-gcs --enable-libcurl --enable-plugins && \
    make -j8 && make install

RUN cd /tmp/src/bcftools && \
    autoreconf --install && \
    ./configure --enable-gcs --enable-configure-htslib && \
    make -j8 && make install

RUN rm -rf /tmp/src

# Python tools
RUN pip3 install --break-system-packages \
    whatshap>=1.7 \
    pandas numpy matplotlib seaborn scipy

# Verify
RUN bcftools --version && whatshap --version && tabix --version

WORKDIR /work
