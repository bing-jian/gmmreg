FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y \
    build-essential \
    cmake \
    git \
    libeigen3-dev \
    libgomp1 \
    libgtest-dev \
    && rm -rf /var/lib/apt/lists/*

# C++ source is mounted at runtime, not copied.
# Run: docker run --rm -v $(PWD)/C++:/workspace/C++ gmmreg-builder
WORKDIR /workspace/C++
# Remove stale CMakeCache.txt and CMakeFiles/ to avoid path mismatch when the
# source tree was previously configured outside this container.
CMD rm -rf build/CMakeCache.txt build/CMakeFiles && \
    cmake -B build -S . -DCMAKE_BUILD_TYPE=Release && \
    cmake --build build --parallel $(nproc)
