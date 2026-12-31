FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y \
    build-essential \
    ca-certificates \
    cmake \
    curl \
    git \
    libgomp1 \
    libgtest-dev \
    && rm -rf /var/lib/apt/lists/*

# Eigen, the version that C++/CMakeLists.txt downloads if none is installed.
# Ubuntu 24.04's libeigen3-dev is 3.4.0.
ARG EIGEN_VERSION=5.0.1
ARG EIGEN_SHA256=e9c326dc8c05cd1e044c71f30f1b2e34a6161a3b6ecf445d56b53ff1669e3dec
RUN curl -sSfL -o /tmp/eigen.tar.gz \
        https://gitlab.com/libeigen/eigen/-/archive/${EIGEN_VERSION}/eigen-${EIGEN_VERSION}.tar.gz && \
    echo "${EIGEN_SHA256}  /tmp/eigen.tar.gz" | sha256sum -c - && \
    tar -xzf /tmp/eigen.tar.gz -C /tmp && \
    cmake -S /tmp/eigen-${EIGEN_VERSION} -B /tmp/eigen-build \
        -DBUILD_TESTING=OFF -DEIGEN_BUILD_BLAS=OFF -DEIGEN_BUILD_LAPACK=OFF \
        -DEIGEN_BUILD_DOC=OFF && \
    cmake --install /tmp/eigen-build && \
    rm -rf /tmp/eigen.tar.gz /tmp/eigen-${EIGEN_VERSION} /tmp/eigen-build

# C++ source is mounted at runtime, not copied.
# Run: docker run --rm -v $(PWD)/C++:/workspace/C++ gmmreg-builder
WORKDIR /workspace/C++
# Remove stale CMakeCache.txt and CMakeFiles/ to avoid path mismatch when the
# source tree was previously configured outside this container.
CMD rm -rf build/CMakeCache.txt build/CMakeFiles && \
    cmake -B build -S . -DCMAKE_BUILD_TYPE=Release && \
    cmake --build build --parallel $(nproc)
