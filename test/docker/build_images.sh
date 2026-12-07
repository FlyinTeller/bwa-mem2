#!/bin/bash
# Build the three container images that mirror the cluster tool stacks.
# Each build compiles GCC and Open MPI from source and takes a while.
set -e
cd "$(dirname "$0")"
build() {  # base image, gcc version, openmpi version, tag
    docker build -t "$4" --build-arg BASE="$1" --build-arg GCC_VERSION="$2" \
        --build-arg OMPI_VERSION="$3" --build-arg JOBS="${JOBS:-6}" .
}
build rockylinux:8              14.2.0 5.0.6  bwamem2-rocky8-gcc14.2.0-ompi5.0.6
build rockylinux/rockylinux:10  15.3.0 5.0.10 bwamem2-rocky10-gcc15.3.0-ompi5.0.10
build rockylinux/rockylinux:10  13.5.0 5.0.10 bwamem2-rocky10-gcc13.5.0-ompi5.0.10
