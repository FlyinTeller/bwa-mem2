# Build environment that mirrors a cluster tool stack: a given Rocky Linux
# release with a given GCC and Open MPI, both built from the release tarballs.
#
#   docker build -t bwamem2-rocky8-gcc14.2.0-ompi5.0.6 \
#       --build-arg BASE=rockylinux:8 \
#       --build-arg GCC_VERSION=14.2.0 --build-arg OMPI_VERSION=5.0.6 test/docker
#
# See test/docker/build_images.sh for the three stacks that are tested.
ARG BASE=rockylinux:8
FROM ${BASE}
ARG GCC_VERSION=14.2.0
ARG OMPI_VERSION=5.0.6
ARG JOBS=6

RUN dnf -y install gcc gcc-c++ make bzip2 xz tar gzip wget which diffutils \
        file perl python3 zlib-devel findutils git flex && dnf clean all

# GCC (C and C++ only, no bootstrap: this image is for compile tests)
RUN cd /tmp && wget -q https://ftp.gnu.org/gnu/gcc/gcc-${GCC_VERSION}/gcc-${GCC_VERSION}.tar.xz \
 && tar xf gcc-${GCC_VERSION}.tar.xz && cd gcc-${GCC_VERSION} \
 && ./contrib/download_prerequisites \
 && mkdir build && cd build \
 && ../configure --prefix=/opt/gcc-${GCC_VERSION} --enable-languages=c,c++ \
        --disable-multilib --disable-bootstrap --disable-nls >/dev/null \
 && make -j${JOBS} >/dev/null && make install-strip >/dev/null \
 && cd /tmp && rm -rf gcc-${GCC_VERSION} gcc-${GCC_VERSION}.tar.xz

ENV PATH=/opt/gcc-${GCC_VERSION}/bin:/opt/ompi/bin:$PATH \
    LD_LIBRARY_PATH=/opt/gcc-${GCC_VERSION}/lib64:/opt/ompi/lib \
    CC=gcc CXX=g++

# Open MPI, built with that GCC
RUN cd /tmp && V=${OMPI_VERSION} \
 && wget -q https://download.open-mpi.org/release/open-mpi/v${V%.*}/openmpi-${V}.tar.bz2 \
 && tar xf openmpi-${V}.tar.bz2 && cd openmpi-${V} \
 && ./configure --prefix=/opt/ompi --disable-mpi-fortran --with-libevent=internal \
        --with-hwloc=internal --with-pmix=internal --with-prrte=internal >/dev/null \
 && make -j${JOBS} >/dev/null && make install >/dev/null \
 && cd /tmp && rm -rf openmpi-${V} openmpi-${V}.tar.bz2

# allow mpirun as root and more ranks than cores inside the container
ENV OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
    PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe

RUN gcc --version | head -1 && mpicxx --version | head -1 && mpirun --version | head -1
WORKDIR /work
