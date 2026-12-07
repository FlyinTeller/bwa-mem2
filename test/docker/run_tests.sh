#!/bin/bash
# Build bwa-mem2 (plain and MPI) inside one of the toolchain images and run
# the MPI regression tests there.
#
# Usage: test/docker/run_tests.sh IMAGE [build|test]     (default: test)
#   build  compile all SIMD variants of both builds and report warnings
#   test   compile for this machine and run test/run_mpi_tests.sh
# The source tree is copied into the container; nothing is built in the
# working copy. test/data is mounted read-only (create it first with
# test/run_mpi_tests.sh or test/gen_testdata.py plus "bwa-mem2 index").
set -e
IMAGE=$1; WHAT=${2:-test}
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
docker run --rm --cap-add SYS_ADMIN --security-opt apparmor=unconfined \
    --security-opt seccomp=unconfined \
    -e WHAT="$WHAT" -e ERT="${ERT:-0}" -e JOBS="${JOBS:-8}" \
    -v "$REPO":/src:ro -v "$REPO/test/data":/data:ro "$IMAGE" bash -c '
set -e
mkdir -p /work/b && cd /src && tar cf - --exclude=./test/data --exclude="*.o" --exclude="*.a" \
    --exclude="./bwa-mem2*" --exclude=./.git . | tar xf - -C /work/b
cd /work/b
echo "### $(g++ --version | head -1) / $(mpirun --version | head -1) / $(. /etc/os-release; echo $PRETTY_NAME)"
if [ "$WHAT" = build ]; then
    make -j$JOBS multi > /tmp/plain.log 2>&1 || { tail -30 /tmp/plain.log; echo "### plain build FAILED"; exit 1; }
    ls bwa-mem2 bwa-mem2.sse41 bwa-mem2.sse42 bwa-mem2.avx bwa-mem2.avx2 bwa-mem2.avx512bw
    echo "### plain build: MPI symbols in bwa-mem2.avx2: $(nm bwa-mem2.avx2 | grep -c " MPI_" || true)"
    make clean > /dev/null 2>&1
    make -j$JOBS USE_MPI=1 multi > /tmp/mpi.log 2>&1 || { tail -30 /tmp/mpi.log; echo "### MPI build FAILED"; exit 1; }
    ls bwa-mem2-mpi bwa-mem2-mpi.sse41 bwa-mem2-mpi.sse42 bwa-mem2-mpi.avx bwa-mem2-mpi.avx2 bwa-mem2-mpi.avx512bw
    echo "### warnings in the new or changed files (plain / MPI build):"
    grep -c -E "(mpi_mem|fastmap|main)\.(cpp|h):[0-9]+:[0-9]+: warning" /tmp/plain.log /tmp/mpi.log || true
    grep -E "(mpi_mem)\.(cpp|h):[0-9]+:[0-9]+: warning" /tmp/mpi.log | sort -u | head -20
    echo "### strict check of the MPI driver"
    mpicxx -fsyntax-only -std=c++11 -Wall -Wextra -DUSE_MPI -fpermissive -mavx2 -DENABLE_PREFETCH -DV17=1 \
        -DMATE_SORT=1 -DSAIS=1 -Isrc -Iext/safestringlib/include src/mpi_mem.cpp 2>&1 | grep -E "mpi_mem\.(cpp|h):[0-9]+:[0-9]+: (warning|error)" | head -20
    echo "### build OK"
else
    make -j$JOBS arch=native > /tmp/plain.log 2>&1 || { tail -30 /tmp/plain.log; echo "### plain build FAILED"; exit 1; }
    cp bwa-mem2 /work/bwa-mem2.serial
    make clean > /dev/null 2>&1
    make -j$JOBS USE_MPI=1 arch=native > /tmp/mpi.log 2>&1 || { tail -30 /tmp/mpi.log; echo "### MPI build FAILED"; exit 1; }
    SERIAL=/work/bwa-mem2.serial MPIBIN=/work/b/bwa-mem2-mpi OUT=/tmp/out MPIRUN="mpirun" \
        bash test/run_mpi_tests.sh /data
fi
'
