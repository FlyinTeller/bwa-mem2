#!/bin/bash
#SBATCH --job-name=bwamem2-index
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --exclusive
# Build the FM index and the ERT index of the reference (once).
# Submit through submit_all.sh, which adds partition, time and CPU options.
set -euo pipefail
source "$BENCH_SCRIPTS/config.sh"
module load $MODULES
cd "$BENCH_DIR/ref"
if [ ! -s "$REF.bwt.2bit.64" ]; then
    /usr/bin/time -v "$BWA_DIR/bwa-mem2" index "$REF" 2> "$BENCH_DIR/logs/index_fm.log"
fi
if [ ! -s "$REF.ert.mlt.table" ]; then
    /usr/bin/time -v "$BWA_DIR/bwa-mem2" index -a ert -t "$THREADS" -p "$REF" "$REF" 2> "$BENCH_DIR/logs/index_ert.log"
fi
ls -l "$BENCH_DIR/ref"
