#!/bin/bash
#SBATCH --job-name=bwamem2-smoke
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=1
#SBATCH --exclusive
#SBATCH --time=00:30:00
# Quick check on two nodes with generated data: launcher, fast location and
# identical output of the plain and the MPI binary.
#   export BENCH_SCRIPTS=<this directory>; source config.sh
#   sbatch $SBATCH_COMMON --cpus-per-task=$THREADS --export=ALL smoke.sbatch
set -uo pipefail
source "$BENCH_SCRIPTS/config.sh"
module load $MODULES
D=$BENCH_DIR/smoke; mkdir -p "$D"; cd "$D"
echo "nodes: $SLURM_JOB_NODELIST   threads/node: $THREADS   launcher: $LAUNCH"
eval "$LAUNCH" bash -c "'echo \$(hostname): nproc=\$(nproc) LOCAL_TMPDIR=\$LOCAL_TMPDIR SHM_TMPDIR=\$SHM_TMPDIR; df -h \$LOCAL_TMPDIR | tail -1'"
if [ ! -s r1.fq.gz ]; then python3 "$BENCH_SCRIPTS/../gen_testdata.py" . --genome-mb 20 --pairs 1500000; fi
if [ ! -s ref.bwt.2bit.64 ]; then "$BWA_DIR/bwa-mem2" index -p ref ref.fa > index.log 2>&1; fi
A="-t $THREADS -K 20000000"
t0=$(date +%s.%N)
"$BWA_DIR/bwa-mem2" mem $A -o plain.sam ref r1.fq.gz r2.fq.gz 2> plain.log; echo "plain rc=$?"
t1=$(date +%s.%N)
BWA_MEM2_FAST_DIR=$(eval echo "$FAST_DIR"); export BWA_MEM2_FAST_DIR
eval "$LAUNCH" "$BWA_DIR/bwa-mem2-mpi" mem $A -o mpi.sam ref r1.fq.gz r2.fq.gz 2> mpi.log; echo "mpi rc=$?"
t2=$(date +%s.%N)
BWA_MEM2_OUTBUF_MB=1 eval "$LAUNCH" "$BWA_DIR/bwa-mem2-mpi" mem $A -o mpi_spill.sam ref r1.fq.gz r2.fq.gz 2> mpi_spill.log; echo "mpi (forced spill) rc=$?"
awk -v a="$t0" -v b="$t1" -v c="$t2" 'BEGIN{printf "wall: plain %.1f s, mpi %.1f s\n", b - a, c - b}'
for f in plain mpi mpi_spill; do echo "$f: $(grep -v '^@PG' $f.sam | md5sum | cut -d' ' -f1)"; done
grep -A9 'run summary' mpi.log
grep -E '^\[bwa-mem2-mpi\] +[0-9]+ ' mpi_spill.log
rm -f plain.sam mpi.sam mpi_spill.sam
