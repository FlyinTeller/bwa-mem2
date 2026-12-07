#!/bin/bash
# Quick scaling test inside one interactive allocation (salloc -N 4 ...), with
# generated data. Usage: interactive.sh BIN_DIR DATA_DIR [GENOME_MB] [PARTS]
# Each of PARTS generator processes writes 250k read pairs.
set -uo pipefail
BIN=$1; D=$2; GENOME_MB=${3:-100}; PARTS=${4:-64}
HERE=$(cd "$(dirname "$0")" && pwd)
MODULES=${MODULES:-"gcc/14.2.0 openmpi/5.0.6"}
THREADS=${THREADS:-192}; K=${K:-100000000}
module load $MODULES
mkdir -p "$D"; cd "$D"
NN=$SLURM_JOB_NUM_NODES
# mpirun starts its daemons with srun, which does not inherit --cpus-per-task
# from the allocation; without this each rank is confined to one CPU
export SRUN_CPUS_PER_TASK=$THREADS
echo "job $SLURM_JOB_ID nodes $SLURM_JOB_NODELIST"
mpirun -np "$NN" --map-by ppr:1:node --bind-to none bash -c \
  'echo "$(hostname): nproc=$(nproc) of $(nproc --all) LOCAL_TMPDIR=$LOCAL_TMPDIR $(df -h --output=avail $LOCAL_TMPDIR | tail -1) free"'

# everything heavy runs on compute nodes, not on the login node
one="srun -N1 -n1 -c $THREADS --cpu-bind=none"
# when this script itself already runs as a whole-node step: DIRECT=1
if [ "${DIRECT:-0}" = 1 ]; then one=""; export SLURM_OVERLAP=1; fi
if [ ! -s ref.fa ]; then
    $one python3 "$HERE/../gen_testdata.py" . --genome-mb "$GENOME_MB" --pairs 10 > /dev/null
    rm -f r1.fq.gz r2.fq.gz se.fq.gz interleaved.fq.gz
fi
if [ ! -s reads_1.fq.gz ]; then
    t=$(date +%s)
    $one bash -c "for i in \$(seq 1 $PARTS); do python3 $HERE/gen_reads.py ref.fa part\$i --pairs 250000 --seed \$i & done; wait"
    for e in 1 2; do for i in $(seq 1 "$PARTS"); do cat part${i}_$e.fq.gz; done > reads_$e.fq.gz; done
    rm -f part*_?.fq.gz
    echo "reads generated in $(( $(date +%s) - t )) s: $(ls -sh reads_1.fq.gz reads_2.fq.gz | tr '\n' ' ')"
fi
if [ ! -s ref.bwt.2bit.64 ]; then
    t=$(date +%s); $one "$BIN/bwa-mem2" index -p ref ref.fa > index.log 2>&1
    echo "FM index built in $(( $(date +%s) - t )) s"
fi

A="-t $THREADS -K $K"
run() {  # run TAG NODES command...
    local tag=$1 n=$2; shift 2
    rm -f "$tag.sam"
    local t0=$(date +%s.%N)
    "$@" -o "$tag.sam" ref reads_1.fq$EXT reads_2.fq$EXT 2> "$tag.log"; local rc=$?
    local t1=$(date +%s.%N)
    local md5=$(grep -a -v '^@PG' "$tag.sam" | md5sum | cut -c1-12)
    local nul=$(tr -d -c '\000' < "$tag.sam" | wc -c)
    awk -v a="$t0" -v b="$t1" -v tag="$tag" -v n="$n" -v rc=$rc -v m="$md5" -v z="$nul" \
        'BEGIN{printf "RESULT %-14s nodes=%d rc=%d wall=%7.1f s  md5=%s  zero_bytes=%d\n", tag, n, rc, b - a, m, z}'
    rm -f "$tag.sam"
}
mpi() { echo mpirun -np "$1" --map-by ppr:1:node --bind-to none "$BIN/bwa-mem2-mpi" mem $A; }
export BWA_MEM2_FAST_DIR=${FAST_DIR:-'$LOCAL_TMPDIR'}
BWA_MEM2_FAST_DIR=$(mpirun -np 1 bash -c 'echo $LOCAL_TMPDIR'); export BWA_MEM2_FAST_DIR
if [ ! -s reads_1.fq ]; then
    $one bash -c "zcat reads_1.fq.gz > reads_1.fq & zcat reads_2.fq.gz > reads_2.fq; wait"
fi
for rep in $(seq 1 "${REPS:-2}"); do
    # gzip input: rank 0 reads and sends the reads
    EXT=.gz
    run plain_gz_r$rep 1 $one "$BIN/bwa-mem2" mem $A
    for n in 1 2 4; do
        [ "$n" -le "$NN" ] && run mpi${n}_gz_r$rep "$n" $(mpi "$n")
    done
    # plain FASTQ: every rank reads its batches from the files
    EXT=
    run plain_fq_r$rep 1 $one "$BIN/bwa-mem2" mem $A
    for n in 1 2 4; do
        [ "$n" -le "$NN" ] && run mpi${n}_fq_r$rep "$n" $(mpi "$n")
    done
done
for f in gz fq; do
    echo "--- run summary, $NN nodes, $f input"
    grep -A14 'run summary' "mpi${NN}_${f}_r1.log"
done
