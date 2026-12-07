#!/bin/bash
#SBATCH --job-name=bwamem2-map
#SBATCH --ntasks-per-node=1
#SBATCH --exclusive
# One mapping run. Submit through submit_all.sh, which sets:
#   BIN    plain | mpi      binary to use (plain = bwa-mem2 without MPI, 1 node)
#   MODE   fm | ert         index type
#   INPUT  gz | plain       compressed or uncompressed reads
#   FAST   1 | 0            use the node-local fast location for output spill
#   REP    repetition number
set -uo pipefail
source "$BENCH_SCRIPTS/config.sh"
module load $MODULES

tag=${BIN}_n${SLURM_JOB_NUM_NODES}_${MODE}_${INPUT}_fast${FAST}_rep${REP}
log=$BENCH_DIR/logs/$tag.log
out=$BENCH_DIR/out/$tag.sam
[ "$INPUT" = gz ] && reads="$R1_GZ $R2_GZ" || reads="$R1_PLAIN $R2_PLAIN"
[ "$MODE" = ert ] && zflag=-Z || zflag=
args="mem -t $THREADS -K $K $zflag -o $out $REF $reads"

{
echo "tag=$tag job=$SLURM_JOB_ID nodes=$SLURM_JOB_NODELIST threads=$THREADS K=$K"
echo "start=$(date +%s.%N)"
} > "$log.meta"

if [ "$BIN" = plain ]; then
    "$BWA_DIR/bwa-mem2" $args 2> "$log"
    rc=$?
else
    if [ "$FAST" = 1 ]; then
        BWA_MEM2_FAST_DIR=$(eval echo "$FAST_DIR")
        export BWA_MEM2_FAST_DIR
    fi
    srun --cpus-per-task="$THREADS" --cpu-bind=cores "$BWA_DIR/bwa-mem2-mpi" $args 2> "$log"
    rc=$?
fi
{
echo "end=$(date +%s.%N)"
echo "rc=$rc"
} >> "$log.meta"

if [ $rc -eq 0 ]; then
    ls -l "$out" | awk '{print "sam_bytes=" $5}' >> "$log.meta"
    # checksum of everything except the @PG line (it contains the command line)
    echo "md5=$(grep -v '^@PG' "$out" | md5sum | cut -d' ' -f1)" >> "$log.meta"
fi
[ "$KEEP_SAM" = 1 ] || rm -f "$out"
exit $rc
