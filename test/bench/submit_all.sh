#!/bin/bash
# Submit the benchmark: data download and index build (if needed), then all mapping runs.
# Usage: submit_all.sh [index|map|all]      (default: all)
#   REPS=2          repetitions of every run
#   MODES="fm ert"  index types to test
#   NODES="1 2 4"   node counts for the MPI binary
set -euo pipefail
export BENCH_SCRIPTS="$(cd "$(dirname "$0")" && pwd)"
source "$BENCH_SCRIPTS/config.sh"
what=${1:-all}
REPS=${REPS:-2}; MODES=${MODES:-"fm ert"}; NODES=${NODES:-"1 2 4"}
mkdir -p "$BENCH_DIR/out" "$BENCH_DIR/logs"
cd "$BENCH_DIR/logs"
common="$SBATCH_COMMON --cpus-per-task=$THREADS --mem=$MEM_PER_NODE --export=ALL"

dep=
if [ "$what" != map ]; then
    # download on one node (needs internet access there), then build the indexes
    fid=$(sbatch --parsable $common --time="$TIME_INDEX" --nodes=1 --ntasks=1 --job-name=bwamem2-fetch \
          --wrap "bash $BENCH_SCRIPTS/fetch_data.sh")
    echo "fetch job $fid"
    jid=$(sbatch --parsable $common --dependency=afterok:$fid --time="$TIME_INDEX" "$BENCH_SCRIPTS/index.sbatch")
    echo "index job $jid"
    dep="--dependency=afterok:$jid"
fi
[ "$what" = index ] && exit 0

submit() {  # nodes BIN MODE INPUT FAST REP
    sbatch --parsable $common $dep --time="$TIME_MAP" --nodes="$1" \
        --export=ALL,BIN="$2",MODE="$3",INPUT="$4",FAST="$5",REP="$6" "$BENCH_SCRIPTS/map.sbatch"
}
last=$(echo $NODES | awk '{print $NF}')
for rep in $(seq 1 "$REPS"); do
    for mode in $MODES; do
        echo "plain 1 $mode gz: $(submit 1 plain "$mode" gz 0 "$rep")"
        for n in $NODES; do
            echo "mpi $n $mode gz: $(submit "$n" mpi "$mode" gz 1 "$rep")"
        done
        # at the largest node count: uncompressed input, and no fast location
        echo "mpi $last $mode plain: $(submit "$last" mpi "$mode" plain 1 "$rep")"
        echo "mpi $last $mode gz, no fast dir: $(submit "$last" mpi "$mode" gz 0 "$rep")"
    done
done
