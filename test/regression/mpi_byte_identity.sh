#!/usr/bin/env bash
# test/regression/mpi_byte_identity.sh
#
# Regression: the MPI build of `mem` (USE_MPI=1) on several ranks writes the
# SAM that one process writes, byte for byte apart from @PG.
#
# On several ranks, rank 0 finds the cohort borders and every rank maps a
# subset of the cohorts (src/mpi_mem.cpp). Which rank maps a cohort, how the
# reads reach it and how the output reaches the file must not change any
# record. This compares 2, 3 and 4 ranks against a single process for
#   - paired files, a single-end file and an interleaved file (-p);
#   - plain and BGZF files (every rank reads its cohorts itself) and gzip
#     files (rank 0 inflates and sends text);
#   - output into a file (every rank writes), into a pipe and to standard
#     output (both through rank 0);
#   - default and --compat=bwa-mem2 output, -C, -I, one cohort for everything
#     (default -K) and every cohort sliced;
#   - the stress knobs: tiny message pieces, text sent although the files are
#     seekable, and a tiny output buffer with a spill directory.
#
# Not vacuous: the run summary must show more than one rank with cohorts.
# What cannot work on several ranks yet, or cannot work at all, must end the
# whole job with a message and a non-zero status rather than hang.
#
# Inputs (env vars):
#   BWA_MEM3        — path to a bwa-mem3 binary built with USE_MPI=1
#   MPI_SYN_FA      — the 1 Mb synthetic reference (test/fixtures/synthetic_1mb.fa)
#   MPI_WORK_DIR    — scratch directory; each run works in a private mktemp
#                     directory under it, removed on exit
#   MPIRUN          — launcher and its options (default: "mpirun --oversubscribe")
# Needs bgzip (htslib) on PATH.

set -euo pipefail
unset BWA_MEM3_MPI_PIECE_BYTES BWA_MEM3_MPI_OUTBUF_MB BWA_MEM3_MPI_SEND_TEXT BWA_MEM3_MPI_SPILL_DIR \
    BWA_MEM3_MPI_INFLATE_THREADS BWA_MEM3_MPI_ONE_RANK BWA_MEM3_COHORT_SLICES BWA_MEM3_COHORT_SLICE_ALL
for v in BWA_MEM3 MPI_SYN_FA MPI_WORK_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done
read -r -a MPIRUN_CMD <<< "${MPIRUN:-mpirun --oversubscribe}"

HERE="$(cd "$(dirname "$0")" && pwd)"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
ok() { echo "PASS: $*"; }

"$BWA_MEM3" version 2> /dev/null | grep -q '^MPI: ' || fail "$BWA_MEM3 is not a USE_MPI=1 build"
command -v bgzip > /dev/null || fail "bgzip not found on PATH"

mkdir -p "$MPI_WORK_DIR" || fail "create work directory"
W="$(mktemp -d "$MPI_WORK_DIR/run.XXXXXX")" || fail "create private run directory"
trap 'rm -rf "$W"' EXIT

cp "$MPI_SYN_FA" "$W/ref.fa" || fail "copy reference"
"$BWA_MEM3" index "$W/ref.fa" > /dev/null 2>&1 || fail "index"

# Reads: 400 bp windows with substitutions and indels become pairs (mate 1 =
# the first 150 bp, mate 2 = the reverse complement of the last 150 bp) with a
# comment; 150 bp windows are single-end reads. 6000 of each.
name=$(sed -n '1s/^>\([^ ]*\).*/\1/p' "$W/ref.fa")
awk -v NAME="$name" -v SEED=17 -v NREADS=6000 -v LMIN=400 -v LMAX=400 \
    -f "$HERE/../fixtures/make_long_reads.awk" "$W/ref.fa" > "$W/w400.fq" || fail "generate pair windows"
awk -v NAME="$name" -v SEED=18 -v NREADS=6000 -v LMIN=150 -v LMAX=150 \
    -f "$HERE/../fixtures/make_long_reads.awk" "$W/ref.fa" > "$W/se.fq" || fail "generate single-end reads"
# shellcheck disable=SC2016 # $0 is awk's record, not a shell expansion
awk -v out1="$W/pe_1.fq" -v out2="$W/pe_2.fq" -v outp="$W/il.fq" '
    function revcomp(s,    j, c, r) {
        r = ""
        for (j = length(s); j >= 1; j--) {
            c = substr(s, j, 1)
            r = r ((c == "A") ? "T" : (c == "C") ? "G" : (c == "G") ? "C" : (c == "T") ? "A" : c)
        }
        return r
    }
    NR % 4 == 1 { name = substr($1, 2) }
    NR % 4 == 2 {
        q = sprintf("%150s", ""); gsub(/ /, "I", q)
        r1 = sprintf("@%s BC:Z:ACGT\n%s\n+\n%s\n", name, substr($0, 1, 150), q)
        r2 = sprintf("@%s BC:Z:ACGT\n%s\n+\n%s\n", name, revcomp(substr($0, length($0) - 149)), q)
        printf "%s", r1 > out1
        printf "%s", r2 > out2
        printf "%s%s", r1, r2 > outp
    }' "$W/w400.fq" || fail "split pairs"
for f in pe_1 pe_2 se il; do
    [[ -s "$W/$f.fq" ]] || fail "empty fixture $f.fq"
done
for f in pe_1 pe_2; do
    gzip -c "$W/$f.fq" > "$W/$f.gz.fq.gz" || fail "gzip $f"
    bgzip -c "$W/$f.fq" > "$W/$f.bgzf.fq.gz" || fail "bgzip $f"
done

# 100 kb of bases per cohort: about 36 cohorts of pairs, 9 of single-end reads.
K=100000

body() { grep -a -v '^@PG' "$1"; }

# reference <tag> <mem arguments...>: one process, standard output.
reference() {
    local tag=$1
    shift
    "$BWA_MEM3" mem -t 2 "$@" < /dev/null > "$W/$tag.ref.sam" 2> "$W/$tag.ref.err" || {
        cat "$W/$tag.ref.err" >&2
        fail "$tag: single-process run exited non-zero"
    }
    body "$W/$tag.ref.sam" > "$W/$tag.ref.body"
    [[ $(grep -a -vc '^@' "$W/$tag.ref.body") -gt 0 ]] || fail "$tag: no alignment records"
}

# mpi <tag> <ranks> <file|pipe|stdout> [env assignments] <mem arguments...>
# Leaves the output in $W/$tag.mpi.sam and the log in $W/$tag.mpi.err. Standard
# input is closed: a launcher reads it, also inside a `while read` loop.
mpi() {
    local tag=$1 np=$2 mode=$3 rc=0
    shift 3
    local -a envs=()
    while [[ $# -gt 0 && $1 == *=* ]]; do
        envs+=("$1")
        shift
    done
    local out="$W/$tag.mpi.sam" err="$W/$tag.mpi.err"
    rm -f "$out"
    case $mode in
        file)
            env ${envs[@]+"${envs[@]}"} timeout 300 "${MPIRUN_CMD[@]}" -np "$np" \
                "$BWA_MEM3" mem -t 2 -o "$out" "$@" < /dev/null > /dev/null 2> "$err" || rc=$?
            ;;
        pipe)
            rm -f "$out.fifo"
            mkfifo "$out.fifo"
            cat "$out.fifo" > "$out" &
            env ${envs[@]+"${envs[@]}"} timeout 300 "${MPIRUN_CMD[@]}" -np "$np" \
                "$BWA_MEM3" mem -t 2 -o "$out.fifo" "$@" < /dev/null > /dev/null 2> "$err" || rc=$?
            wait
            rm -f "$out.fifo"
            ;;
        stdout)
            env ${envs[@]+"${envs[@]}"} timeout 300 "${MPIRUN_CMD[@]}" -np "$np" \
                "$BWA_MEM3" mem -t 2 "$@" < /dev/null > "$out" 2> "$err" || rc=$?
            ;;
        *) fail "mpi: unknown output mode $mode" ;;
    esac
    return "$rc"
}

# same <tag> <ranks> <mode> ...: an MPI run whose output must equal the reference of <tag>.
n_same=0
same() {
    local tag=$1 np=$2 mode=$3
    mpi "$@" || {
        tail -n 20 "$W/$tag.mpi.err" >&2
        fail "$tag, $np ranks, $mode: mem exited non-zero"
    }
    body "$W/$tag.mpi.sam" | cmp -s - "$W/$tag.ref.body" || {
        body "$W/$tag.mpi.sam" | diff - "$W/$tag.ref.body" | head -n 10 >&2
        fail "$tag, $np ranks, $mode: output differs from a single process"
    }
    n_same=$((n_same + 1))
}

# Ranks that mapped at least one cohort, from the run summary of the last run of <tag>.
busy_ranks() {
    awk '$1 == "[bwa-mem3-mpi]" && $2 ~ /^[0-9]+$/ && $3 > 0 { n++ } END { print n + 0 }' "$W/$1.mpi.err"
}

PE=("$W/ref.fa" "$W/pe_1.fq" "$W/pe_2.fq")
GZ=("$W/ref.fa" "$W/pe_1.gz.fq.gz" "$W/pe_2.gz.fq.gz")
BGZF=("$W/ref.fa" "$W/pe_1.bgzf.fq.gz" "$W/pe_2.bgzf.fq.gz")

# ---- paired files: ranks x container x output ----
reference pe -K $K "${PE[@]}"
same pe 1 file -K $K "${PE[@]}"
grep -q 'run summary' "$W/pe.mpi.err" && fail "one rank went through the layer without being asked to"
same pe 1 file BWA_MEM3_MPI_ONE_RANK=1 -K $K "${BGZF[@]}"
grep -q 'ranks: 1,' "$W/pe.mpi.err" || fail "BWA_MEM3_MPI_ONE_RANK=1 had no effect"
for np in 2 3 4; do
    same pe "$np" file -K $K "${PE[@]}"
    [[ $(busy_ranks pe) -gt 1 ]] || fail "pe, $np ranks: only one rank mapped cohorts"
    grep -q 'every rank reads its cohorts from the read files (plain)' "$W/pe.mpi.err" \
        || fail "pe, $np ranks: plain files were not read by the ranks"
done
ok "paired plain files, 1-4 ranks"

same pe 3 file -K $K "${BGZF[@]}"
grep -q 'every rank reads its cohorts from the read files (BGZF)' "$W/pe.mpi.err" \
    || fail "BGZF files were not read by the ranks"
[[ $(busy_ranks pe) -gt 1 ]] || fail "BGZF: only one rank mapped cohorts"
same pe 2 file BWA_MEM3_MPI_INFLATE_THREADS=1 -K $K "${BGZF[@]}"
ok "paired BGZF files"

same pe 3 file -K $K "${GZ[@]}"
grep -q 'rank 0 reads the stream and sends the text' "$W/pe.mpi.err" || fail "gzip files were not sent as text"
[[ $(busy_ranks pe) -gt 1 ]] || fail "gzip: only one rank mapped cohorts"
same pe 3 file -K $K "$W/ref.fa" "$W/pe_1.bgzf.fq.gz" "$W/pe_2.gz.fq.gz"
ok "paired gzip files, and a BGZF file with a gzip file"

same pe 3 pipe -K $K "${PE[@]}"
grep -q 'sent to rank 0' "$W/pe.mpi.err" || fail "output into a pipe did not go through rank 0"
same pe 3 stdout -K $K "${GZ[@]}"
same pe 2 pipe -K $K "${BGZF[@]}"
ok "output into a pipe and to standard output"

# ---- stress knobs ----
same pe 3 file BWA_MEM3_MPI_SEND_TEXT=1 BWA_MEM3_MPI_PIECE_BYTES=4099 -K $K "${PE[@]}"
grep -q 'rank 0 reads the stream and sends the text' "$W/pe.mpi.err" || fail "BWA_MEM3_MPI_SEND_TEXT=1 had no effect"
same pe 3 pipe BWA_MEM3_MPI_PIECE_BYTES=4099 -K $K "${GZ[@]}"
mkdir -p "$W/spill"
reference pe1m -K 1000000 "${PE[@]}"
same pe1m 3 file BWA_MEM3_MPI_OUTBUF_MB=1 BWA_MEM3_MPI_SPILL_DIR="$W/spill" -K 1000000 "${PE[@]}"
[[ -z $(ls -A "$W/spill") ]] || fail "spill files were left behind"
same pe1m 3 file BWA_MEM3_MPI_OUTBUF_MB=1 -K 1000000 "${PE[@]}"
ok "tiny message pieces, text although seekable, tiny output buffer with and without spill"

# ---- other inputs and options ----
reference se -K $K "$W/ref.fa" "$W/se.fq"
same se 3 file -K $K "$W/ref.fa" "$W/se.fq"
[[ $(busy_ranks se) -gt 1 ]] || fail "se: only one rank mapped cohorts"
ok "single-end file"

reference il -K $K -p "$W/ref.fa" "$W/il.fq"
same il 3 file -K $K -p "$W/ref.fa" "$W/il.fq"
cmp -s "$W/il.ref.body" "$W/pe.ref.body" || fail "interleaved and paired references differ"
ok "interleaved file (-p)"

n_cfg=0
while read -r tag args; do
    # shellcheck disable=SC2086 # args is a deliberately word-split list
    reference "$tag" $args "${PE[@]}"
    for np in 2 3; do
        # shellcheck disable=SC2086
        same "$tag" "$np" file $args "${PE[@]}"
    done
    ok "$tag ($args)"
    n_cfg=$((n_cfg + 1))
done << EOF
compat -K $K --compat=bwa-mem2
comment -K $K -C
insert -K $K -I 400,50
fastins -K $K --fast -I 400,50
group -K $K -R @RG\\tID:x\\tSM:y
onecohort -K 100000000
defaultk
EOF
[[ $n_cfg -eq 7 ]] || fail "ran $n_cfg of 7 configurations"

reference slices -K $K "${PE[@]}"
same slices 3 file BWA_MEM3_COHORT_SLICES=4 BWA_MEM3_COHORT_SLICE_ALL=1 -K $K "${PE[@]}"
ok "every cohort sliced"

# More ranks than cohorts: the ranks without work must end cleanly.
same onecohort 4 file -K 100000000 "${PE[@]}"
ok "more ranks than cohorts"

# ---- must fail, with a message, without hanging ----
# refuse <what> <pattern> <ranks> <mem arguments...>
refuse() {
    local what=$1 pat=$2 np=$3
    shift 3
    if mpi refuse "$np" file "$@"; then
        fail "$what: accepted"
    fi
    grep -q -- "$pat" "$W/refuse.mpi.err" || {
        tail -n 20 "$W/refuse.mpi.err" >&2
        fail "$what: no diagnostic matching '$pat'"
    }
}
refuse "--bam on two ranks" 'is not supported on more than one MPI rank' 2 --bam -K $K "${PE[@]}"
refuse "--fast without -I on two ranks" 'is not supported on more than one MPI rank' 2 --fast -K $K "${PE[@]}"
head -c 300000 "$W/pe_2.fq" > "$W/cut_2.fq"
refuse "truncated read file" 'ERROR' 2 -K $K "$W/ref.fa" "$W/pe_1.fq" "$W/cut_2.fq"
head -c 100000 "$W/pe_2.bgzf.fq.gz" > "$W/cut_2.bgzf.fq.gz"
refuse "truncated BGZF file" 'ERROR' 2 -K $K "$W/ref.fa" "$W/pe_1.bgzf.fq.gz" "$W/cut_2.bgzf.fq.gz"
awk 'NR % 4 == 1 { print ">" substr($0, 2) } NR % 4 == 2' "$W/se.fq" > "$W/se.fa"
refuse "FASTA reads" 'FASTA is not supported on several ranks' 2 -K $K "$W/ref.fa" "$W/se.fa"
refuse "missing read file" 'fail to open file' 2 -K $K "$W/ref.fa" "$W/nonexistent.fq"
ok "unsupported options and bad input end the job with a message"

# On one rank everything still works as in the default build.
mpi bam1 1 stdout --bam -K $K "${PE[@]}" || fail "--bam on one rank failed"
[[ -s "$W/bam1.mpi.sam" ]] || fail "--bam on one rank wrote nothing"
ok "--bam on one rank"

echo "PASS: mpi_byte_identity ($n_same identical runs)"
