#!/bin/bash
# Regression tests for the MPI build of "bwa-mem2 mem".
#
# Compares the output of bwa-mem2-mpi with that of the serial bwa-mem2 for
# several input types, rank counts and output modes, and checks that failures
# end the whole MPI job.
#
# Usage: test/run_mpi_tests.sh [DATADIR]
#   SERIAL   serial binary            (default ./bwa-mem2)
#   MPIBIN   MPI binary               (default ./bwa-mem2-mpi)
#   MPIRUN   launcher                 (default "mpirun --oversubscribe")
#   ERT=1    also test the ERT index  (needs ~9 GB disk and ~9 GB RAM per rank)
#   OUT      directory for results    (default DATADIR/out)
#
# DATADIR (default test/data) is created with test/gen_testdata.py if missing.

HERE="$(cd "$(dirname "$0")" && pwd)"
D="${1:-$HERE/data}"
SERIAL="${SERIAL:-./bwa-mem2}"
MPIBIN="${MPIBIN:-./bwa-mem2-mpi}"
MPIRUN="${MPIRUN:-mpirun --oversubscribe}"
OUT="${OUT:-$D/out}"
K=2000000
pass=0; fail=0

say()  { printf '%s\n' "$*"; }
ok()   { pass=$((pass + 1)); say "  ok    $*"; }
bad()  { fail=$((fail + 1)); say "  FAIL  $*"; }

mkdir -p "$D" "$OUT" || exit 2
if [ ! -s "$D/r1.fq.gz" ]; then
    say "generating test data in $D"
    python3 "$HERE/gen_testdata.py" "$D" || exit 2
fi
if [ ! -s "$D/ref.bwt.2bit.64" ]; then
    say "building the FM index"
    "$SERIAL" index -p "$D/ref" "$D/ref.fa" > "$OUT/index.log" 2>&1 || { say "index failed"; exit 2; }
fi

same() { cmp -s <(grep -v '^@PG' "$1") <(grep -v '^@PG' "$2"); }

# serial reference for a case: name, threads, mem arguments...
reference() {
    local name=$1 t=$2; shift 2
    [ -s "$OUT/ref_$name.sam" ] && return 0
    "$SERIAL" mem -t "$t" "$@" > "$OUT/ref_$name.sam" 2> "$OUT/ref_$name.log" \
        || { bad "serial run for $name"; return 1; }
}

# one MPI run: name, ranks, threads, direct|funnel|stdout, mem arguments...
mpi_case() {
    local name=$1 np=$2 t=$3 mode=$4; shift 4
    local o="$OUT/mpi_${name}_np${np}_$mode.sam" log="$OUT/mpi_${name}_np${np}_$mode.log"
    rm -f "$o"
    local rc
    if [ "$mode" = direct ]; then
        timeout 600 $MPIRUN -np "$np" "$MPIBIN" mem -t "$t" -o "$o" "$@" > /dev/null 2> "$log"; rc=$?
    elif [ "$mode" = funnel ]; then
        # output into a named pipe: not a regular file, so it is funnelled through rank 0
        rm -f "$o.fifo"; mkfifo "$o.fifo"
        cat "$o.fifo" > "$o" &
        timeout 600 $MPIRUN -np "$np" "$MPIBIN" mem -t "$t" -o "$o.fifo" "$@" > /dev/null 2> "$log"; rc=$?
        [ $rc -ne 0 ] && : > "$o.fifo"   # release the reader if the job never opened the pipe
        wait; rm -f "$o.fifo"
    else
        # standard output through the launcher; the ranks' stderr is discarded because
        # mpirun of Open MPI loses stdout data while stderr is busy
        timeout 600 $MPIRUN -np "$np" sh -c 'exec "$0" "$@" 2> /dev/null' "$MPIBIN" mem -t "$t" "$@" > "$o" 2> "$log"; rc=$?
    fi
    if [ $rc -ne 0 ]; then bad "$name np=$np $mode: exit code $rc (see $log)"; return 1; fi
    if same "$o" "$OUT/ref_$name.sam"; then ok "$name np=$np $mode"; rm -f "$o"
    else bad "$name np=$np $mode: output differs from the serial run"; fi
}

# a run that has to fail quickly: description, command...
must_fail() {
    local what=$1; shift
    timeout 120 "$@" > /dev/null 2> "$OUT/fail.log"
    local rc=$?
    if [ $rc -eq 124 ]; then bad "$what: job hung instead of failing"
    elif [ $rc -eq 0 ]; then bad "$what: job reported success"
    else ok "$what: job ended with exit code $rc"; fi
}

run_suite() {  # index prefix, extra mem flag(s), label, list of rank counts
    local idx=$1 flag=$2 L=$3 nps=$4 np
    say "== $L: serial reference runs"
    reference ${L}pe   8 $flag -K $K "$idx" "$D/r1.fq.gz" "$D/r2.fq.gz"
    reference ${L}se   8 $flag -K $K "$idx" "$D/se.fq.gz"
    reference ${L}il   8 $flag -K $K -p "$idx" "$D/interleaved.fq.gz"
    reference ${L}peCR 8 $flag -K $K -C -R '@RG\tID:x\tSM:y' "$idx" "$D/r1.fq.gz" "$D/r2.fq.gz"
    reference ${L}peI  8 $flag -K $K -I 400,50 "$idx" "$D/r1.fq.gz" "$D/r2.fq.gz"
    reference ${L}defK 4 $flag "$idx" "$D/r1.fq.gz" "$D/r2.fq.gz"

    say "== $L: paired-end, every rank count, both output modes"
    for np in $nps; do
        mpi_case ${L}pe $np 2 direct $flag -K $K "$idx" "$D/r1.fq.gz" "$D/r2.fq.gz"
        mpi_case ${L}pe $np 2 funnel $flag -K $K "$idx" "$D/r1.fq.gz" "$D/r2.fq.gz"
    done
    local hi=${nps##* } lo=2
    mpi_case ${L}pe $lo 2 stdout $flag -K $K "$idx" "$D/r1.fq.gz" "$D/r2.fq.gz"
    say "== $L: other inputs and options"
    mpi_case ${L}se   $hi 2 direct $flag -K $K "$idx" "$D/se.fq.gz"
    mpi_case ${L}se   $lo 2 funnel $flag -K $K "$idx" "$D/se.fq.gz"
    mpi_case ${L}il   $hi 2 direct $flag -K $K -p "$idx" "$D/interleaved.fq.gz"
    mpi_case ${L}il   $lo 2 funnel $flag -K $K -p "$idx" "$D/interleaved.fq.gz"
    mpi_case ${L}peCR $hi 2 direct $flag -K $K -C -R '@RG\tID:x\tSM:y' "$idx" "$D/r1.fq.gz" "$D/r2.fq.gz"
    mpi_case ${L}peI  $lo 2 direct $flag -K $K -I 400,50 "$idx" "$D/r1.fq.gz" "$D/r2.fq.gz"
    mpi_case ${L}defK $lo 4 direct $flag "$idx" "$D/r1.fq.gz" "$D/r2.fq.gz"
}

run_suite "$D/ref" "" "" "1 2 3 4"

say "== uncompressed input (every rank reads its batches from the files), input from a pipe"
zcat "$D/r1.fq.gz" > "$OUT/r1.fq"; zcat "$D/r2.fq.gz" > "$OUT/r2.fq"; zcat "$D/se.fq.gz" > "$OUT/se.fq"
for np in 2 3 4; do mpi_case pe $np 2 direct -K $K "$D/ref" "$OUT/r1.fq" "$OUT/r2.fq"; done
grep -q "every rank reads its batches from the read files" "$OUT/mpi_pe_np4_direct.log" \
    && ok "plain FASTQ was read by the ranks" || bad "plain FASTQ was not read by the ranks"
mpi_case pe   3 2 funnel -K $K "$D/ref" "$OUT/r1.fq" "$OUT/r2.fq"
mpi_case se   3 2 direct -K $K "$D/ref" "$OUT/se.fq"
mpi_case peCR 3 2 direct -K $K -C -R '@RG\tID:x\tSM:y' "$D/ref" "$OUT/r1.fq" "$OUT/r2.fq"
mpi_case defK 2 4 direct "$D/ref" "$OUT/r1.fq" "$OUT/r2.fq"
BWA_MEM2_MPI_SCAN=0 mpi_case pe 3 2 direct -K $K "$D/ref" "$OUT/r1.fq" "$OUT/r2.fq"
# Windows line ends and no line end at the end of the file
sed 's/$/\r/' "$OUT/r1.fq" | head -c -2 > "$OUT/r1crlf.fq"; sed 's/$/\r/' "$OUT/r2.fq" | head -c -2 > "$OUT/r2crlf.fq"
mpi_case pe 3 2 direct -K $K "$D/ref" "$OUT/r1crlf.fq" "$OUT/r2crlf.fq"
# second file shorter than the first: same result as the serial program
head -n 400000 "$OUT/r2.fq" > "$OUT/r2short.fq"
reference peshort 8 -K $K "$D/ref" "$OUT/r1.fq" "$OUT/r2short.fq"
mpi_case peshort 3 2 direct -K $K "$D/ref" "$OUT/r1.fq" "$OUT/r2short.fq"
mpi_case il 2 2 direct -K $K -p "$D/ref" "<zcat $D/interleaved.fq.gz"
# compressed and piped FASTQ: rank 0 inflates and sends text, the ranks parse it
mpi_case pe 4 2 direct -K $K "$D/ref" "$D/r1.fq.gz" "$D/r2.fq.gz"
grep -q "rank 0 inflates and sends the text" "$OUT/mpi_pe_np4_direct.log" \
    && ok "compressed FASTQ was parsed by the ranks" || bad "compressed FASTQ was not parsed by the ranks"
mpi_case pe 3 2 direct -K $K "$D/ref" "<zcat $D/r1.fq.gz" "<zcat $D/r2.fq.gz"
BWA_MEM2_MPI_SCAN=0 mpi_case pe 3 2 direct -K $K "$D/ref" "$D/r1.fq.gz" "$D/r2.fq.gz"
# BGZF (bgzip) files: every rank inflates and reads its own batches
if [ -s "$D/r1.bgzf.fq.gz" ]; then
    for np in 2 4; do mpi_case pe $np 2 direct -K $K "$D/ref" "$D/r1.bgzf.fq.gz" "$D/r2.bgzf.fq.gz"; done
    grep -q "from the read files (BGZF)" "$OUT/mpi_pe_np4_direct.log" \
        && ok "BGZF was read by the ranks" || bad "BGZF was not read by the ranks"
    mpi_case pe 3 2 funnel -K $K "$D/ref" "$D/r1.bgzf.fq.gz" "$D/r2.bgzf.fq.gz"
    mpi_case se 3 2 direct -K $K "$D/ref" "$D/se.bgzf.fq.gz"
    # small blocks of different sizes in the two files, one inflate thread, mixed with a plain file
    mpi_case pe 3 2 direct -K $K "$D/ref" "$D/r1.bgzf_small.fq.gz" "$D/r2.bgzf_small.fq.gz"
    BWA_MEM2_MPI_INFLATE_THREADS=1 mpi_case pe 3 2 direct -K $K "$D/ref" "$D/r1.bgzf.fq.gz" "$D/r2.bgzf_small.fq.gz"
    mpi_case pe 3 2 direct -K $K "$D/ref" "$OUT/r1.fq" "$D/r2.bgzf.fq.gz"
    BWA_MEM2_MPI_SCAN=0 mpi_case pe 3 2 direct -K $K "$D/ref" "$D/r1.bgzf.fq.gz" "$D/r2.bgzf.fq.gz"
    head -c 30000000 "$D/r1.bgzf.fq.gz" > "$OUT/trunc.bgzf.fq.gz"
    must_fail "cut off BGZF input" $MPIRUN -np 3 "$MPIBIN" mem -t 2 -K $K -o "$OUT/x.sam" "$D/ref" "$OUT/trunc.bgzf.fq.gz"
    rm -f "$OUT/trunc.bgzf.fq.gz"
else
    say "(no BGZF test files; create them with test/make_bgzf.py)"
fi
# index files (bwa-mem2 fqidx): ordinary gzip read by every rank; batch borders found from the index
I="$OUT/idx"; mkdir -p "$I"
cp "$D/r1.fq.gz" "$I/i1.fq.gz"; cp "$D/r2.fq.gz" "$I/i2.fq.gz"; cp "$D/se.fq.gz" "$I/ise.fq.gz"
cat "$D/r1.fq.gz" "$D/r1.fq.gz" > "$I/m1.fq.gz"; cat "$D/r2.fq.gz" "$D/r2.fq.gz" > "$I/m2.fq.gz"   # two gzip members
cp "$OUT/r1.fq" "$I/p1.fq"; cp "$OUT/r2.fq" "$I/p2.fq"
if "$MPIBIN" fqidx -n 5000 "$I/i1.fq.gz" "$I/i2.fq.gz" "$I/ise.fq.gz" "$I/m1.fq.gz" "$I/m2.fq.gz" 2> "$OUT/fqidx.log"
then ok "fqidx on gzip files"; else bad "fqidx on gzip files (see $OUT/fqidx.log)"; fi
for np in 2 4; do mpi_case pe $np 2 direct -K $K "$D/ref" "$I/i1.fq.gz" "$I/i2.fq.gz"; done
grep -q "gzip with index" "$OUT/mpi_pe_np4_direct.log" && grep -q "index of the read files: used" "$OUT/mpi_pe_np4_direct.log" \
    && ok "indexed gzip was read by the ranks" || bad "indexed gzip was not read by the ranks"
mpi_case se   3 2 direct -K $K "$D/ref" "$I/ise.fq.gz"
mpi_case defK 2 4 direct "$D/ref" "$I/i1.fq.gz" "$I/i2.fq.gz"
reference pemm 8 -K $K "$D/ref" "$I/m1.fq.gz" "$I/m2.fq.gz"
mpi_case pemm 3 2 direct -K $K "$D/ref" "$I/m1.fq.gz" "$I/m2.fq.gz"
# an index made with another spacing for the second file: no jumping, same result
"$MPIBIN" fqidx -n 777 "$I/i2.fq.gz" 2>> "$OUT/fqidx.log"
mpi_case pe 3 2 direct -K $K "$D/ref" "$I/i1.fq.gz" "$I/i2.fq.gz"
# a stale index (file changed afterwards) is not used
touch -d "2001-01-01" "$I/i1.fq.gz"
mpi_case pe 3 2 direct -K $K "$D/ref" "$I/i1.fq.gz" "$I/i2.fq.gz"
grep -q "rank 0 inflates and sends the text" "$OUT/mpi_pe_np3_direct.log" && ok "stale index ignored" || bad "stale index was used"
# indexes of plain and BGZF files: used to find the batch borders
"$MPIBIN" fqidx -n 5000 "$I/p1.fq" "$I/p2.fq" 2>> "$OUT/fqidx.log"
mpi_case pe 3 2 direct -K $K "$D/ref" "$I/p1.fq" "$I/p2.fq"
grep -q "index of the read files: used" "$OUT/mpi_pe_np3_direct.log" && ok "index of plain files used" || bad "index of plain files not used"
if [ -s "$D/r1.bgzf.fq.gz" ]; then
    cp "$D/r1.bgzf.fq.gz" "$I/b1.fq.gz"; cp "$D/r2.bgzf_small.fq.gz" "$I/b2.fq.gz"
    "$MPIBIN" fqidx -n 5000 "$I/b1.fq.gz" "$I/b2.fq.gz" 2>> "$OUT/fqidx.log"
    mpi_case pe 4 2 direct -K $K "$D/ref" "$I/b1.fq.gz" "$I/b2.fq.gz"
    grep -q "index of the read files: used" "$OUT/mpi_pe_np4_direct.log" && ok "index of BGZF files used" || bad "index of BGZF files not used"
fi
( cd "$I" && rm -f i1.fq.gz i2.fq.gz ise.fq.gz m1.fq.gz m2.fq.gz p1.fq p2.fq b1.fq.gz b2.fq.gz ./*.bwi )
# FASTA reads: parsed by rank 0 as before
awk 'NR % 4 == 1 {print ">" substr($0, 2)} NR % 4 == 2' "$OUT/se.fq" > "$OUT/se.fa"
reference sefa 8 -K $K "$D/ref" "$OUT/se.fa"
mpi_case sefa 3 2 direct -K $K "$D/ref" "$OUT/se.fa"
rm -f "$OUT/se.fa"
awk 'NR % 4 == 2 && NR > 4000 && NR < 4010 {print substr($0, 1, 50); print substr($0, 51); next} {print}' "$OUT/se.fq" > "$OUT/wrapped.fq"
must_fail "plain FASTQ with wrapped lines" $MPIRUN -np 3 "$MPIBIN" mem -t 2 -K $K -o "$OUT/x.sam" "$D/ref" "$OUT/wrapped.fq"
rm -f "$OUT"/*.fq

say "== output spill to the fast location, and back-pressure without it"
FAST="$OUT/fast"; rm -rf "$FAST"; mkdir -p "$FAST"
export BWA_MEM2_OUTBUF_MB=1
BWA_MEM2_FAST_DIR="$FAST" mpi_case pe 3 2 direct -K $K "$D/ref" "$D/r1.fq.gz" "$D/r2.fq.gz"
spilled=$(awk '/spilled_GB/{h=1; next} h && /bwa-mem2-mpi\] +[0-9]+ /{s += $NF} END{print (s > 0) ? "yes" : "no"}' "$OUT/mpi_pe_np3_direct.log")
[ "$spilled" = yes ] && ok "spill file was used" || bad "spill file was not used"
[ -z "$(ls -A "$FAST")" ] && ok "fast location is empty afterwards" || bad "files left in the fast location"
mpi_case pe 3 2 direct -K $K "$D/ref" "$D/r1.fq.gz" "$D/r2.fq.gz"
unset BWA_MEM2_OUTBUF_MB

say "== messages sent in several pieces"
BWA_MEM2_MPI_PIECE_BYTES=100000 mpi_case pe 3 2 direct -K $K "$D/ref" "$D/r1.fq.gz" "$D/r2.fq.gz"
BWA_MEM2_MPI_PIECE_BYTES=100000 mpi_case pe 3 2 funnel -K $K "$D/ref" "$D/r1.fq.gz" "$D/r2.fq.gz"

say "== failures must end the whole job"
must_fail "missing index" $MPIRUN -np 3 "$MPIBIN" mem -t 2 -o "$OUT/x.sam" "$D/no_such_index" "$D/se.fq.gz"
must_fail "missing read file" $MPIRUN -np 3 "$MPIBIN" mem -t 2 -o "$OUT/x.sam" "$D/ref" "$D/no_such_reads.fq.gz"
head -c 20000000 "$D/r1.fq.gz" > "$OUT/trunc.fq.gz"
must_fail "truncated gzip input" $MPIRUN -np 3 "$MPIBIN" mem -t 2 -K $K -o "$OUT/x.sam" "$D/ref" "$OUT/trunc.fq.gz"
must_fail "output directory does not exist" $MPIRUN -np 3 "$MPIBIN" mem -t 2 -o "$OUT/no_such_dir/x.sam" "$D/ref" "$D/se.fq.gz"
must_fail "fast location does not exist" env BWA_MEM2_FAST_DIR="$OUT/no_such_dir" $MPIRUN -np 3 "$MPIBIN" mem -t 2 -K $K -o "$OUT/x.sam" "$D/ref" "$D/se.fq.gz"
# -o on storage that the other ranks do not share: ranks > 0 get a private,
# empty file system over the output directory (needs root and unshare)
if [ "$(id -u)" = 0 ] && unshare -m true 2> /dev/null; then
    mkdir -p "$OUT/private"
    cat > "$OUT/private_out.sh" <<EOF
#!/bin/bash
if [ "\${OMPI_COMM_WORLD_RANK:-0}" != 0 ]; then
    exec unshare -m sh -c 'mount -t tmpfs none "$OUT/private" && exec "\$0" "\$@"' "$MPIBIN" "\$@"
fi
exec "$MPIBIN" "\$@"
EOF
    chmod +x "$OUT/private_out.sh"
    must_fail "-o not on shared storage" $MPIRUN -np 3 "$OUT/private_out.sh" mem -t 2 -K $K -o "$OUT/private/x.sam" "$D/ref" "$D/se.fq.gz"
    grep -q 'storage that all nodes share' "$OUT/fail.log" && ok "the reason is reported" || bad "no clear message for unshared -o"
else
    say "  skip  -o not on shared storage (needs root and unshare)"
fi
rm -f "$OUT/x.sam" "$OUT/trunc.fq.gz"

if [ "${ERT:-0}" = 1 ]; then
    if [ ! -s "$D/ref.ert.kmer.table" ] && [ ! -s "$D/ref.kmer_table" ]; then
        say "building the ERT index (8 GB k-mer table)"
        "$SERIAL" index -a ert -t 8 -p "$D/ref" "$D/ref.fa" > "$OUT/index_ert.log" 2>&1 || { say "ERT index failed"; exit 2; }
    fi
    run_suite "$D/ref" "-Z" "ert_" "1 2"
fi

say
say "passed: $pass   failed: $fail"
[ $fail -eq 0 ]
