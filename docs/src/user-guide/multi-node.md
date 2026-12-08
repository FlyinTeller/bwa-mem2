# Running on several nodes (MPI)

A build with `USE_MPI=1` can run one `mem` job on several nodes of a cluster.
The SAM it writes is the one a single process writes for the same options,
byte for byte apart from `@PG`.

This is an opt-in build flavour for Linux. The default build contains no MPI
code and needs no MPI library.

## Building

```bash
make USE_MPI=1
```

The compiler stays the one the build would use anyway; only the include and
link flags of the MPI library are taken from its compiler wrapper (`mpicxx`,
or the one named by `MPICXX`), with Open MPI's `--showme`. For a library whose
wrapper has no `--showme`, pass `MPI_CFLAGS` and `MPI_LIBS` yourself.

`bwa-mem3 version` prints an `MPI:` line in such a build. Started without a
launcher, or on one rank, the binary behaves like the default build.

## Running

Start one rank per node and give every rank the node's threads:

```bash
mpirun -np 4 --map-by ppr:1:node --bind-to none \
    bwa-mem3 mem -t 96 -o out.sam ref.fa reads_1.fq.gz reads_2.fq.gz
```

- **One rank per node.** Every rank loads its own copy of the index, so
  several ranks on a node multiply the memory without mapping faster.
- **`-o` on shared storage.** Every rank writes its part of the output
  straight into the file, so the path must name the same file on all nodes.
  Without `-o` (or with a pipe) the SAM text travels to the first rank
  instead, which costs time and is not what launchers are built for.
- **The index and the read files must be readable on every node.**
- **`-K`.** As in a single process the output depends on the cohort size, so
  compare runs with the same `-t` or pass `-K`.

## How the input is shared out

The first rank finds the cohort borders and hands whole cohorts to the ranks.
What a rank reads itself depends on the read files:

| Read files | Who reads them |
|---|---|
| plain FASTQ | every rank reads its cohorts from the files |
| BGZF (`bgzip`) | every rank reads and inflates its cohorts from the files |
| ordinary gzip, pipes | the first rank reads and inflates, and sends text |

Ordinary gzip can only be inflated front to back, by one process; with many
nodes this becomes the limit. Compress read files with `bgzip` (they stay
valid `.gz` files) to avoid it. `htsfile reads.fq.gz` tells the two apart.

The run summary on standard error shows which path was taken and, per rank,
the cohorts and reads it mapped and where it waited.

## What does not run on several ranks yet

These stop with a message when the job has more than one rank:

- `--bam` and `--meth`;
- FASTA reads;
- `--fast` or `--extend-mate-concordant` without `-I`, because the insert
  size estimate they use is carried from one cohort to the next;
- `--legacy-reader`.

## Environment variables

| Variable | Meaning |
|---|---|
| `BWA_MEM3_MPI_SPILL_DIR` | Directory on fast node-local storage. Output that waits for its place in the file beyond the memory cap is parked there. |
| `BWA_MEM3_MPI_OUTBUF_MB` | Memory cap per rank for output that waits for its place in the file [4096]. |
| `BWA_MEM3_MPI_INFLATE_THREADS` | BGZF: threads per read file that inflate for the border search on the first rank; every rank uses half as many per file for its own cohorts [8]. |
| `BWA_MEM3_MPI_SEND_TEXT` | `1`: the first rank sends the text of the reads although the files could be read by every rank (for read files that only the first node can see). |
| `BWA_MEM3_MPI_ONE_RANK` | `1`: also a job of one rank reads and writes through the layer (separate threads read and inflate the input). |
| `BWA_MEM3_MPI_PIECE_BYTES` | Largest piece of one message, for testing. |
