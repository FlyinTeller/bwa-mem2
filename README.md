### BWA-Mich

BWA-Mich builds upon BWA-MEM2 and includes performance improvements to the seeding and mate-rescue steps. 
It uses the Enumerated Radix Tree (ERT) index which is ~60 GB for the human genome.
BWA-Mich produces identical results as BWA-MEM2 and is 1.2-1.4x faster. 

## Getting Started
```sh
# Compile from source
git clone --recursive https://github.com/arun-sub/bwa-mem2.git ert
cd ert

# To find out vectorization features supported in your machine
cat /proc/cpuinfo

# If AVX512BW (512-bit SIMD) is supported
make clean
make -j<num_threads> arch=avx512

# If AVX2 (256-bit SIMD) is supported
make clean
make -j<num_threads> arch=avx2

# If SSE4.1 (128-bit SIMD) is supported (default)
make -j<num_threads>

# Build index (Takes ~2 hr for human genome with 56 threads. 1 hr for BWT, 1 hr for ERT)
./bwa-mem2 index -a ert -t <num_threads> -p <index prefix> <input.fasta>

# Perform alignment (please specify the path prefix to the ERT index with -Z option)
./bwa-mem2 mem -Y -K 100000000 -t <num_threads> -Z <index prefix> <input_1.fastq> <input_2.fastq> -o <output_ert.sam>

# To verify output with BWA-MEM
git clone https://github.com/lh3/bwa.git
cd bwa
make

# Perform alignment
./bwa mem -Y -K 100000000 -t <num_threads> <index prefix> <input_1.fastq> <input_2.fastq> -o <output_mem.sam>

# Compare output SAM files
diff <output_mem.sam> <output_ert.sam>

# To diff large SAM files use https://github.com/unhammer/diff-large-files

```

## Mapping on several nodes with MPI

`bwa-mem2-mpi mem` spreads one mapping run over several nodes. It takes the same
arguments as `bwa-mem2 mem` and, with the same batch size, writes byte-identical
output (same order, same alignments).

```sh
# Build (needs an MPI compiler wrapper; tested with Open MPI 5.0.6 / 5.0.10 and GCC 13.5 / 14.2 / 15.3)
make clean
make -j USE_MPI=1            # all SIMD variants plus the launcher bwa-mem2-mpi
# or: make -j USE_MPI=1 arch=avx2      (MPICXX=<wrapper> selects another compiler wrapper)

# Slurm: one MPI rank per node, all cores of the node as threads of that rank
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
export BWA_MEM2_FAST_DIR=$TMPDIR     # optional: node-local NVMe or RAM disk
srun --cpus-per-task=$SLURM_CPUS_PER_TASK bwa-mem2-mpi mem -t $SLURM_CPUS_PER_TASK \
     -K 100000000 [-Z] -o /shared/storage/out.sam ref.fa r1.fq.gz r2.fq.gz
```

How it works

- Rank 0 reads the input exactly like `bwa-mem2 mem` and hands whole batches of
  reads to the ranks; every rank (rank 0 included) maps with its own `-t` threads.
- With `-o FILE`, every rank writes its batches straight into `FILE`, at offsets
  that rank 0 assigns, so no SAM text travels between nodes. `FILE` must be on
  storage that all nodes share.
- If finished batches pile up on a rank (more than `BWA_MEM2_OUTBUF_MB`, default
  4096, waiting to be written), they are parked in a file under
  `BWA_MEM2_FAST_DIR` until their turn comes. Without that variable the rank
  pauses mapping instead. Nothing is left in that directory.
- If `-o` is not a regular file (a named pipe, for example), the ranks send their
  SAM text to rank 0, which writes it in order. To feed another program, use a
  named pipe on the node of rank 0:
  `mkfifo p; samtools sort -o out.bam p & srun ... bwa-mem2-mpi mem ... -o p ...; wait`.
  Do not send the SAM output through standard output of `mpirun`/`srun`: launchers
  are not made for that amount of data, and Open MPI's `mpirun` was seen to lose
  part of it.
- A summary at the end of the run (on standard error) shows, per rank, the time
  spent mapping, waiting for input and waiting for output, and the read rate of
  rank 0. It tells whether input, mapping or output limited the run.

Things to know

- Identical output needs the same batch size as the run you compare with: the
  same `-K`, or the same `-t` if `-K` is not given (the default batch size is
  10 Mbp times `-t`). A fixed `-K` such as 100000000 is recommended: it also
  spreads the work more evenly than the very large default batches.
- Every rank loads its own copy of the index: for the human genome about 17 GB
  with the FM index and about 66 GB with the ERT index (`-Z`), plus about
  0.45 GB per thread.
- Rank 0 reads and decompresses all input. Each input file is decompressed in a
  thread of its own (also in the plain `bwa-mem2`; `-1` switches that off), but
  with many large nodes the input can still become the limit; the summary shows
  it as waiting-for-input time on the ranks.
- An error on any rank ends the whole job.
- The plain build (`make` without `USE_MPI`) contains no MPI code.

`test/run_mpi_tests.sh` compares the MPI build with the plain one on generated
data, `test/docker/` reproduces the tested compiler/MPI stacks, and
`test/bench/` holds a cluster benchmark (1, 2 and 4 nodes, human genome).

## Notes

* BWA-Mich requires atleast 70 GB RAM. For WGS runs on human genome (>32 threads), it is recommended to have 128-192 GB RAM.

## Performance Results

* Evaluation performed on 25 publicly available whole human genome paired-end datasets from Illumina Platinum Genomes, Illumina BaseSpaceHub and 1000 Genomes Project-Phase3.
* Human reference genome was downloaded from [here](https://storage.googleapis.com/genomics-public-data/references/hg38/v0/Homo_sapiens_assembly38.fasta).

<p align="center">
<img src="https://github.com/arun-sub/bwa-mem2/blob/master/images/BWA-MEM2-ERT-Performance.png" height="400"/a></br>
</p>

## Citation

If you use BWA-Mich, please cite the following [paper](https://biorxiv.org/cgi/content/short/2020.03.23.003897v1):

> **Arun Subramaniyan, Jack Wadden, Kush Goliya, Nathan Ozog, Xiao Wu, Satish Narayanasamy, David Blaauw, Reetuparna Das. *Accelerating Maximal-Exact-Match Seeding with Enumerated Radix Trees.* https://doi.org/10.1101/2020.03.23.003897 (biorxiv). ISCA'2021 (to appear)**

