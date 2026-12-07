# Cluster benchmark for the MPI build

Compares the throughput of `bwa-mem2-mpi mem` on 1, 2 and 4 nodes with the plain
`bwa-mem2` on one node, for the FM index and the ERT index, on a human
whole-genome data set (GRCh38, GIAB HG002, NovaSeq 2x151 bp, 30x: about
52 GB of gzip input).

1. Build both binaries with the modules you will run with:
   `make clean; make -j multi` and `make clean; make -j USE_MPI=1 multi`.
2. Edit `config.sh` (or put the settings in `config.local.sh`): `BENCH_DIR`
   (central storage), `FAST_DIR` (node-local), `MODULES`, `PARTITION`, `THREADS`, `LAUNCH`.
3. Optional: `sbatch smoke.sbatch` (see its header) checks launcher, fast
   location and identical output on two nodes with generated data in minutes.
4. `./submit_all.sh` submits the download job, the index job and, after them, all mapping runs:
   per index type and repetition, plain on 1 node, MPI on 1, 2 and 4 nodes
   (gzip input, fast location set), and on 4 nodes also uncompressed input and
   a run without the fast location.
5. When the jobs are done: `./collect.sh > results.csv`.

What to look at in `results.csv`:

- `reads_per_s` across node counts is the scaling result.
- `md5` must be the same for all runs of one index type: the output is
  identical for 1, 2 and 4 nodes and for the plain binary.
- `idle_s_sum` high means ranks waited for input (rank 0 cannot read faster);
  `reader_wait_s` high means mapping is the limit; `outwait_s_sum` high means
  output is the limit.

Memory: the ERT runs need about 66 GB for the index plus about 0.45 GB per
thread on every node. Drop them with `MODES=fm ./submit_all.sh` if the nodes
are smaller.
