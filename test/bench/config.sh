# Settings for the cluster benchmark. Edit, then see README.md in this directory.
# All scripts source this file.

# Directory on CENTRAL storage (visible from all nodes) for data, indexes and output.
# Needs roughly 250 GB plus about 250 GB per SAM file that is kept.
BENCH_DIR=${BENCH_DIR:-/path/to/central/storage/bwa-mem2-bench}

# FAST node-local directory (NVMe or RAM disk). Evaluated on the compute nodes,
# so variables like $TMPDIR may be used with single quotes.
FAST_DIR=${FAST_DIR:-'$TMPDIR'}

# Directory with the built binaries bwa-mem2 and bwa-mem2-mpi (and their SIMD variants).
BWA_DIR=${BWA_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}

# Modules that provide the compiler runtime and MPI the binaries were built with.
MODULES=${MODULES:-"gcc/14.2.0 openmpi/5.0.6"}

# Slurm
PARTITION=${PARTITION:-}          # empty = default partition
ACCOUNT=${ACCOUNT:-}              # empty = default account
THREADS=${THREADS:-192}           # threads per node (-t and --cpus-per-task)
TIME_MAP=${TIME_MAP:-08:00:00}
TIME_INDEX=${TIME_INDEX:-12:00:00}
MEM_PER_NODE=${MEM_PER_NODE:-0}   # 0 = all memory of the node

# Batch size in bases. The same value for all runs makes their output identical.
K=${K:-100000000}

# Data: GIAB sample, Illumina NovaSeq PCR-free 2x151 bp, from the public
# bucket "brain-genomics-public". Coverage: 20x, 30x, 40x or 50x.
SAMPLE=${SAMPLE:-HG002}
COVERAGE=${COVERAGE:-30x}
READS_URL=https://storage.googleapis.com/brain-genomics-public/research/sequencing/fastq/novaseq/wgs_pcr_free/$COVERAGE
REF_URL=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz

# Keep the SAM files after their checksum has been taken? (0 = delete)
KEEP_SAM=${KEEP_SAM:-0}

# How to start the MPI binary: one rank per node, not bound to a subset of the
# cores (the rank uses all hardware threads of its node). Evaluated in the job.
#   srun:   'srun --cpus-per-task=$THREADS --cpu-bind=none'
#   mpirun: 'mpirun -np $SLURM_JOB_NUM_NODES --map-by ppr:1:node --bind-to none'
LAUNCH=${LAUNCH:-'srun --cpus-per-task=$THREADS --cpu-bind=none'}

# Extra sbatch options for all jobs, e.g. "--constraint=ssd"
SBATCH_EXTRA=${SBATCH_EXTRA:-}

# Proxy for downloads from compute nodes, if they need one (else empty)
DOWNLOAD_PROXY=${DOWNLOAD_PROXY:-}

# Site settings can be kept out of this file in config.local.sh next to it.
if [ -r "$(dirname "${BASH_SOURCE[0]}")/config.local.sh" ]; then
    source "$(dirname "${BASH_SOURCE[0]}")/config.local.sh"
fi

# ---- derived, no need to edit ----
REF=$BENCH_DIR/ref/GRCh38_no_alt.fna
R1_GZ=$BENCH_DIR/reads/$SAMPLE.$COVERAGE.R1.fastq.gz
R2_GZ=$BENCH_DIR/reads/$SAMPLE.$COVERAGE.R2.fastq.gz
R1_PLAIN=$BENCH_DIR/reads/$SAMPLE.$COVERAGE.R1.fastq
R2_PLAIN=$BENCH_DIR/reads/$SAMPLE.$COVERAGE.R2.fastq
SBATCH_COMMON="${PARTITION:+--partition=$PARTITION} ${ACCOUNT:+--account=$ACCOUNT} $SBATCH_EXTRA"
