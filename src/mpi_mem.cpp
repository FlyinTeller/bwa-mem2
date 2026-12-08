/*************************************************************************************
                           The MIT License

   MPI driver for "bwa-mem2 mem".

   Design
   ------
   One MPI rank per node; every rank maps with its own -t threads.

   Input:  rank 0 reads the read files exactly like the serial program (same
           batch boundaries) and hands whole batches to the ranks, each tagged
           with its batch number k and with the number of reads that precede
           it in the input. Rank 0 maps batches as well.

   Output, direct mode (-o names a regular file, which must be visible from
           all nodes): every rank writes the SAM text of its batches straight
           into the output file. A rank reports only the size of a finished
           batch to rank 0; rank 0 answers with the file offset once the sizes
           of all earlier batches are known. The result is one file in input
           order. If finished batches pile up on a rank, they are parked in a
           file under $BWA_MEM2_FAST_DIR (node-local disk), if that is set.
           Ranks other than 0 write only whole 1 MiB blocks of the file;
           the few bytes of a batch outside of these (its edges) are sent to
           rank 0 and written there, so that no two nodes ever write into
           the same page (needed for NFS, harmless elsewhere).

   Output, funnel mode (stdout or a pipe): ranks send their SAM text to
           rank 0, which writes the batches in order.

   With the same batch size (-K, or the same -t when -K is not given) the
   output is byte-identical to that of the serial program.

   Only the main thread of a rank calls MPI (MPI_THREAD_FUNNELED).
*****************************************************************************************/

#ifdef USE_MPI

#define OMPI_SKIP_MPICXX 1
#define MPICH_SKIP_MPICXX 1
#include <mpi.h>

#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <errno.h>
#include <signal.h>
#include <fcntl.h>
#include <unistd.h>
#include <time.h>
#include <pthread.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <deque>
#include <list>
#include <map>
#include <vector>
#include <string>

#include <zlib.h>
#include "mpi_mem.h"
#include "memseq.h"
#include "readsrc.h"

/* Largest piece of one MPI message, in bytes (MPI counts are int). Larger
 * messages are sent in several pieces. BWA_MEM2_MPI_PIECE_BYTES (read on
 * rank 0) overrides it; that is meant for testing the multi-piece path. */
#define MPI_MEM_PIECE_BYTES (1LL << 30)

#define MAX_HELD      2   /* batches a rank may hold: one in work, one queued */
#define SPILL_IO_BUF  (16 << 20)

enum { TAG_BATCH_HDR = 1, TAG_BATCH_DATA, TAG_DONE, TAG_SIZE, TAG_OFFSET, TAG_EDGE, TAG_RANGE, TAG_RAW_HDR, TAG_RAW_DATA,
       TAG_SAM_HDR, TAG_SAM_DATA, TAG_STATS };
enum { OUT_FUNNEL = 0, OUT_DIRECT = 1 };

static int g_rank = 0, g_size = 1;
static int64_t g_piece = MPI_MEM_PIECE_BYTES;
static volatile int g_inited = 0, g_finalized = 0;

/************************* start-up, shut-down, errors *************************/

static double now_sec(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static void mpi_die(const char *fmt, ...)
{
    va_list ap;
    fprintf(stderr, "[bwa-mem2-mpi rank %d] ERROR: ", g_rank);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fprintf(stderr, "\n");
    fflush(stderr);
    g_finalized = 1; /* keep the atexit handler quiet */
    MPI_Abort(MPI_COMM_WORLD, 1);
    abort();
}

/* The program has many exit() calls on errors. Without this, the other ranks
 * would wait forever for a rank that has left. */
static void abort_job_at_exit(void)
{
    if (g_inited && !g_finalized) {
        g_finalized = 1;
        fprintf(stderr, "[bwa-mem2-mpi rank %d] exiting before the run is complete; "
                "aborting the MPI job.\n", g_rank);
        fflush(stderr);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

static void abort_job_on_signal(int sig)
{
    signal(sig, SIG_DFL);
    if (g_inited && !g_finalized) {
        static const char msg[] = "[bwa-mem2-mpi] fatal signal; aborting the MPI job.\n";
        ssize_t r = write(2, msg, sizeof(msg) - 1);
        (void) r;
        g_finalized = 1;
        alarm(10); /* in case MPI_Abort cannot complete from here */
        MPI_Abort(MPI_COMM_WORLD, 128 + sig);
    }
    raise(sig);
}

void mpi_mem_init(int *argc, char ***argv)
{
    int provided = 0;
    MPI_Init_thread(argc, argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &g_size);
    g_inited = 1;
    atexit(abort_job_at_exit);
    signal(SIGABRT, abort_job_on_signal);
    signal(SIGSEGV, abort_job_on_signal);
    signal(SIGBUS,  abort_job_on_signal);
    signal(SIGFPE,  abort_job_on_signal);
    if (provided < MPI_THREAD_FUNNELED && g_rank == 0)
        fprintf(stderr, "[bwa-mem2-mpi] warning: the MPI library does not report support "
                "for threads (MPI_THREAD_FUNNELED).\n");
}

void mpi_mem_finalize(void)
{
    if (g_inited && !g_finalized) {
        g_finalized = 1;
        MPI_Finalize();
    }
}

int mpi_mem_rank(void) { return g_rank; }
int mpi_mem_size(void) { return g_size; }

/************************* messages larger than 2 GB *************************/

/* A blob is sent as a header of four int64 {k, n_processed, n_seqs, nbytes}
 * followed by the data in pieces of at most g_piece bytes. */

struct Outgoing {
    int64_t hdr[4];
    char *buf;
    std::vector<MPI_Request> reqs;
};

static Outgoing *isend_blob(int dest, int tag_hdr, int tag_data, int64_t k,
                            int64_t n_processed, int64_t n_seqs, char *buf, int64_t nbytes)
{
    Outgoing *o = new Outgoing;
    o->hdr[0] = k; o->hdr[1] = n_processed; o->hdr[2] = n_seqs; o->hdr[3] = nbytes;
    o->buf = buf;
    MPI_Request r;
    MPI_Isend(o->hdr, 4, MPI_INT64_T, dest, tag_hdr, MPI_COMM_WORLD, &r);
    o->reqs.push_back(r);
    for (int64_t off = 0; off < nbytes; off += g_piece) {
        int64_t n = nbytes - off < g_piece ? nbytes - off : g_piece;
        MPI_Isend(buf + off, (int) n, MPI_BYTE, dest, tag_data, MPI_COMM_WORLD, &r);
        o->reqs.push_back(r);
    }
    return o;
}

static void send_blob(int dest, int tag_hdr, int tag_data, int64_t k,
                      int64_t n_processed, int64_t n_seqs, const char *buf, int64_t nbytes)
{
    int64_t hdr[4] = { k, n_processed, n_seqs, nbytes };
    MPI_Send(hdr, 4, MPI_INT64_T, dest, tag_hdr, MPI_COMM_WORLD);
    for (int64_t off = 0; off < nbytes; off += g_piece) {
        int64_t n = nbytes - off < g_piece ? nbytes - off : g_piece;
        MPI_Send(buf + off, (int) n, MPI_BYTE, dest, tag_data, MPI_COMM_WORLD);
    }
}

static char *recv_blob(int src, int tag_hdr, int tag_data, int64_t hdr[4])
{
    MPI_Recv(hdr, 4, MPI_INT64_T, src, tag_hdr, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    int64_t nbytes = hdr[3];
    char *buf = (char *) malloc(nbytes > 0 ? nbytes : 1);
    if (buf == NULL) mpi_die("out of memory receiving %ld bytes", (long) nbytes);
    for (int64_t off = 0; off < nbytes; off += g_piece) {
        int64_t n = nbytes - off < g_piece ? nbytes - off : g_piece;
        MPI_Recv(buf + off, (int) n, MPI_BYTE, src, tag_data, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }
    return buf;
}

/************************* batches on the wire *************************/

static inline size_t slen0(const char *s) { return s ? strlen(s) : 0; }

/* Layout: n x {int32 l_seq, int32 id}, then per read the NUL-terminated strings
 * name, comment, seq, qual. A missing comment or qual is sent as "". */
static char *pack_batch(const bseq1_t *seqs, int n, int64_t *nbytes)
{
    int64_t size = (int64_t) n * 2 * sizeof(int32_t);
    for (int i = 0; i < n; ++i)
        size += slen0(seqs[i].name) + slen0(seqs[i].comment)
              + slen0(seqs[i].seq) + slen0(seqs[i].qual) + 4;
    char *buf = (char *) malloc(size > 0 ? size : 1);
    if (buf == NULL) mpi_die("out of memory packing a batch of %ld bytes", (long) size);
    int32_t *meta = (int32_t *) buf;
    char *p = buf + (int64_t) n * 2 * sizeof(int32_t);
    for (int i = 0; i < n; ++i) {
        meta[2*i] = seqs[i].l_seq;
        meta[2*i + 1] = seqs[i].id;
        const char *f[4] = { seqs[i].name, seqs[i].comment, seqs[i].seq, seqs[i].qual };
        for (int j = 0; j < 4; ++j) {
            size_t l = slen0(f[j]);
            if (l) memcpy(p, f[j], l);
            p[l] = 0;
            p += l + 1;
        }
    }
    *nbytes = size;
    return buf;
}

static char *dup_field(const char *p, size_t l, int keep_empty)
{
    if (l == 0 && !keep_empty) return NULL;
    char *s = (char *) malloc(l + 1);
    if (s == NULL) mpi_die("out of memory unpacking a batch");
    memcpy(s, p, l + 1);
    return s;
}

static bseq1_t *unpack_batch(const char *buf, int n)
{
    bseq1_t *seqs = (bseq1_t *) malloc((n > 0 ? n : 1) * sizeof(bseq1_t));
    if (seqs == NULL) mpi_die("out of memory unpacking a batch");
    const int32_t *meta = (const int32_t *) buf;
    const char *p = buf + (int64_t) n * 2 * sizeof(int32_t);
    for (int i = 0; i < n; ++i) {
        size_t l;
        seqs[i].l_seq = meta[2*i];
        seqs[i].id = meta[2*i + 1];
        l = strlen(p); seqs[i].name    = dup_field(p, l, 1); p += l + 1;
        l = strlen(p); seqs[i].comment = dup_field(p, l, 0); p += l + 1;
        l = strlen(p); seqs[i].seq     = dup_field(p, l, 1); p += l + 1;
        l = strlen(p); seqs[i].qual    = dup_field(p, l, 0); p += l + 1;
        seqs[i].sam = NULL;
    }
    return seqs;
}

static void free_batch(bseq1_t *seqs, int n)
{
    for (int i = 0; i < n; ++i) {
        free(seqs[i].name); free(seqs[i].comment);
        free(seqs[i].seq); free(seqs[i].qual); free(seqs[i].sam);
    }
    free(seqs);
}

/* Map one batch and return its SAM text, in read order, as one buffer. */
static uint64_t fnv1a(const char *p, int64_t n);

/* BWA_MEM2_MPI_BATCH_SUMS=1: print a checksum of the reads and of the SAM text
   of every batch, to find where two runs differ. */
static uint64_t batch_in_sum(const bseq1_t *seqs, int n)
{
    uint64_t h = 0;
    for (int i = 0; i < n; ++i) {
        h = h * 1099511628211ULL + fnv1a(seqs[i].name, slen0(seqs[i].name));
        h = h * 1099511628211ULL + fnv1a(seqs[i].seq, seqs[i].l_seq);
        h = h * 1099511628211ULL + fnv1a(seqs[i].qual, slen0(seqs[i].qual));
    }
    return h;
}

static char *map_batch(ktp_aux_t *aux, worker_t &w, bseq1_t *seqs, int n,
                       int64_t n_processed, int64_t *nbytes)
{
    static const bool sums = getenv("BWA_MEM2_MPI_BATCH_SUMS") != NULL;
    uint64_t in_sum = sums ? batch_in_sum(seqs, n) : 0;
    mem_process_batch(aux, w, aux->opt, seqs, n, n_processed);

    int64_t size = 0;
    for (int i = 0; i < n; ++i) size += slen0(seqs[i].sam);
    char *buf = (char *) malloc(size > 0 ? size : 1);
    if (buf == NULL) mpi_die("out of memory for %ld bytes of SAM output", (long) size);
    char *p = buf;
    for (int i = 0; i < n; ++i) {
        size_t l = slen0(seqs[i].sam);
        if (l) memcpy(p, seqs[i].sam, l);
        p += l;
    }
    free_batch(seqs, n);
    if (sums)
        fprintf(stderr, "[bwa-mem2-mpi] batchsum first_read=%ld reads=%d in=%016lx bytes=%ld out=%016lx rank=%d\n",
                (long) n_processed, n, (unsigned long) in_sum, (long) size,
                (unsigned long) fnv1a(buf, size), g_rank);
    *nbytes = size;
    return buf;
}

/************************* direct output *************************/

static int pwrite_all(int fd, const char *buf, int64_t n, int64_t off)
{
    while (n > 0) {
        ssize_t r = pwrite(fd, buf, n, off);
        if (r < 0) { if (errno == EINTR) continue; return -1; }
        buf += r; off += r; n -= r;
    }
    return 0;
}

static int pread_all(int fd, char *buf, int64_t n, int64_t off)
{
    while (n > 0) {
        ssize_t r = pread(fd, buf, n, off);
        if (r < 0) { if (errno == EINTR) continue; return -1; }
        if (r == 0) { errno = EIO; return -1; }
        buf += r; off += r; n -= r;
    }
    return 0;
}

struct WEntry {
    int64_t k, size, off;
    char *buf;          /* NULL when the data is in the spill file */
    int64_t spill_off;
    int64_t skip_head, skip_tail;   /* edge bytes that rank 0 writes instead */
};

/* Ranks other than 0 write only whole blocks of EDGE_ALIGN bytes. The bytes of
   a batch before its first and after its last block boundary (its "edges") go
   to rank 0, which writes them. Without this, two nodes would write into the
   same page of the file. File systems without cluster-wide page consistency
   (NFS) then lose data: a client that starts writing in the middle of a page
   fills the head of that page with zeros, over what another node wrote there. */
static const int64_t EDGE_ALIGN = 1 << 20;
static const int EDGE_HDR = 4 * (int) sizeof(int64_t);  /* off, len, off, len */

/* Writes finished batches of this rank into the shared output file. A batch is
 * submitted when it is mapped and becomes writable when its offset is known. */
struct Writer {
    int fd;
    int spill_fd;                /* -1 if there is no spill file */
    bool spill_on;               /* park new batches in the spill file */
    int64_t cap;                 /* bytes of SAM text kept in memory */
    pthread_t tid;
    pthread_mutex_t mu;
    pthread_cond_t cv;
    std::map<int64_t, WEntry> pending;   /* offset not known yet */
    std::deque<WEntry> ready;
    int64_t ram_bytes, spill_end;
    int ram_entries, spill_live;
    bool stop;
    double write_s;
    int64_t bytes_written, bytes_spilled;

    Writer(int fd_, int64_t cap_, const char *fast_dir)
        : fd(fd_), spill_fd(-1), spill_on(false), cap(cap_), ram_bytes(0), spill_end(0),
          ram_entries(0), spill_live(0), stop(false), write_s(0),
          bytes_written(0), bytes_spilled(0)
    {
        pthread_mutex_init(&mu, 0);
        pthread_cond_init(&cv, 0);
        if (fast_dir && *fast_dir) {
            char host[256] = "host", path[4096];
            gethostname(host, sizeof(host) - 1);
            snprintf(path, sizeof(path), "%s/bwa-mem2-mpi.spill.%s.%ld",
                     fast_dir, host, (long) getpid());
            spill_fd = open(path, O_RDWR | O_CREAT | O_EXCL, 0600);
            if (spill_fd < 0)
                mpi_die("cannot create a spill file in BWA_MEM2_FAST_DIR=%s: %s",
                        fast_dir, strerror(errno));
            unlink(path); /* the space is released when the process ends, however it ends */
            spill_on = true;
        }
        if (pthread_create(&tid, 0, Writer::run, this) != 0)
            mpi_die("cannot start the output thread");
    }

    void submit(int64_t k, char *buf, int64_t size)
    {
        WEntry e;
        e.k = k; e.size = size; e.off = -1; e.buf = buf; e.spill_off = -1;
        e.skip_head = e.skip_tail = 0;

        pthread_mutex_lock(&mu);
        bool spill = spill_on && ram_bytes > 0 && ram_bytes + size > cap;
        if (spill) { e.spill_off = spill_end; spill_end += size; ++spill_live; }
        else       { ram_bytes += size; ++ram_entries; }
        pthread_mutex_unlock(&mu);

        if (spill) {
            if (pwrite_all(spill_fd, buf, size, e.spill_off) == 0) {
                free(buf);
                e.buf = NULL;
            } else {
                fprintf(stderr, "[bwa-mem2-mpi rank %d] warning: cannot write to the spill file "
                        "(%s); keeping output in memory from now on.\n", g_rank, strerror(errno));
                pthread_mutex_lock(&mu);
                --spill_live; ram_bytes += size; ++ram_entries;
                spill_on = false;  /* batches already parked are still read back */
                pthread_mutex_unlock(&mu);
                e.spill_off = -1;
            }
        }
        pthread_mutex_lock(&mu);
        if (e.buf == NULL) bytes_spilled += size;
        pending[k] = e;
        pthread_mutex_unlock(&mu);
    }

    /* The batch k goes to offset off. With edge != NULL the edges of the batch
       are not written here: they are put into *edge (EDGE_HDR bytes of header,
       then the bytes) for rank 0. */
    void set_offset(int64_t k, int64_t off, std::vector<char> *edge = NULL)
    {
        pthread_mutex_lock(&mu);
        std::map<int64_t, WEntry>::iterator it = pending.find(k);
        if (it == pending.end()) {
            pthread_mutex_unlock(&mu);
            mpi_die("internal error: offset for unknown batch %ld", (long) k);
        }
        WEntry e = it->second;
        pending.erase(it);
        e.off = off;
        if (edge) {
            int64_t end = off + e.size;
            int64_t a = (off + EDGE_ALIGN - 1) / EDGE_ALIGN * EDGE_ALIGN;
            if (a > end) a = end;
            int64_t b = end / EDGE_ALIGN * EDGE_ALIGN;
            if (b < a) b = a;
            e.skip_head = a - off;
            e.skip_tail = end - b;
            int64_t hdr[4] = { off, e.skip_head, b, e.skip_tail };
            edge->resize(EDGE_HDR + e.skip_head + e.skip_tail);
            memcpy(&(*edge)[0], hdr, EDGE_HDR);
            char *dst = &(*edge)[0] + EDGE_HDR;
            if (e.buf) {
                memcpy(dst, e.buf, e.skip_head);
                memcpy(dst + e.skip_head, e.buf + e.size - e.skip_tail, e.skip_tail);
            } else if (pread_all(spill_fd, dst, e.skip_head, e.spill_off) != 0 ||
                       pread_all(spill_fd, dst + e.skip_head, e.skip_tail,
                                 e.spill_off + e.size - e.skip_tail) != 0)
                mpi_die("read from the spill file failed: %s", strerror(errno));
        }
        ready.push_back(e);
        pthread_cond_broadcast(&cv);
        pthread_mutex_unlock(&mu);
    }

    /* True while the mapper should pause because too much output is waiting. */
    bool must_wait()
    {
        pthread_mutex_lock(&mu);
        bool r = ram_bytes > cap && ram_entries > 1;
        pthread_mutex_unlock(&mu);
        return r;
    }

    static void *run(void *arg)
    {
        Writer *w = (Writer *) arg;
        char *iobuf = NULL;
        pthread_mutex_lock(&w->mu);
        for (;;) {
            while (w->ready.empty() && !w->stop) pthread_cond_wait(&w->cv, &w->mu);
            if (w->ready.empty()) break;
            WEntry e = w->ready.front();
            w->ready.pop_front();
            pthread_mutex_unlock(&w->mu);

            double t = now_sec();
            const int64_t body_end = e.size - e.skip_tail;
            if (e.buf) {
                if (pwrite_all(w->fd, e.buf + e.skip_head, body_end - e.skip_head,
                               e.off + e.skip_head) != 0)
                    mpi_die("write to the output file failed: %s", strerror(errno));
                free(e.buf);
            } else {
                if (iobuf == NULL) iobuf = (char *) malloc(SPILL_IO_BUF);
                if (iobuf == NULL) mpi_die("out of memory");
                for (int64_t done = e.skip_head; done < body_end; ) {
                    int64_t n = body_end - done < SPILL_IO_BUF ? body_end - done : SPILL_IO_BUF;
                    if (pread_all(w->spill_fd, iobuf, n, e.spill_off + done) != 0)
                        mpi_die("read from the spill file failed: %s", strerror(errno));
                    if (pwrite_all(w->fd, iobuf, n, e.off + done) != 0)
                        mpi_die("write to the output file failed: %s", strerror(errno));
                    done += n;
                }
            }
            t = now_sec() - t;

            pthread_mutex_lock(&w->mu);
            w->write_s += t;
            w->bytes_written += e.size;
            if (e.buf) { w->ram_bytes -= e.size; --w->ram_entries; }
            else if (--w->spill_live == 0) {
                /* nothing parked any more: give the space back */
                w->spill_end = 0;
                if (ftruncate(w->spill_fd, 0) != 0) { /* not fatal */ }
            }
        }
        pthread_mutex_unlock(&w->mu);
        free(iobuf);
        return 0;
    }

    /* Write out everything that is left and close the file. */
    void finish()
    {
        pthread_mutex_lock(&mu);
        stop = true;
        pthread_cond_broadcast(&cv);
        pthread_mutex_unlock(&mu);
        pthread_join(tid, 0);
        if (!pending.empty())
            mpi_die("internal error: %ld batches never got an offset", (long) pending.size());
        if (fsync(fd) != 0) mpi_die("fsync of the output file failed: %s", strerror(errno));
        if (close(fd) != 0) mpi_die("close of the output file failed: %s", strerror(errno));
    }
};

/************************* per-rank statistics *************************/

/* On a rank other than 0: batch k has got its place; hand its edges to rank 0. */
static void place_and_send_edges(Writer *wr, int64_t k, int64_t off)
{
    std::vector<char> edge;
    wr->set_offset(k, off, &edge);
    MPI_Send(&edge[0], (int) edge.size(), MPI_BYTE, 0, TAG_EDGE, MPI_COMM_WORLD);
}

/* On rank 0: write the edges of one batch of another rank, if a message is there. */
static bool recv_edges(int fd, bool block)
{
    MPI_Status ms;
    int flag = 1, n = 0;
    if (block) MPI_Probe(MPI_ANY_SOURCE, TAG_EDGE, MPI_COMM_WORLD, &ms);
    else MPI_Iprobe(MPI_ANY_SOURCE, TAG_EDGE, MPI_COMM_WORLD, &flag, &ms);
    if (!flag) return false;
    MPI_Get_count(&ms, MPI_BYTE, &n);
    std::vector<char> edge(n);
    MPI_Recv(&edge[0], n, MPI_BYTE, ms.MPI_SOURCE, TAG_EDGE, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    int64_t hdr[4];
    if (n < EDGE_HDR) mpi_die("internal error: short edge message");
    memcpy(hdr, &edge[0], EDGE_HDR);
    if (hdr[1] < 0 || hdr[3] < 0 || EDGE_HDR + hdr[1] + hdr[3] != n)
        mpi_die("internal error: malformed edge message");
    const char *p = &edge[0] + EDGE_HDR;
    if (pwrite_all(fd, p, hdr[1], hdr[0]) != 0 || pwrite_all(fd, p + hdr[1], hdr[3], hdr[2]) != 0)
        mpi_die("write to the output file failed: %s", strerror(errno));
    return true;
}

struct RankStats {
    double batches, reads, map_s, idle_s, outwait_s, write_s, bytes_written, bytes_spilled, parse_s;
    RankStats() : batches(0), reads(0), map_s(0), idle_s(0), outwait_s(0),
                  write_s(0), bytes_written(0), bytes_spilled(0), parse_s(0) {}
};
#define N_STATS ((int) (sizeof(RankStats) / sizeof(double)))

struct Batch {
    int64_t k, n_processed;
    int n;
    bseq1_t *seqs;       /* NULL: the reads are still in the files, see o1/o2 */
    RsPos p1, p2;        /* where the batch starts in the read files */
    int64_t size;        /* sum of the read lengths */
    char *raw;           /* or: the FASTQ text of the batch, file 1 then file 2 */
    int64_t raw1, raw2;  /* bytes of text per file */
};

/************************* reads taken straight from the files *************************/

/* If the read files are plain (not compressed) FASTQ files, rank 0 does not
   parse and send the reads. It only walks over the files to find where each
   batch starts, and every rank reads its batches from the files itself. */
static bool g_scan = false;
/* Compressed or piped FASTQ: only rank 0 can read the stream. It inflates,
   finds the batch borders and sends the text of each batch as it is; the
   ranks parse it. */
static bool g_stream = false;
static gzFile g_gz1 = NULL, g_gz2 = NULL;
static std::string g_in1, g_in2;
static int g_kind1 = RS_OTHER, g_kind2 = RS_OTHER;   /* format of the read files */
static FqIndex *g_idx1 = NULL, *g_idx2 = NULL;         /* indexes of the read files, if there */
static int g_scan_threads = 4;   /* per BGZF file, for the border search on rank 0 */
enum { IN_PARSED = 0, IN_FILES = 1, IN_TEXT = 2 };

/* Walks over a FASTQ file with four lines per read. */
struct FqScan {
    TextIn *src;
    bool keep;          /* keep the text of the current batch (it will be sent) */
    const char *fn;
    std::vector<char> buf;
    int64_t base;       /* text offset of buf[0] */
    size_t len, pos;
    size_t mark;        /* with keep: start of the text that is still needed */
    bool eof;
    int kind, threads;
    const FqIndex *idx;
    int64_t abs0;       /* text offset in the file of where src started */
    int64_t reads_abs, bases_abs;   /* reads and bases of the file before the current place */

    FqScan() : src(NULL), keep(false), fn(0), base(0), len(0), pos(0), mark(0), eof(false),
               kind(RS_OTHER), threads(1), idx(NULL), abs0(0), reads_abs(0), bases_abs(0) {}
    ~FqScan() { delete src; }
    void open_stream(gzFile g, const char *fn_)
    {
        src = rs_wrap_gz(g); keep = true; fn = fn_;
        buf.resize(64 << 20);
    }
    void open_file(const char *fn_, int kind_, int threads_, const FqIndex *idx_)
    {
        RsPos p0 = { 0, 0 };
        fn = fn_; kind = kind_; threads = threads_; idx = idx_;
        src = rs_open(fn, kind, p0, threads, idx);
        if (src == NULL) mpi_die("cannot open %s: %s", fn, strerror(errno));
        buf.resize(16 << 20);
    }
    /* Go on at point j of the index. */
    void jump(int64_t j)
    {
        const FqPoint &p = idx->pt[j];
        RsPos at = p.pos;
        if (kind == RS_GZIDX) { at.a = j; at.b = p.text_off - p.ap_out; }
        delete src;
        src = rs_open(fn, kind, at, threads, idx);
        if (src == NULL) mpi_die("cannot open %s: %s", fn, strerror(errno));
        abs0 = p.text_off; base = 0; len = pos = mark = 0; eof = false;
        reads_abs = p.reads; bases_abs = p.bases;
    }
    const char *kept() const { return &buf[mark]; }
    size_t kept_len() const { return pos - mark; }
    void release() { mark = pos; }
    RsPos where()
    {
        if (kind == RS_GZIDX) return fqidx_pos(idx, offset());
        src->forget(offset() - abs0);
        return src->pos_of(offset() - abs0);
    }
    int64_t offset() const { return abs0 + base + (int64_t) pos; }

    /* Next line: its length without the line end, -1 at the end of the file. */
    int64_t line(char *first)
    {
        for (;;) {
            char *b = &buf[0];
            char *nl = len > pos ? (char *) memchr(b + pos, '\n', len - pos) : 0;
            if (nl || (eof && len > pos)) {
                size_t end = nl ? (size_t) (nl - b) : len;
                int64_t l = (int64_t) (end - pos);
                *first = l > 0 ? b[pos] : 0;
                if (l > 0 && b[end - 1] == '\r') --l;
                pos = nl ? end + 1 : len;
                return l;
            }
            if (eof) return -1;
            const size_t from = keep ? mark : pos;
            if (from > 0) {
                memmove(b, b + from, len - from);
                base += (int64_t) from; len -= from; pos -= from; mark = 0;
            }
            if (len == buf.size()) { buf.resize(buf.size() * 2); b = &buf[0]; }
            int64_t r = src->read(b + len, (int64_t) (buf.size() - len));
            if (r < 0) mpi_die("cannot read %s: %s", fn, src->error());
            if (r == 0) eof = true;
            len += (size_t) r;
        }
    }

    /* Next read: 1 and its length, or 0 at the end of the file. */
    int next(int64_t *seq_len)
    {
        char c, c3, c4;
        int64_t l1, l2, l3, l4;
        do l1 = line(&c); while (l1 == 0);       /* empty lines between reads */
        if (l1 < 0) return 0;
        l2 = line(&c4); l3 = line(&c3); l4 = line(&c4);
        if (c != '@' || l2 < 0 || l3 < 1 || c3 != '+' || l4 != l2)
            mpi_die("%s, near byte %ld: not a FASTQ file with four lines per read.\n"
                    "Set BWA_MEM2_MPI_SCAN=0 to have rank 0 parse the reads.",
                    fn, (long) offset());
        *seq_len = l2 < ERT_MAX_READ_LEN ? l2 : ERT_MAX_READ_LEN;
        ++reads_abs; bases_abs += *seq_len;
        return 1;
    }
};

/* The next batch, with the borders of the serial reader (bseq_read_orig). */
static bool scan_batch(FqScan &f1, FqScan *f2, int64_t chunk_size, Batch *b)
{
    int64_t l = 0;
    b->seqs = NULL; b->n = 0; b->size = 0; b->raw = NULL; b->raw1 = b->raw2 = 0;
    const RsPos none = { 0, 0 };
    b->p1 = f1.keep ? none : f1.where();
    b->p2 = f2 && !f2->keep ? f2->where() : none;
    /* With indexes: skip most of the batch. Go to the last index point before
       which the batch is not yet full; the border is then looked for from there. */
    if (f1.idx && (f2 == NULL || (f2->idx && f2->idx->every == f1.idx->every &&
                                  f2->idx->n_pt == f1.idx->n_pt && f2->reads_abs == f1.reads_abs))) {
        const int64_t b0 = f1.bases_abs + (f2 ? f2->bases_abs : 0);
        int64_t lo = -1, hi = f1.idx->n_pt - 1, first = f1.reads_abs / f1.idx->every + 1;
        if (first <= hi) {
            int64_t a = first - 1, z = hi;   /* largest j in [first, hi] with bases(j) - b0 < chunk_size */
            while (a < z) {
                int64_t mid = (a + z + 1) / 2;
                int64_t bs = f1.idx->pt[mid].bases + (f2 ? f2->idx->pt[mid].bases : 0);
                if (bs - b0 < chunk_size) a = mid; else z = mid - 1;
            }
            if (a >= first) lo = a;
        }
        if (lo >= 0) {
            b->n = (int) ((f1.idx->pt[lo].reads - f1.reads_abs) * (f2 ? 2 : 1));
            b->size = f1.idx->pt[lo].bases + (f2 ? f2->idx->pt[lo].bases : 0) - b0;
            f1.jump(lo);
            if (f2) f2->jump(lo);
        }
    }
    while (f1.next(&l)) {
        int64_t l2 = 0;
        if (f2 && !f2->next(&l2)) {
            fprintf(stderr, "[W::%s] the 2nd file has fewer sequences.\n", __func__);
            break;
        }
        b->n += f2 ? 2 : 1;
        b->size += l + l2;
        if (b->size >= chunk_size && (b->n & 1) == 0) break;
    }
    if (b->n == 0 && f2 && f2->next(&l))
        fprintf(stderr, "[W::%s] the 1st file has fewer sequences.\n", __func__);
    if (b->n > 0 && f1.keep) {   /* keep the text of the batch */
        b->raw1 = (int64_t) f1.kept_len();
        b->raw2 = f2 ? (int64_t) f2->kept_len() : 0;
        b->raw = (char *) malloc(b->raw1 + b->raw2 + 1);
        if (b->raw == NULL) mpi_die("out of memory");
        memcpy(b->raw, f1.kept(), b->raw1);
        if (f2) memcpy(b->raw + b->raw1, f2->kept(), b->raw2);
    }
    f1.release();
    if (f2) f2->release();
    return b->n > 0;
}

struct ParseJob {
    const char *fn; int kind; RsPos pos; int64_t size; int n, got; bseq1_t *seqs;
    const char *mem; int64_t mem_len;   /* text in memory instead of the file */
    const FqIndex *idx;
};

static int textin_read(void *ctx, void *buf, int len)
{
    int64_t r = ((TextIn *) ctx)->read((char *) buf, len);
    return r < 0 ? 0 : (int) r;
}

/* Read n reads with the parser of the serial program, as bseq_read_orig() does. */
static void *parse_job(void *arg)
{
    ParseJob *j = (ParseJob *) arg;
    const int step = g_in2.empty() ? 1 : 2;
    TextIn *in = NULL;
    memseq_t *m;
    if (j->mem) m = memseq_open(j->mem, j->mem_len);
    else {
        in = rs_open(j->fn, j->kind, j->pos, 1, j->idx);
        if (in == NULL) mpi_die("cannot open %s: %s", j->fn, strerror(errno));
        m = memseq_open_fn(textin_read, in);
    }
    memseq_rec_t r;
    int i;
    for (i = 0; i < j->n && memseq_next(m, &r); ++i) {
        bseq1_t *q = &j->seqs[(int64_t) i * step];
        q->name = strdup(r.name);
        q->comment = r.comment ? strdup(r.comment) : 0;
        q->seq = strdup(r.seq);
        q->qual = r.qual ? strdup(r.qual) : 0;
        q->l_seq = (int) (r.l_seq < ERT_MAX_READ_LEN ? r.l_seq : ERT_MAX_READ_LEN);
        j->size += q->l_seq;
    }
    memseq_close(m);
    delete in;
    j->got = i;
    return 0;
}

/* Read the reads of a batch from the files (both files at the same time). */
static void parse_batch(ktp_aux_t *aux, Batch *b)
{
    const bool two = !g_in2.empty();
    b->seqs = (bseq1_t *) calloc(b->n, sizeof(bseq1_t));
    if (b->seqs == NULL) mpi_die("out of memory");
    ParseJob j1 = { g_in1.c_str(), g_kind1, b->p1, 0, two ? b->n / 2 : b->n, 0, b->seqs, b->raw, b->raw1, g_idx1 };
    ParseJob j2 = { g_in2.c_str(), g_kind2, b->p2, 0, b->n / 2, 0, b->seqs + 1,
                    b->raw ? b->raw + b->raw1 : NULL, b->raw2, g_idx2 };
    pthread_t t2;
    if (two && pthread_create(&t2, 0, parse_job, &j2) != 0) mpi_die("cannot start a thread");
    parse_job(&j1);
    if (two) pthread_join(t2, 0);
    if (j1.got != j1.n || (two && j2.got != j2.n) || j1.size + j2.size != b->size)
        mpi_die(b->raw ? "batch %ld: internal error, the parser and the border search disagree\n" :
                "batch %ld: the read files on this node do not hold what rank 0 found in them\n"
                "(reads %d+%d of %d, bases %ld of %ld). The files must be the same on all nodes; if they\n"
                "are, set BWA_MEM2_MPI_SCAN=0 and report this.", (long) b->k, j1.got, two ? j2.got : 0,
                b->n, (long) (j1.size + j2.size), (long) b->size);
    free(b->raw);
    b->raw = NULL;
    for (int i = 0; i < b->n; ++i) {
        b->seqs[i].id = i;
        b->seqs[i].sam = 0;
        if (!aux->copy_comment) { free(b->seqs[i].comment); b->seqs[i].comment = 0; }
    }
}

/* The index of a read file, if there is one that fits. */
static FqIndex *load_index(const char *fn)
{
    FqIndex *idx = fqidx_load(fn);
    if (idx && idx->max_len != ERT_MAX_READ_LEN) { fqidx_free(idx); idx = NULL; }
    return idx;
}

/* Kind of a read file if it holds FASTQ and can be entered in the middle, else
   RS_OTHER. An ordinary gzip file can, if it has an index. */
static int fastq_kind(const char *fn, FqIndex **idx)
{
    int kind = rs_kind(fn);
    *idx = load_index(fn);
    if (kind == RS_OTHER) {
        if (*idx && (*idx)->kind == RS_GZIDX) return RS_GZIDX;   /* fqidx has checked the format */
        fqidx_free(*idx); *idx = NULL;
        return kind;
    }
    if (*idx && (*idx)->kind != kind) { fqidx_free(*idx); *idx = NULL; }
    RsPos p0 = { 0, 0 };
    char c = 0;
    TextIn *in = rs_open(fn, kind, p0, 1);
    if (in == NULL || in->read(&c, 1) != 1 || c != '@') kind = RS_OTHER;
    delete in;
    return kind;
}

/* On ranks other than 0: reads batches from the files ahead of the mapper. */
struct Parser {
    ktp_aux_t *aux;
    pthread_t tid;
    pthread_mutex_t mu;
    pthread_cond_t cv;
    std::deque<Batch> in, out;
    int open_jobs;      /* batches pushed and not yet popped */
    bool stop;
    double parse_s;

    explicit Parser(ktp_aux_t *aux_) : aux(aux_), open_jobs(0), stop(false), parse_s(0)
    {
        pthread_mutex_init(&mu, 0);
        pthread_cond_init(&cv, 0);
        if (pthread_create(&tid, 0, Parser::run, this) != 0) mpi_die("cannot start a thread");
    }
    static void *run(void *arg)
    {
        Parser *p = (Parser *) arg;
        pthread_mutex_lock(&p->mu);
        for (;;) {
            while (p->in.empty() && !p->stop) pthread_cond_wait(&p->cv, &p->mu);
            if (p->in.empty()) break;
            Batch b = p->in.front();
            p->in.pop_front();
            pthread_mutex_unlock(&p->mu);
            double t = now_sec();
            if (b.seqs == NULL) parse_batch(p->aux, &b);
            t = now_sec() - t;
            pthread_mutex_lock(&p->mu);
            p->parse_s += t;
            p->out.push_back(b);
        }
        pthread_mutex_unlock(&p->mu);
        return 0;
    }
    void push(const Batch &b)
    {
        pthread_mutex_lock(&mu);
        in.push_back(b); ++open_jobs;
        pthread_cond_broadcast(&cv);
        pthread_mutex_unlock(&mu);
    }
    bool try_pop(Batch &b)
    {
        pthread_mutex_lock(&mu);
        bool ok = !out.empty();
        if (ok) { b = out.front(); out.pop_front(); --open_jobs; }
        pthread_mutex_unlock(&mu);
        return ok;
    }
    bool idle()
    {
        pthread_mutex_lock(&mu);
        bool r = open_jobs == 0;
        pthread_mutex_unlock(&mu);
        return r;
    }
    void finish()
    {
        pthread_mutex_lock(&mu);
        stop = true;
        pthread_cond_broadcast(&cv);
        pthread_mutex_unlock(&mu);
        pthread_join(tid, 0);
    }
};

/************************* ranks 1..N-1 *************************/

static void worker_main(ktp_aux_t *aux, worker_t &w, int mode, Writer *wr)
{
    RankStats st;
    Parser parser(aux);
    bool done = false;
    int64_t awaiting = 0;  /* own batches whose offset has not arrived */

    for (;;) {
        /* take what rank 0 has sent */
        for (;;) {
            MPI_Status ms;
            int flag = 0;
            MPI_Iprobe(0, MPI_ANY_TAG, MPI_COMM_WORLD, &flag, &ms);
            if (!flag) break;
            if (ms.MPI_TAG == TAG_BATCH_HDR) {
                int64_t hdr[4];
                char *buf = recv_blob(0, TAG_BATCH_HDR, TAG_BATCH_DATA, hdr);
                Batch b;
                b.k = hdr[0]; b.n_processed = hdr[1]; b.n = (int) hdr[2];
                b.p1.a = b.p1.b = b.p2.a = b.p2.b = b.size = 0; b.raw = NULL; b.raw1 = b.raw2 = 0;
                b.seqs = unpack_batch(buf, b.n);
                free(buf);
                parser.push(b);
            }
            else if (ms.MPI_TAG == TAG_RAW_HDR) {
                /* text of a batch: 3 numbers (bytes of file 1 and 2, bases), then the text */
                int64_t hdr[4], m[3];
                char *buf = recv_blob(0, TAG_RAW_HDR, TAG_RAW_DATA, hdr);
                memcpy(m, buf, sizeof(m));
                Batch b;
                b.k = hdr[0]; b.n_processed = hdr[1]; b.n = (int) hdr[2];
                b.p1.a = b.p1.b = b.p2.a = b.p2.b = 0; b.seqs = NULL;
                b.raw1 = m[0]; b.raw2 = m[1]; b.size = m[2];
                memmove(buf, buf + sizeof(m), b.raw1 + b.raw2);
                b.raw = buf;
                parser.push(b);
            }
            else if (ms.MPI_TAG == TAG_RANGE) {
                int64_t m[8];
                MPI_Recv(m, 8, MPI_INT64_T, 0, TAG_RANGE, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                Batch b;
                b.k = m[0]; b.n_processed = m[1]; b.n = (int) m[2]; b.size = m[3];
                b.p1.a = m[4]; b.p1.b = m[5]; b.p2.a = m[6]; b.p2.b = m[7];
                b.seqs = NULL; b.raw = NULL; b.raw1 = b.raw2 = 0;
                parser.push(b);
            }
            else if (ms.MPI_TAG == TAG_OFFSET) {
                int64_t msg[2];
                MPI_Recv(msg, 2, MPI_INT64_T, 0, TAG_OFFSET, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                place_and_send_edges(wr, msg[0], msg[1]);
                --awaiting;
            }
            else if (ms.MPI_TAG == TAG_DONE) {
                MPI_Recv(0, 0, MPI_BYTE, 0, TAG_DONE, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                done = true;
            }
            else mpi_die("internal error: unexpected message tag %d", ms.MPI_TAG);
        }

        Batch b;
        if (parser.try_pop(b)) {
            int64_t size = 0;
            double t = now_sec();
            char *sam = map_batch(aux, w, b.seqs, b.n, b.n_processed, &size);
            st.map_s += now_sec() - t;
            st.batches += 1; st.reads += b.n;

            t = now_sec();
            if (mode == OUT_DIRECT) {
                wr->submit(b.k, sam, size);
                int64_t msg[2] = { b.k, size };
                MPI_Send(msg, 2, MPI_INT64_T, 0, TAG_SIZE, MPI_COMM_WORLD);
                ++awaiting;
                while (wr->must_wait()) {
                    int flag = 0;
                    MPI_Iprobe(0, TAG_OFFSET, MPI_COMM_WORLD, &flag, MPI_STATUS_IGNORE);
                    if (flag) {
                        MPI_Recv(msg, 2, MPI_INT64_T, 0, TAG_OFFSET, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                        place_and_send_edges(wr, msg[0], msg[1]);
                        --awaiting;
                    } else usleep(1000);
                }
            } else {
                send_blob(0, TAG_SAM_HDR, TAG_SAM_DATA, b.k, 0, b.n, sam, size);
                free(sam);
            }
            st.outwait_s += now_sec() - t;
            continue;
        }
        if (done && awaiting == 0 && parser.idle()) break;
        double t = now_sec();
        usleep(200);
        st.idle_s += now_sec() - t;
    }
    parser.finish();
    st.parse_s = parser.parse_s;

    if (wr) {
        wr->finish();
        st.write_s = wr->write_s;
        st.bytes_written = (double) wr->bytes_written;
        st.bytes_spilled = (double) wr->bytes_spilled;
    }
    MPI_Send(&st, N_STATS, MPI_DOUBLE, 0, TAG_STATS, MPI_COMM_WORLD);
}

/************************* rank 0 *************************/


/* Reads batches ahead of the dispatcher, with the reader of the serial program. */
struct Reader {
    ktp_aux_t *aux;
    pthread_t tid;
    pthread_mutex_t mu;
    pthread_cond_t cv;
    std::deque<Batch> q;
    bool eof;
    double busy_s, blocked_s;
    int64_t batches, reads;

    explicit Reader(ktp_aux_t *aux_) : aux(aux_), eof(false), busy_s(0), blocked_s(0),
                                       batches(0), reads(0)
    {
        pthread_mutex_init(&mu, 0);
        pthread_cond_init(&cv, 0);
        if (pthread_create(&tid, 0, Reader::run, this) != 0)
            mpi_die("cannot start the reader thread");
    }

    static void *run(void *arg)
    {
        Reader *r = (Reader *) arg;
        ktp_aux_t *aux = r->aux;
        FqScan f1, f2;
        if (g_scan) {
            f1.open_file(g_in1.c_str(), g_kind1, g_scan_threads, g_idx1);
            if (!g_in2.empty()) f2.open_file(g_in2.c_str(), g_kind2, g_scan_threads, g_idx2);
        } else if (g_stream) {
            f1.open_stream(g_gz1, g_in1.c_str());
            if (g_gz2) f2.open_stream(g_gz2, g_in2.c_str());
        }
        for (;;) {
            Batch b;
            int64_t sz = 0;
            double t = now_sec();
            b.p1.a = b.p1.b = b.p2.a = b.p2.b = b.size = 0; b.raw = NULL; b.raw1 = b.raw2 = 0;
            if (g_scan || g_stream) {
                const bool two = g_scan ? !g_in2.empty() : g_gz2 != NULL;
                if (!scan_batch(f1, two ? &f2 : NULL, aux->task_size, &b)) b.n = -1;
                sz = b.size;
            } else {
                b.seqs = bseq_read_orig(aux->task_size, &b.n, aux->ks, aux->ks2, &sz);
                if (b.seqs == 0) b.n = -1;
            }
            t = now_sec() - t;
            if (b.n < 0) {
                pthread_mutex_lock(&r->mu);
                r->busy_s += t;
                r->eof = true;
                pthread_mutex_unlock(&r->mu);
                break;
            }
            for (int i = 0; b.seqs && i < b.n; ++i) {
                b.seqs[i].sam = 0;  // not set by the reader
                if (!aux->copy_comment) {
                    free(b.seqs[i].comment);
                    b.seqs[i].comment = 0;
                }
            }
            fprintf(stderr, "[0000] read_chunk: %ld, work_chunk_size: %ld, nseq: %d\n",
                    (long) aux->task_size, (long) sz, b.n);

            pthread_mutex_lock(&r->mu);
            r->busy_s += t;
            b.k = r->batches;
            b.n_processed = r->reads;
            r->batches += 1;
            r->reads += b.n;
            t = now_sec();
            while (r->q.size() >= 2) pthread_cond_wait(&r->cv, &r->mu);
            r->blocked_s += now_sec() - t;
            r->q.push_back(b);
            pthread_mutex_unlock(&r->mu);
        }
        return 0;
    }

    bool try_pop(Batch &b)
    {
        pthread_mutex_lock(&mu);
        bool ok = !q.empty();
        if (ok) { b = q.front(); q.pop_front(); pthread_cond_broadcast(&cv); }
        pthread_mutex_unlock(&mu);
        return ok;
    }

    bool has_batch()
    {
        pthread_mutex_lock(&mu);
        bool r = !q.empty();
        pthread_mutex_unlock(&mu);
        return r;
    }

    bool finished()
    {
        pthread_mutex_lock(&mu);
        bool r = eof && q.empty();
        pthread_mutex_unlock(&mu);
        return r;
    }
};

struct LocalDone {
    int64_t k, size;
    char *buf;   /* SAM text in funnel mode, NULL in direct mode */
};

/* Rank 0's own mapper. It runs in a thread so that the main thread stays free
 * to serve the other ranks. */
struct LocalMapper {
    ktp_aux_t *aux;
    worker_t *w;
    int mode;
    Writer *wr;
    pthread_t tid;
    pthread_mutex_t mu;
    pthread_cond_t cv;
    std::deque<Batch> in;
    std::deque<LocalDone> out;
    bool stop;
    RankStats st;

    LocalMapper(ktp_aux_t *aux_, worker_t *w_, int mode_, Writer *wr_)
        : aux(aux_), w(w_), mode(mode_), wr(wr_), stop(false)
    {
        pthread_mutex_init(&mu, 0);
        pthread_cond_init(&cv, 0);
        if (pthread_create(&tid, 0, LocalMapper::run, this) != 0)
            mpi_die("cannot start the mapper thread");
    }

    static void *run(void *arg)
    {
        LocalMapper *m = (LocalMapper *) arg;
        for (;;) {
            double t = now_sec();
            pthread_mutex_lock(&m->mu);
            while (m->in.empty() && !m->stop) pthread_cond_wait(&m->cv, &m->mu);
            if (m->in.empty()) { pthread_mutex_unlock(&m->mu); break; }
            Batch b = m->in.front();
            m->in.pop_front();
            m->st.idle_s += now_sec() - t;
            pthread_mutex_unlock(&m->mu);

            LocalDone d;
            d.k = b.k;
            t = now_sec();
            if (b.seqs == NULL) parse_batch(m->aux, &b);
            double parse_s = now_sec() - t;
            t = now_sec();
            char *sam = map_batch(m->aux, *m->w, b.seqs, b.n, b.n_processed, &d.size);
            double map_s = now_sec() - t;

            if (m->mode == OUT_DIRECT) { m->wr->submit(d.k, sam, d.size); d.buf = NULL; }
            else d.buf = sam;

            pthread_mutex_lock(&m->mu);
            m->st.map_s += map_s;
            m->st.parse_s += parse_s;
            m->st.batches += 1; m->st.reads += b.n;
            m->out.push_back(d);
            pthread_mutex_unlock(&m->mu);

            if (m->mode == OUT_DIRECT) {
                t = now_sec();
                while (m->wr->must_wait()) usleep(1000);
                t = now_sec() - t;
                pthread_mutex_lock(&m->mu);
                m->st.outwait_s += t;
                pthread_mutex_unlock(&m->mu);
            }
        }
        return 0;
    }

    void push(const Batch &b)
    {
        pthread_mutex_lock(&mu);
        in.push_back(b);
        pthread_cond_broadcast(&cv);
        pthread_mutex_unlock(&mu);
    }

    bool try_pop_done(LocalDone &d)
    {
        pthread_mutex_lock(&mu);
        bool ok = !out.empty();
        if (ok) { d = out.front(); out.pop_front(); }
        pthread_mutex_unlock(&mu);
        return ok;
    }

    void finish()
    {
        pthread_mutex_lock(&mu);
        stop = true;
        pthread_cond_broadcast(&cv);
        pthread_mutex_unlock(&mu);
        pthread_join(tid, 0);
    }
};

static void print_report(const std::vector<RankStats> &st, const Reader &rd, double wall, int mode)
{
    double reads = 0;
    fprintf(stderr, "\n[bwa-mem2-mpi] ---------------- run summary ----------------\n");
    fprintf(stderr, "[bwa-mem2-mpi] ranks: %d, output: %s\n", g_size,
            mode == OUT_DIRECT ? "every rank writes into the output file"
                               : "sent to rank 0 (output is not a regular file)");
    fprintf(stderr, "[bwa-mem2-mpi] input: %s\n", g_scan ?
            (g_kind1 == RS_BGZF ? "every rank reads its batches from the read files (BGZF)" :
             g_kind1 == RS_GZIDX ? "every rank reads its batches from the read files (gzip with index)" :
             "every rank reads its batches from the read files (plain FASTQ)") : g_stream ?
            "rank 0 inflates and sends the text, the ranks parse it (compressed or piped FASTQ)" :
            "rank 0 reads, parses and sends the reads");
    fprintf(stderr, "[bwa-mem2-mpi] zlib: %s; index of the read files: %s\n", zlibVersion(),
            g_scan && g_idx1 && (g_in2.empty() || g_idx2) ? "used" : "none");
    fprintf(stderr, "[bwa-mem2-mpi] %4s %8s %12s %9s %9s %9s %9s %9s %11s %11s\n", "rank", "batches",
            "reads", "parse_s", "map_s", "idle_s", "outwait_s", "write_s", "written_GB", "spilled_GB");
    for (size_t r = 0; r < st.size(); ++r) {
        const RankStats &s = st[r];
        reads += s.reads;
        fprintf(stderr, "[bwa-mem2-mpi] %4d %8.0f %12.0f %9.1f %9.1f %9.1f %9.1f %9.1f %11.3f %11.3f\n",
                (int) r, s.batches, s.reads, s.parse_s, s.map_s, s.idle_s, s.outwait_s, s.write_s,
                s.bytes_written / 1e9, s.bytes_spilled / 1e9);
    }
    fprintf(stderr, "[bwa-mem2-mpi] reader on rank 0: %.1f s reading, %.1f s waiting for the "
            "mappers, %ld batches\n", rd.busy_s, rd.blocked_s, (long) rd.batches);
    fprintf(stderr, "[bwa-mem2-mpi] mapping phase: %.1f s wall, %.0f reads, %.0f reads/s\n",
            wall, reads, wall > 0 ? reads / wall : 0);
    fprintf(stderr, "[bwa-mem2-mpi] (idle_s high: ranks waited for input; reader waiting high: "
            "mapping is the limit;\n[bwa-mem2-mpi]  outwait_s high: output is the limit)\n");
    fprintf(stderr, "[bwa-mem2-mpi] ---------------------------------------------\n\n");
}

static void coordinator_main(ktp_aux_t *aux, worker_t &w, int mode, Writer *wr, int64_t header_len)
{
    double t_start = now_sec();
    Reader reader(aux);
    LocalMapper local(aux, &w, mode, wr);

    std::vector<int> held(g_size, 0);     /* batches given to a rank, not yet finished */
    std::vector<int64_t> bsize;           /* SAM bytes per batch, -1 = not finished */
    std::vector<int> bowner;
    std::map<int64_t, char *> funnel;     /* finished batches waiting for their turn */
    int64_t edges_due = 0;                /* edge messages still to come from other ranks */
    std::list<Outgoing *> outgoing;
    int64_t next_k = 0;                   /* first batch not yet placed in the output */
    int64_t offset = header_len;
    const int64_t window = 2LL * g_size + 2;
    bool done_sent = false;

    for (;;) {
        bool progress = false;

        /* hand out batches */
        while ((int64_t) bsize.size() - next_k < window && reader.has_batch()) {
            int r = -1;
            for (int i = 1; i <= g_size; ++i) {   /* least loaded rank; rank 0 last */
                int c = i % g_size;
                if (held[c] < MAX_HELD && (r < 0 || held[c] < held[r])) r = c;
            }
            if (r < 0) break;
            Batch b;
            if (!reader.try_pop(b)) break;
            bsize.push_back(-1);
            bowner.push_back(r);
            ++held[r];
            if (r == 0) local.push(b);
            else if (b.raw) {
                int64_t m[3] = { b.raw1, b.raw2, b.size };
                int64_t nbytes = (int64_t) sizeof(m) + b.raw1 + b.raw2;
                char *buf = (char *) malloc(nbytes);
                if (buf == NULL) mpi_die("out of memory");
                memcpy(buf, m, sizeof(m));
                memcpy(buf + sizeof(m), b.raw, b.raw1 + b.raw2);
                free(b.raw);
                outgoing.push_back(isend_blob(r, TAG_RAW_HDR, TAG_RAW_DATA, b.k,
                                              b.n_processed, b.n, buf, nbytes));
            }
            else if (b.seqs == NULL) {
                int64_t m[8] = { b.k, b.n_processed, b.n, b.size, b.p1.a, b.p1.b, b.p2.a, b.p2.b };
                MPI_Send(m, 8, MPI_INT64_T, r, TAG_RANGE, MPI_COMM_WORLD);
            }
            else {
                int64_t nbytes = 0;
                char *buf = pack_batch(b.seqs, b.n, &nbytes);
                free_batch(b.seqs, b.n);
                outgoing.push_back(isend_blob(r, TAG_BATCH_HDR, TAG_BATCH_DATA, b.k,
                                              b.n_processed, b.n, buf, nbytes));
            }
            progress = true;
        }

        if (!done_sent && reader.finished()) {
            for (int r = 1; r < g_size; ++r)
                MPI_Send(0, 0, MPI_BYTE, r, TAG_DONE, MPI_COMM_WORLD);
            done_sent = true;
            progress = true;
        }

        /* finished batches of the other ranks */
        for (;;) {
            int flag = 0;
            MPI_Status ms;
            MPI_Iprobe(MPI_ANY_SOURCE, mode == OUT_DIRECT ? TAG_SIZE : TAG_SAM_HDR,
                       MPI_COMM_WORLD, &flag, &ms);
            if (!flag) break;
            int src = ms.MPI_SOURCE;
            if (mode == OUT_DIRECT) {
                int64_t msg[2];
                MPI_Recv(msg, 2, MPI_INT64_T, src, TAG_SIZE, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                bsize[msg[0]] = msg[1];
            } else {
                int64_t hdr[4];
                char *buf = recv_blob(src, TAG_SAM_HDR, TAG_SAM_DATA, hdr);
                bsize[hdr[0]] = hdr[3];
                funnel[hdr[0]] = buf;
            }
            --held[src];
            progress = true;
        }

        /* edges of batches that other ranks are writing */
        while (edges_due > 0 && recv_edges(wr->fd, false)) { --edges_due; progress = true; }

        /* finished batches of rank 0 itself */
        LocalDone d;
        while (local.try_pop_done(d)) {
            bsize[d.k] = d.size;
            if (mode == OUT_FUNNEL) funnel[d.k] = d.buf;
            --held[0];
            progress = true;
        }

        /* place batches in the output, in input order */
        while (next_k < (int64_t) bsize.size() && bsize[next_k] >= 0) {
            if (mode == OUT_DIRECT) {
                if (bowner[next_k] == 0) wr->set_offset(next_k, offset);
                else {
                    int64_t msg[2] = { next_k, offset };
                    MPI_Send(msg, 2, MPI_INT64_T, bowner[next_k], TAG_OFFSET, MPI_COMM_WORLD);
                    ++edges_due;
                }
            } else {
                char *buf = funnel[next_k];
                funnel.erase(next_k);
                if (bsize[next_k] > 0 &&
                    fwrite(buf, 1, bsize[next_k], aux->fp) != (size_t) bsize[next_k])
                    mpi_die("write to the output failed: %s", strerror(errno));
                free(buf);
            }
            offset += bsize[next_k];
            ++next_k;
            progress = true;
        }

        /* release batches that have been delivered */
        for (std::list<Outgoing *>::iterator it = outgoing.begin(); it != outgoing.end(); ) {
            int flag = 0;
            Outgoing *o = *it;
            MPI_Testall((int) o->reqs.size(), &o->reqs[0], &flag, MPI_STATUSES_IGNORE);
            if (flag) {
                free(o->buf);
                delete o;
                it = outgoing.erase(it);
                progress = true;
            } else ++it;
        }

        if (done_sent && next_k == (int64_t) bsize.size() && outgoing.empty()) break;
        if (!progress) usleep(200);
    }

    pthread_join(reader.tid, 0);
    local.finish();
    aux->n_processed = reader.reads;

    std::vector<RankStats> st(g_size);
    st[0] = local.st;
    if (mode == OUT_DIRECT) {
        for (; edges_due > 0; --edges_due) recv_edges(wr->fd, true);
        wr->finish();
        st[0].write_s = wr->write_s;
        st[0].bytes_written = (double) wr->bytes_written;
        st[0].bytes_spilled = (double) wr->bytes_spilled;
    } else if (fflush(aux->fp) != 0)
        mpi_die("write to the output failed: %s", strerror(errno));

    for (int r = 1; r < g_size; ++r)
        MPI_Recv(&st[r], N_STATS, MPI_DOUBLE, r, TAG_STATS, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    print_report(st, reader, now_sec() - t_start, mode);
}

/************************* entry point *************************/

static uint64_t fnv1a(const char *p, int64_t n)
{
    uint64_t h = 1469598103934665603ULL;
    for (int64_t i = 0; i < n; ++i) { h ^= (unsigned char) p[i]; h *= 1099511628211ULL; }
    return h;
}

int mpi_mem_run(ktp_aux_t *aux, char *ert_idx_prefix, const char *out_fn,
                const char *in1, const char *in2, int n_inflate,
                void *gz1, void *gz2)
{

    /* Rank 0 decides how the output is written and tells the others. */
    /* info: mode, header length, header checksum, message piece size,
     * output memory cap in bytes, length of rank 0's BWA_MEM2_FAST_DIR */
    int64_t info[9] = { OUT_FUNNEL, 0, 0, MPI_MEM_PIECE_BYTES, 4096LL << 20, 0, 0, RS_OTHER, RS_OTHER };
    g_in1 = in1 ? in1 : "";
    g_in2 = in2 ? in2 : "";
    char fast_dir[4096] = "";
    char *header = NULL;
    if (g_rank == 0) {
        struct stat sb;
        const char *e;
        if ((e = getenv("BWA_MEM2_MPI_PIECE_BYTES")) && atol(e) > 0 && atol(e) <= MPI_MEM_PIECE_BYTES)
            info[3] = atol(e);
        if ((e = getenv("BWA_MEM2_OUTBUF_MB")) && atol(e) > 0)
            info[4] = atol(e) * (1LL << 20);
        if ((e = getenv("BWA_MEM2_FAST_DIR")) && strlen(e) < sizeof(fast_dir)) {
            strcpy(fast_dir, e);
            info[5] = (int64_t) strlen(e);
        }
        /* FASTQ files that can be entered in the middle (plain, BGZF): every
           rank reads its batches itself */
        e = getenv("BWA_MEM2_MPI_SCAN");
        int k1 = in1 ? fastq_kind(in1, &g_idx1) : RS_OTHER, k2 = in2 ? fastq_kind(in2, &g_idx2) : RS_PLAIN;
        if (!(e && atoi(e) == 0) && !(aux->opt->flag & MEM_F_SMARTPE) && k1 != RS_OTHER && k2 != RS_OTHER) {
            info[6] = IN_FILES; info[7] = k1; info[8] = k2;
        }
        else if (!(e && atoi(e) == 0) && !(aux->opt->flag & MEM_F_SMARTPE) && gz1) {
            /* a FASTQ stream (not FASTA)? look at the first byte and put it back */
            int c1 = gzgetc((gzFile) gz1), c2 = gz2 ? gzgetc((gzFile) gz2) : '@';
            if (c1 >= 0) gzungetc(c1, (gzFile) gz1);
            if (gz2 && c2 >= 0) gzungetc(c2, (gzFile) gz2);
            if (c1 == '@' && c2 == '@') {
                info[6] = IN_TEXT;
                g_gz1 = (gzFile) gz1; g_gz2 = (gzFile) gz2;
            }
        }
        if (fflush(aux->fp) != 0) mpi_die("write to the output failed: %s", strerror(errno));
        if (out_fn && aux->fp != stdout && fstat(fileno(aux->fp), &sb) == 0 && S_ISREG(sb.st_mode)) {
            if (fsync(fileno(aux->fp)) != 0)
                mpi_die("fsync of %s failed: %s", out_fn, strerror(errno));
            info[0] = OUT_DIRECT;
            info[1] = (int64_t) ftello(aux->fp);
            header = (char *) malloc(info[1] + 1);
            int fd = open(out_fn, O_RDONLY);
            if (header == NULL || fd < 0 || pread_all(fd, header, info[1], 0) != 0)
                mpi_die("cannot read back the header of %s: %s", out_fn, strerror(errno));
            close(fd);
            info[2] = (int64_t) fnv1a(header, info[1]);
            free(header);
        }
    }
    MPI_Bcast(info, 9, MPI_INT64_T, 0, MPI_COMM_WORLD);
    g_scan = info[6] == IN_FILES;
    g_stream = info[6] == IN_TEXT;
    g_kind1 = (int) info[7]; g_kind2 = (int) info[8];
    if (getenv("BWA_MEM2_MPI_INFLATE_THREADS") && atoi(getenv("BWA_MEM2_MPI_INFLATE_THREADS")) > 0)
        g_scan_threads = atoi(getenv("BWA_MEM2_MPI_INFLATE_THREADS"));
    bool files_ok = true;
    if (g_scan && g_rank != 0) {
        int k1 = fastq_kind(g_in1.c_str(), &g_idx1);
        int k2 = g_in2.empty() ? g_kind2 : fastq_kind(g_in2.c_str(), &g_idx2);
        files_ok = k1 == g_kind1 && k2 == g_kind2;
    }
    if (!files_ok)
        mpi_die("cannot read the read files on this node. With plain or BGZF FASTQ input every rank reads\n"
                "the files itself, so they must be on storage that all nodes share (or set BWA_MEM2_MPI_SCAN=0).");
    MPI_Bcast(fast_dir, (int) sizeof(fast_dir), MPI_CHAR, 0, MPI_COMM_WORLD);
    int mode = (int) info[0];
    g_piece = info[3];
    /* a rank's own setting of the fast location wins over the one of rank 0 */
    if (getenv("BWA_MEM2_FAST_DIR")) {
        strncpy(fast_dir, getenv("BWA_MEM2_FAST_DIR"), sizeof(fast_dir) - 1);
        fast_dir[sizeof(fast_dir) - 1] = 0;
    }

    /* -t is the number of threads of a rank all together: leave cores to the
       threads that read and write, so that they do not fight with the mappers
       (at most an eighth of the threads; the batch size still follows -t). */
    {
        const int files = g_in2.empty() ? 1 : 2;
        int io = mode == OUT_DIRECT ? 1 : 0;            /* writer */
        if (g_scan) {                                   /* file readers, border search */
            io += files;
            if (g_rank == 0)
                io += 1 + (g_kind1 == RS_BGZF ? g_scan_threads : 0)
                        + (files == 2 && g_kind2 == RS_BGZF ? g_scan_threads : 0);
        }
        else if (g_stream) io += files + (g_rank == 0 ? 1 + n_inflate : 0);
        else if (g_rank == 0) io += 1 + n_inflate;      /* reader, decompression */
        if (io > aux->opt->n_threads / 8) io = aux->opt->n_threads / 8;
        aux->opt->n_threads -= io;
        if (g_rank == 0 || io > 0)
            fprintf(stderr, "[bwa-mem2-mpi rank %d] %d threads map, %d are left to input and output\n",
                    g_rank, aux->opt->n_threads, io);
    }
    worker_t w;
    mem_worker_init(aux, w, ert_idx_prefix);

    Writer *wr = NULL;
    if (mode == OUT_DIRECT) {
        int fd = open(out_fn, O_RDWR);
        if (fd < 0)
            mpi_die("cannot open the output file %s: %s.\n"
                    "With more than one MPI rank, -o must name a file on storage that all nodes share.",
                    out_fn, strerror(errno));
        if (g_rank != 0) {
            /* make sure this is the file that rank 0 has just created */
            header = (char *) malloc(info[1] + 1);
            if (header == NULL || pread_all(fd, header, info[1], 0) != 0 ||
                (int64_t) fnv1a(header, info[1]) != info[2])
                mpi_die("%s on this node is not the file that rank 0 created.\n"
                        "With more than one MPI rank, -o must name a file on storage that all nodes share.",
                        out_fn);
            free(header);
        }
        wr = new Writer(fd, info[4], fast_dir);
    }

    if (g_rank == 0) coordinator_main(aux, w, mode, wr, info[1]);
    else             worker_main(aux, w, mode, wr);

    delete wr;
    mem_worker_destroy(w, ert_idx_prefix);
    return 0;
}

#endif /* USE_MPI */
