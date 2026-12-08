/* mpi_mem.cpp -- MPI build of `mem`: one mapping run on several nodes.
 *
 * One rank per node, each with its own threads and its own copy of the index.
 * Every rank runs the ordinary pipeline of main_mem; this file decides what
 * the pipeline reads and where its output goes.
 *
 * Input. Rank 0 walks over the read files and finds the cohort borders the
 * reader would choose (mpi_scan.h), without parsing reads, and gives whole
 * cohorts to the ranks. A rank's pipeline does not read the files: its reader
 * is opened on a pipe, and a thread per read file writes into that pipe the
 * text of the cohorts the rank was given. The reader ends a cohort where the
 * scan did, so each rank maps exactly its cohorts. Where the text comes from:
 *   - files that can be entered in the middle (plain, BGZF): every rank reads
 *     its cohorts from the files itself;
 *   - anything else (gzip, pipes): rank 0 reads the stream and sends the text.
 *
 * Read ids. The default tie-break depends on the position of a read in the
 * whole input, so rank 0 sends the position of each cohort's first read and
 * the pipeline asks for it (mem_cohort_hooks::first_read_id).
 *
 * Output. The pipeline writes into a stream that collects the SAM text of one
 * cohort (mem_cohort_hooks::cohort_written ends it). If the output is a
 * regular file, every rank writes its cohorts into it itself, at offsets that
 * rank 0 assigns in input order (mpi_writer.h), so no SAM text travels between
 * nodes. Otherwise the text goes to rank 0, which writes it in order.
 *
 * MPI is used from the main thread only (MPI_THREAD_FUNNELED): the pipeline
 * runs in a thread of its own on every rank. */
#ifdef USE_MPI

#define OMPI_SKIP_MPICXX 1
#define MPICH_SKIP_MPICXX 1
#include <mpi.h>

#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <signal.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>
#include <deque>
#include <list>
#include <map>
#include <string>
#include <vector>

#include "mpi_mem.h"
#include "mpi_scan.h"
#include "mpi_writer.h"
#include "read_source.h"
#include "fast_reader_bseq.h"

/* Largest piece of one MPI message, in bytes (MPI counts are int). Larger
 * messages go in several pieces. BWA_MEM3_MPI_PIECE_BYTES lowers it, to test
 * that path. */
#define PIECE_BYTES_MAX (1LL << 30)
/* Cohorts a rank may hold: one being written, one being mapped, one being read. */
#define MAX_HELD 3
#define FEED_BUF (1 << 20)

enum { TAG_RANGE = 1, TAG_TEXT_HDR, TAG_TEXT_DATA, TAG_DONE, TAG_SIZE, TAG_OFFSET, TAG_EDGE,
       TAG_SAM_HDR, TAG_SAM_DATA, TAG_STATS };
enum { OUT_FUNNEL = 0, OUT_DIRECT = 1 };
enum { IN_FILES = 0, IN_TEXT = 1 };

static int g_rank = 0, g_size = 1;
static int64_t g_piece = PIECE_BYTES_MAX;
static volatile int g_inited = 0, g_finalized = 0;
static std::string g_out_path;   /* the output named on the command line, "" for standard output */

/************************* start-up, shut-down, errors *************************/

static void mpi_die(const char *fmt, ...) __attribute__((noreturn, format(printf, 1, 2)));

static double mpi_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + (double) ts.tv_nsec * 1e-9;
}

static void mpi_die(const char *fmt, ...)
{
    va_list ap;
    fprintf(stderr, "[bwa-mem3-mpi rank %d] ERROR: ", g_rank);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fprintf(stderr, "\n");
    fflush(stderr);
    g_finalized = 1;   /* keep the atexit handler quiet */
    MPI_Abort(MPI_COMM_WORLD, 1);
    abort();
}

/* The program has many exit() calls on errors. Without this, the other ranks
 * would wait forever for a rank that has left. */
static void abort_job_at_exit(void)
{
    if (g_inited && !g_finalized) {
        g_finalized = 1;
        fprintf(stderr, "[bwa-mem3-mpi rank %d] exiting before the run is complete; aborting the MPI job.\n",
                g_rank);
        fflush(stderr);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

static void abort_job_on_signal(int sig)
{
    signal(sig, SIG_DFL);
    if (g_inited && !g_finalized) {
        static const char msg[] = "[bwa-mem3-mpi] fatal signal; aborting the MPI job.\n";
        const ssize_t r = write(2, msg, sizeof(msg) - 1);
        (void) r;
        g_finalized = 1;
        alarm(10);   /* in case MPI_Abort cannot complete from here */
        MPI_Abort(MPI_COMM_WORLD, 128 + sig);
    }
    raise(sig);
}

/* True if an MPI launcher started this process. Without one the program runs
 * as an ordinary process and never initialises MPI: some MPI installations
 * cannot start a lone process outside a launcher at all. */
static bool under_launcher(void)
{
    static const char *const vars[] = { "PMIX_RANK", "PMI_RANK", "PMI_FD", "OMPI_COMM_WORLD_RANK",
                                        "PMI_SIZE", "MPI_LOCALRANKID", "ALPS_APP_PE" };
    for (size_t i = 0; i < sizeof(vars) / sizeof(vars[0]); ++i)
        if (getenv(vars[i])) return true;
    return false;
}

static void writer_failed(const char *msg) { mpi_die("%s", msg); }

void mpi_mem_init(int *argc, char ***argv)
{
    int provided = 0;
    if (!under_launcher()) return;
    MPI_Init_thread(argc, argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &g_size);
    g_inited = 1;
    mpi_writer_on_error(writer_failed);
    atexit(abort_job_at_exit);
    signal(SIGABRT, abort_job_on_signal);
    signal(SIGSEGV, abort_job_on_signal);
    signal(SIGBUS, abort_job_on_signal);
    signal(SIGFPE, abort_job_on_signal);
    signal(SIGPIPE, SIG_IGN);   /* a write into a closed pipe is reported as an error instead */
    if (provided < MPI_THREAD_FUNNELED && g_rank == 0)
        fprintf(stderr, "[bwa-mem3-mpi] warning: the MPI library does not report support for threads "
                "(MPI_THREAD_FUNNELED).\n");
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

const char *mpi_mem_library(char *buf, int n)
{
    char v[MPI_MAX_LIBRARY_VERSION_STRING];
    int len = 0;
    MPI_Get_library_version(v, &len);   /* may be called before MPI_Init */
    for (int i = 0; i < len; ++i)   /* first line only */
        if (v[i] == '\n' || v[i] == ',') {
            v[i] = 0;
            break;
        }
    snprintf(buf, (size_t) n, "%s", v);
    return buf;
}

/* The layer shares out the input when there are several ranks. On one rank
 * the ordinary pipeline runs alone, unless BWA_MEM3_MPI_ONE_RANK=1 asks for
 * the layer anyway (its input and output threads then serve that one rank). */
static bool layer_active(void)
{
    if (!g_inited) return false;
    if (g_size >= 2) return true;
    const char *e = getenv("BWA_MEM3_MPI_ONE_RANK");
    return e && strcmp(e, "1") == 0;
}

void mpi_mem_output_path(const char **out_path, bool *is_o)
{
    if (!layer_active()) return;
    g_out_path = *is_o && *out_path ? *out_path : "";
    if (g_rank != 0) {
        *out_path = "/dev/null";
        *is_o = true;
    }
}

/************************* messages larger than 2 GB *************************/

/* A blob is sent as a header of four int64 {k, first_read, n_reads, nbytes}
 * followed by the data in pieces of at most g_piece bytes. */

struct Outgoing {
    int64_t hdr[4];
    char *buf;
    std::vector<MPI_Request> reqs;
};

static Outgoing *isend_blob(int dest, int tag_hdr, int tag_data, int64_t k, int64_t first_read,
                            int64_t n_reads, char *buf, int64_t nbytes)
{
    Outgoing *o = new Outgoing;
    o->hdr[0] = k;
    o->hdr[1] = first_read;
    o->hdr[2] = n_reads;
    o->hdr[3] = nbytes;
    o->buf = buf;
    MPI_Request r;
    MPI_Isend(o->hdr, 4, MPI_INT64_T, dest, tag_hdr, MPI_COMM_WORLD, &r);
    o->reqs.push_back(r);
    for (int64_t off = 0; off < nbytes; off += g_piece) {
        const int64_t n = nbytes - off < g_piece ? nbytes - off : g_piece;
        MPI_Isend(buf + off, (int) n, MPI_BYTE, dest, tag_data, MPI_COMM_WORLD, &r);
        o->reqs.push_back(r);
    }
    return o;
}

static void send_blob(int dest, int tag_hdr, int tag_data, int64_t k, int64_t n_reads, const char *buf,
                      int64_t nbytes)
{
    int64_t hdr[4] = { k, 0, n_reads, nbytes };
    MPI_Send(hdr, 4, MPI_INT64_T, dest, tag_hdr, MPI_COMM_WORLD);
    for (int64_t off = 0; off < nbytes; off += g_piece) {
        const int64_t n = nbytes - off < g_piece ? nbytes - off : g_piece;
        MPI_Send(buf + off, (int) n, MPI_BYTE, dest, tag_data, MPI_COMM_WORLD);
    }
}

static char *recv_blob(int src, int tag_hdr, int tag_data, int64_t hdr[4])
{
    MPI_Recv(hdr, 4, MPI_INT64_T, src, tag_hdr, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    const int64_t nbytes = hdr[3];
    char *buf = (char *) malloc(nbytes > 0 ? (size_t) nbytes : 1);
    if (buf == NULL) mpi_die("out of memory receiving %lld bytes", (long long) nbytes);
    for (int64_t off = 0; off < nbytes; off += g_piece) {
        const int64_t n = nbytes - off < g_piece ? nbytes - off : g_piece;
        MPI_Recv(buf + off, (int) n, MPI_BYTE, src, tag_data, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }
    return buf;
}

/************************* one rank's share of the run *************************/

struct Cohort {
    int64_t k;            /* number of the cohort in the input */
    int64_t first_read;   /* reads of the input before it */
    int64_t n_reads;
    RsPos pos[2];         /* IN_FILES: where its text starts in each file */
    int64_t len[2];       /* bytes of text per file */
    char *text;           /* IN_TEXT: the text, file 1 then file 2 */
};

struct Done {
    int64_t k, size;
    char *buf;            /* OUT_FUNNEL: the SAM text */
};

struct RankStats {
    double cohorts, reads, feed_s, starved_s, outwait_s, write_s, bytes_written, bytes_spilled;
    RankStats() : cohorts(0), reads(0), feed_s(0), starved_s(0), outwait_s(0), write_s(0),
                  bytes_written(0), bytes_spilled(0) {}
};
#define N_STATS ((int) (sizeof(RankStats) / sizeof(double)))

/* Everything a rank has around its pipeline: the threads that feed the
 * pipeline's readers, the stream that collects its output, and the queues
 * between the pipeline's threads and the main thread. */
struct Rank {
    struct Job {
        Cohort c;
        int refs;
    };

    int n_files, in_mode, out_mode;
    int feed_threads;                /* threads that inflate one file's part of a cohort */
    std::string fn[2];
    int kind[2];
    int rfd[2], wfd[2];              /* the pipes into the pipeline's readers */
    pthread_t feed_tid[2];
    pthread_mutex_t mu;
    pthread_cond_t cv;
    std::deque<Job *> q[2];          /* cohorts whose text is still to be written, per file */
    std::deque<Cohort> assigned;     /* cohorts the pipeline has not started yet */
    std::deque<Cohort> started;      /* cohorts between the process and the write step */
    std::deque<Done> done;           /* finished cohorts the main thread has not seen */
    bool closed;                     /* no more cohorts will come */
    bool pipeline_over;

    FILE *sam;                       /* the pipeline's output stream */
    char *out_buf;                   /* the text of the cohort being written */
    size_t out_len, out_cap, out_hint;
    MpiWriter *wr;

    ktp_aux_t *aux;
    mpi_mem_process_fn process;
    gzFile gfp, gfp2;
    int pipe_threads;
    pthread_t pipeline_tid;
    mem_cohort_hooks hooks;
    RankStats st;

    Rank() : n_files(1), in_mode(IN_FILES), out_mode(OUT_FUNNEL), feed_threads(1), closed(false), pipeline_over(false),
             sam(NULL), out_buf(NULL), out_len(0), out_cap(0), out_hint(1 << 20), wr(NULL), aux(NULL),
             process(NULL), gfp(NULL), gfp2(NULL), pipe_threads(1)
    {
        pthread_mutex_init(&mu, 0);
        pthread_cond_init(&cv, 0);
        rfd[0] = rfd[1] = wfd[0] = wfd[1] = -1;
        kind[0] = kind[1] = RS_STREAM;
    }

    /* ---- input: the main thread hands over cohorts ---- */

    void give(const Cohort &c)
    {
        Job *j = new Job;
        j->c = c;
        j->refs = n_files;
        pthread_mutex_lock(&mu);
        for (int i = 0; i < n_files; ++i) q[i].push_back(j);
        assigned.push_back(c);
        pthread_cond_broadcast(&cv);
        pthread_mutex_unlock(&mu);
    }

    void close_input()
    {
        pthread_mutex_lock(&mu);
        closed = true;
        pthread_cond_broadcast(&cv);
        pthread_mutex_unlock(&mu);
    }

    static void write_pipe(int fd, const char *buf, int64_t n)
    {
        while (n > 0) {
            const ssize_t r = write(fd, buf, (size_t) n);
            if (r < 0) {
                if (errno == EINTR) continue;
                mpi_die("cannot hand the reads to the pipeline: %s", strerror(errno));
            }
            buf += r;
            n -= r;
        }
    }

    struct FeedArg {
        Rank *rank;
        int file;
    };

    /* Writes the text of this rank's cohorts, one file's part, into the pipe
     * the pipeline reads that file from. */
    static void *feed(void *arg_)
    {
        FeedArg *arg = (FeedArg *) arg_;
        Rank *r = arg->rank;
        const int i = arg->file;
        delete arg;
        char *buf = (char *) malloc(FEED_BUF);
        if (buf == NULL) mpi_die("out of memory");
        double busy = 0, starved = 0;
        for (;;) {
            pthread_mutex_lock(&r->mu);
            double t = mpi_now();
            while (r->q[i].empty() && !r->closed) pthread_cond_wait(&r->cv, &r->mu);
            starved += mpi_now() - t;
            if (r->q[i].empty()) {
                pthread_mutex_unlock(&r->mu);
                break;
            }
            Job *j = r->q[i].front();
            r->q[i].pop_front();
            pthread_mutex_unlock(&r->mu);

            t = mpi_now();
            const Cohort &c = j->c;
            if (c.text) write_pipe(r->wfd[i], c.text + (i ? c.len[0] : 0), c.len[i]);
            else {
                TextIn *in = rs_open(r->fn[i].c_str(), r->kind[i], c.pos[i], r->feed_threads);
                if (in == NULL) mpi_die("cannot open %s: %s", r->fn[i].c_str(), strerror(errno));
                in->expect(c.len[i]);
                for (int64_t left = c.len[i]; left > 0;) {
                    const int64_t got = in->read(buf, left < FEED_BUF ? left : FEED_BUF);
                    if (got < 0) mpi_die("cannot read %s: %s", r->fn[i].c_str(), in->error());
                    if (got == 0)
                        mpi_die("%s on this node ends before the reads that rank 0 found in it.\n"
                                "The read files must be the same on all nodes.", r->fn[i].c_str());
                    write_pipe(r->wfd[i], buf, got);
                    left -= got;
                }
                delete in;
            }
            busy += mpi_now() - t;

            pthread_mutex_lock(&r->mu);
            if (--j->refs == 0) {
                free(j->c.text);
                delete j;
            }
            pthread_mutex_unlock(&r->mu);
        }
        close(r->wfd[i]);
        free(buf);
        pthread_mutex_lock(&r->mu);
        r->st.feed_s += busy;
        if (i == 0) r->st.starved_s = starved;
        pthread_mutex_unlock(&r->mu);
        return 0;
    }

    /* ---- the pipeline's side ---- */

    static int64_t hook_first_read_id(void *ctx)
    {
        Rank *r = (Rank *) ctx;
        pthread_mutex_lock(&r->mu);
        if (r->assigned.empty()) {
            pthread_mutex_unlock(&r->mu);
            mpi_die("internal error: the pipeline began a cohort that this rank was not given");
        }
        const Cohort c = r->assigned.front();
        r->assigned.pop_front();
        r->started.push_back(c);
        pthread_mutex_unlock(&r->mu);
        return c.first_read;
    }

    static void hook_cohort_written(void *ctx, int64_t n_reads)
    {
        Rank *r = (Rank *) ctx;
        if (fflush(r->sam) != 0) mpi_die("cannot collect the output: %s", strerror(errno));
        pthread_mutex_lock(&r->mu);
        if (r->started.empty()) {
            pthread_mutex_unlock(&r->mu);
            mpi_die("internal error: the pipeline wrote a cohort that it did not begin");
        }
        const Cohort c = r->started.front();
        r->started.pop_front();
        pthread_mutex_unlock(&r->mu);
        if (n_reads != c.n_reads)
            mpi_die("cohort %lld: the pipeline read %lld reads where rank 0 found %lld.\n"
                    "The reader and the border search disagree about this input; please report it.",
                    (long long) c.k, (long long) n_reads, (long long) c.n_reads);

        Done d;
        d.k = c.k;
        d.size = (int64_t) r->out_len;
        d.buf = r->out_buf ? r->out_buf : (char *) malloc(1);
        if (d.buf == NULL) mpi_die("out of memory");
        if (r->out_len > r->out_hint) r->out_hint = r->out_len;
        r->out_buf = NULL;
        r->out_len = r->out_cap = 0;
        if (r->out_mode == OUT_DIRECT) {
            mpi_writer_submit(r->wr, d.k, d.buf, d.size);
            d.buf = NULL;
        }
        pthread_mutex_lock(&r->mu);
        r->done.push_back(d);
        r->st.cohorts += 1;
        r->st.reads += (double) n_reads;
        pthread_mutex_unlock(&r->mu);

        /* too much output waits for its place in the file: hold the pipeline back */
        if (r->out_mode == OUT_DIRECT && mpi_writer_full(r->wr)) {
            const double t = mpi_now();
            while (mpi_writer_full(r->wr)) usleep(1000);
            pthread_mutex_lock(&r->mu);
            r->st.outwait_s += mpi_now() - t;
            pthread_mutex_unlock(&r->mu);
        }
    }

    static ssize_t sam_write(void *ctx, const char *buf, size_t n)
    {
        Rank *r = (Rank *) ctx;
        if (r->out_len + n > r->out_cap) {
            size_t cap = r->out_cap ? r->out_cap * 2 : r->out_hint + r->out_hint / 8;
            while (cap < r->out_len + n) cap *= 2;
            char *p = (char *) realloc(r->out_buf, cap);
            if (p == NULL) mpi_die("out of memory for %zu bytes of output", cap);
            r->out_buf = p;
            r->out_cap = cap;
        }
        memcpy(r->out_buf + r->out_len, buf, n);
        r->out_len += n;
        return (ssize_t) n;
    }

    /* Runs the pipeline on this rank's cohorts: its readers on the pipes, its
     * output into the collecting stream. */
    static void *pipeline(void *arg)
    {
        Rank *r = (Rank *) arg;
        ktp_aux_t *aux = r->aux;
        fast_reader_t *const fr1 = aux->fr1, *const fr2 = aux->fr2;
        void *const frks = aux->frks, *const frks2 = aux->frks2;
        FILE *const fp = aux->fp;
        const char *err = NULL;

        /* opening a reader looks at the first bytes: this waits for the first cohort */
        aux->fr1 = fast_reader_dopen(r->rfd[0], &err);
        if (aux->fr1 == NULL) mpi_die("cannot open the reader: %s", err ? err : "unknown error");
        fast_reader_set_prompt(aux->fr1, 1);   /* a cohort must not wait for the next one's text */
        aux->frks = fast_kseq_init(aux->fr1);
        if (r->n_files == 2) {
            aux->fr2 = fast_reader_dopen(r->rfd[1], &err);
            if (aux->fr2 == NULL) mpi_die("cannot open the reader: %s", err ? err : "unknown error");
            fast_reader_set_prompt(aux->fr2, 1);
            aux->frks2 = fast_kseq_init(aux->fr2);
        }
        if (aux->frks == NULL || (r->n_files == 2 && aux->frks2 == NULL)) mpi_die("out of memory");
        aux->fp = r->sam;
        aux->cohort_hooks = &r->hooks;
        aux->cohort_hooks_ctx = r;

        r->process(aux, r->gfp, r->gfp2, r->pipe_threads);

        if (fflush(r->sam) != 0) mpi_die("cannot collect the output: %s", strerror(errno));
        aux->cohort_hooks = NULL;
        aux->cohort_hooks_ctx = NULL;
        aux->fp = fp;
        fast_kseq_destroy(aux->frks);
        fast_reader_close(aux->fr1);   /* closes the pipe */
        if (r->n_files == 2) {
            fast_kseq_destroy(aux->frks2);
            fast_reader_close(aux->fr2);
        }
        aux->fr1 = fr1;
        aux->fr2 = fr2;
        aux->frks = frks;
        aux->frks2 = frks2;

        pthread_mutex_lock(&r->mu);
        const bool clean = r->assigned.empty() && r->started.empty() && r->out_len == 0;
        r->pipeline_over = true;
        pthread_mutex_unlock(&r->mu);
        if (!clean)
            mpi_die("the pipeline ended before all cohorts of this rank were mapped.\n"
                    "The reader and the border search disagree about this input; please report it.");
        return 0;
    }

    void start(ktp_aux_t *aux_, mpi_mem_process_fn process_, gzFile gfp_, gzFile gfp2_, int pipe_threads_)
    {
        aux = aux_;
        process = process_;
        gfp = gfp_;
        gfp2 = gfp2_;
        pipe_threads = pipe_threads_;
        hooks.first_read_id = hook_first_read_id;
        hooks.cohort_written = hook_cohort_written;
        cookie_io_functions_t io = { NULL, sam_write, NULL, NULL };
        sam = fopencookie(this, "w", io);
        if (sam == NULL) mpi_die("cannot create the output stream");
        setvbuf(sam, NULL, _IOFBF, 1 << 20);
        for (int i = 0; i < n_files; ++i) {
            int p[2];
            if (pipe(p) != 0) mpi_die("cannot create a pipe: %s", strerror(errno));
            rfd[i] = p[0];
            wfd[i] = p[1];
#ifdef F_SETPIPE_SZ
            (void) fcntl(wfd[i], F_SETPIPE_SZ, 1 << 20);   /* fewer wake-ups; fine if refused */
#endif
            FeedArg *a = new FeedArg;
            a->rank = this;
            a->file = i;
            if (pthread_create(&feed_tid[i], 0, feed, a) != 0) mpi_die("cannot start a thread");
        }
        if (pthread_create(&pipeline_tid, 0, pipeline, this) != 0) mpi_die("cannot start a thread");
    }

    bool pop_done(Done *d)
    {
        pthread_mutex_lock(&mu);
        const bool ok = !done.empty();
        if (ok) {
            *d = done.front();
            done.pop_front();
        }
        pthread_mutex_unlock(&mu);
        return ok;
    }

    bool over()
    {
        pthread_mutex_lock(&mu);
        const bool r = pipeline_over && done.empty();
        pthread_mutex_unlock(&mu);
        return r;
    }

    void finish()
    {
        pthread_join(pipeline_tid, 0);
        for (int i = 0; i < n_files; ++i) pthread_join(feed_tid[i], 0);
        fclose(sam);
        if (wr) mpi_writer_finish(wr, &st.write_s, &st.bytes_written, &st.bytes_spilled);
        wr = NULL;
    }
};

/* On a rank other than 0: cohort k has got its place; hand its edges to rank 0. */
static void place_and_send_edges(MpiWriter *wr, int64_t k, int64_t off)
{
    std::vector<char> edge;
    mpi_writer_place(wr, k, off, &edge);
    MPI_Send(&edge[0], (int) edge.size(), MPI_BYTE, 0, TAG_EDGE, MPI_COMM_WORLD);
}

/* On rank 0: write the edges of one cohort of another rank, if a message is there. */
static bool recv_edges(int fd, bool block)
{
    MPI_Status ms;
    int flag = 1, n = 0;
    if (block) MPI_Probe(MPI_ANY_SOURCE, TAG_EDGE, MPI_COMM_WORLD, &ms);
    else MPI_Iprobe(MPI_ANY_SOURCE, TAG_EDGE, MPI_COMM_WORLD, &flag, &ms);
    if (!flag) return false;
    MPI_Get_count(&ms, MPI_BYTE, &n);
    std::vector<char> edge((size_t) n);
    MPI_Recv(&edge[0], n, MPI_BYTE, ms.MPI_SOURCE, TAG_EDGE, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    mpi_writer_edge(fd, &edge[0], n);
    return true;
}

/************************* ranks 1..N-1 *************************/

static void worker_main(Rank &rk)
{
    bool told_done = false;
    int64_t awaiting = 0;   /* own cohorts whose offset has not arrived */

    for (;;) {
        bool progress = false;
        for (;;) {   /* take what rank 0 has sent */
            MPI_Status ms;
            int flag = 0;
            MPI_Iprobe(0, MPI_ANY_TAG, MPI_COMM_WORLD, &flag, &ms);
            if (!flag) break;
            progress = true;
            if (ms.MPI_TAG == TAG_RANGE) {
                int64_t m[9];
                MPI_Recv(m, 9, MPI_INT64_T, 0, TAG_RANGE, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                Cohort c;
                c.k = m[0]; c.first_read = m[1]; c.n_reads = m[2];
                c.pos[0].a = m[3]; c.pos[0].b = m[4]; c.len[0] = m[5];
                c.pos[1].a = m[6]; c.pos[1].b = m[7]; c.len[1] = m[8];
                c.text = NULL;
                rk.give(c);
            } else if (ms.MPI_TAG == TAG_TEXT_HDR) {
                /* two numbers (bytes of text per file), then the text */
                int64_t hdr[4], len[2];
                char *buf = recv_blob(0, TAG_TEXT_HDR, TAG_TEXT_DATA, hdr);
                memcpy(len, buf, sizeof(len));
                memmove(buf, buf + sizeof(len), (size_t) (len[0] + len[1]));
                Cohort c;
                memset(&c, 0, sizeof(c));
                c.k = hdr[0]; c.first_read = hdr[1]; c.n_reads = hdr[2];
                c.len[0] = len[0]; c.len[1] = len[1];
                c.text = buf;
                rk.give(c);
            } else if (ms.MPI_TAG == TAG_OFFSET) {
                int64_t msg[2];
                MPI_Recv(msg, 2, MPI_INT64_T, 0, TAG_OFFSET, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                place_and_send_edges(rk.wr, msg[0], msg[1]);
                --awaiting;
            } else if (ms.MPI_TAG == TAG_DONE) {
                MPI_Recv(0, 0, MPI_BYTE, 0, TAG_DONE, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                told_done = true;
                rk.close_input();
            } else mpi_die("internal error: unexpected message tag %d", ms.MPI_TAG);
        }

        Done d;
        while (rk.pop_done(&d)) {
            progress = true;
            if (rk.out_mode == OUT_DIRECT) {
                int64_t msg[2] = { d.k, d.size };
                MPI_Send(msg, 2, MPI_INT64_T, 0, TAG_SIZE, MPI_COMM_WORLD);
                ++awaiting;
            } else {
                send_blob(0, TAG_SAM_HDR, TAG_SAM_DATA, d.k, 0, d.buf, d.size);
                free(d.buf);
            }
        }
        if (told_done && awaiting == 0 && rk.over()) break;
        if (!progress) usleep(200);
    }
    rk.finish();
    MPI_Send(&rk.st, N_STATS, MPI_DOUBLE, 0, TAG_STATS, MPI_COMM_WORLD);
}

/************************* rank 0 *************************/

/* Finds the cohorts ahead of the dispatcher. */
struct Scanner {
    FqScan *scan;
    int64_t task_size;
    pthread_t tid;
    pthread_mutex_t mu;
    pthread_cond_t cv;
    std::deque<Cohort> q;
    bool eof;
    double busy_s, blocked_s;
    int64_t cohorts, reads;

    Scanner(FqScan *scan_, int64_t task_size_)
        : scan(scan_), task_size(task_size_), eof(false), busy_s(0), blocked_s(0), cohorts(0), reads(0)
    {
        pthread_mutex_init(&mu, 0);
        pthread_cond_init(&cv, 0);
        if (pthread_create(&tid, 0, Scanner::run, this) != 0) mpi_die("cannot start a thread");
    }

    static void *run(void *arg)
    {
        Scanner *s = (Scanner *) arg;
        for (;;) {
            ScanCohort sc;
            double t = mpi_now();
            const int r = fq_scan_next(s->scan, s->task_size, &sc);
            t = mpi_now() - t;
            if (r < 0) mpi_die("%s", fq_scan_error(s->scan));
            pthread_mutex_lock(&s->mu);
            s->busy_s += t;
            if (r == 0) {
                s->eof = true;
                pthread_mutex_unlock(&s->mu);
                break;
            }
            Cohort c;
            c.k = s->cohorts;
            c.first_read = s->reads;
            c.n_reads = sc.n_reads;
            c.pos[0] = sc.pos[0]; c.pos[1] = sc.pos[1];
            c.len[0] = sc.len[0]; c.len[1] = sc.len[1];
            c.text = sc.text;
            s->cohorts += 1;
            s->reads += sc.n_reads;
            t = mpi_now();
            while (s->q.size() >= 2) pthread_cond_wait(&s->cv, &s->mu);
            s->blocked_s += mpi_now() - t;
            s->q.push_back(c);
            pthread_mutex_unlock(&s->mu);
        }
        return 0;
    }

    bool try_pop(Cohort *c)
    {
        pthread_mutex_lock(&mu);
        const bool ok = !q.empty();
        if (ok) {
            *c = q.front();
            q.pop_front();
            pthread_cond_broadcast(&cv);
        }
        pthread_mutex_unlock(&mu);
        return ok;
    }
    bool has_cohort()
    {
        pthread_mutex_lock(&mu);
        const bool r = !q.empty();
        pthread_mutex_unlock(&mu);
        return r;
    }
    bool finished()
    {
        pthread_mutex_lock(&mu);
        const bool r = eof && q.empty();
        pthread_mutex_unlock(&mu);
        return r;
    }
};

static void print_report(const std::vector<RankStats> &st, const Scanner &sc, double wall, const Rank &rk)
{
    double reads = 0;
    fprintf(stderr, "\n[bwa-mem3-mpi] ---------------- run summary ----------------\n");
    fprintf(stderr, "[bwa-mem3-mpi] ranks: %d, output: %s\n", g_size,
            rk.out_mode == OUT_DIRECT ? "every rank writes into the output file"
                                      : "sent to rank 0 (the output is not a regular file)");
    if (rk.in_mode == IN_FILES)
        fprintf(stderr, "[bwa-mem3-mpi] input: every rank reads its cohorts from the read files (%s)\n",
                rs_kind_name(rk.kind[0]));
    else
        fprintf(stderr, "[bwa-mem3-mpi] input: rank 0 reads the stream and sends the text\n");
    fprintf(stderr, "[bwa-mem3-mpi] %4s %8s %12s %9s %9s %9s %9s %11s %11s\n", "rank", "cohorts", "reads",
            "feed_s", "starved_s", "outwait_s", "write_s", "written_GB", "spilled_GB");
    for (size_t r = 0; r < st.size(); ++r) {
        const RankStats &s = st[r];
        reads += s.reads;
        fprintf(stderr, "[bwa-mem3-mpi] %4d %8.0f %12.0f %9.1f %9.1f %9.1f %9.1f %11.3f %11.3f\n", (int) r,
                s.cohorts, s.reads, s.feed_s, s.starved_s, s.outwait_s, s.write_s, s.bytes_written / 1e9,
                s.bytes_spilled / 1e9);
    }
    fprintf(stderr, "[bwa-mem3-mpi] border search on rank 0: %.1f s busy, %.1f s waiting for the ranks, "
            "%lld cohorts\n", sc.busy_s, sc.blocked_s, (long long) sc.cohorts);
    fprintf(stderr, "[bwa-mem3-mpi] mapping phase: %.1f s wall, %.0f reads, %.0f reads/s\n", wall, reads,
            wall > 0 ? reads / wall : 0);
    fprintf(stderr, "[bwa-mem3-mpi] (starved_s high: the ranks waited for input; border search waiting "
            "high: mapping is the limit;\n[bwa-mem3-mpi]  outwait_s high: output is the limit)\n");
    fprintf(stderr, "[bwa-mem3-mpi] ---------------------------------------------\n\n");
}

static void coordinator_main(Rank &rk, FqScan *scan, int64_t task_size, FILE *out, int64_t header_len)
{
    const double t_start = mpi_now();
    Scanner scanner(scan, task_size);

    std::vector<int> held((size_t) g_size, 0);   /* cohorts given to a rank, not yet finished */
    std::vector<int64_t> csize;                  /* SAM bytes per cohort, -1 = not finished */
    std::vector<int> owner;
    std::map<int64_t, char *> funnel;            /* finished cohorts waiting for their turn */
    int64_t edges_due = 0;                       /* edge messages still to come */
    std::list<Outgoing *> outgoing;
    int64_t next_k = 0;                          /* first cohort not yet placed in the output */
    int64_t offset = header_len;
    const int64_t window = (int64_t) MAX_HELD * g_size + 2;
    bool done_sent = false;
    const int out_fd = rk.wr ? mpi_writer_fd(rk.wr) : -1;

    for (;;) {
        bool progress = false;

        /* hand out cohorts */
        while ((int64_t) csize.size() - next_k < window && scanner.has_cohort()) {
            int r = -1;
            for (int i = 1; i <= g_size; ++i) {   /* least loaded rank; rank 0 last */
                const int c = i % g_size;
                if (held[c] < MAX_HELD && (r < 0 || held[c] < held[r])) r = c;
            }
            if (r < 0) break;
            Cohort c;
            if (!scanner.try_pop(&c)) break;
            csize.push_back(-1);
            owner.push_back(r);
            ++held[r];
            if (r == 0) rk.give(c);
            else if (c.text) {
                const int64_t nbytes = (int64_t) sizeof(c.len) + c.len[0] + c.len[1];
                char *buf = (char *) malloc((size_t) nbytes);
                if (buf == NULL) mpi_die("out of memory");
                memcpy(buf, c.len, sizeof(c.len));
                memcpy(buf + sizeof(c.len), c.text, (size_t) (c.len[0] + c.len[1]));
                free(c.text);
                outgoing.push_back(isend_blob(r, TAG_TEXT_HDR, TAG_TEXT_DATA, c.k, c.first_read, c.n_reads,
                                              buf, nbytes));
            } else {
                int64_t m[9] = { c.k, c.first_read, c.n_reads, c.pos[0].a, c.pos[0].b, c.len[0],
                                 c.pos[1].a, c.pos[1].b, c.len[1] };
                MPI_Send(m, 9, MPI_INT64_T, r, TAG_RANGE, MPI_COMM_WORLD);
            }
            progress = true;
        }

        if (!done_sent && scanner.finished()) {
            for (int r = 1; r < g_size; ++r) MPI_Send(0, 0, MPI_BYTE, r, TAG_DONE, MPI_COMM_WORLD);
            rk.close_input();
            done_sent = true;
            progress = true;
        }

        /* finished cohorts of the other ranks */
        for (;;) {
            int flag = 0;
            MPI_Status ms;
            MPI_Iprobe(MPI_ANY_SOURCE, rk.out_mode == OUT_DIRECT ? TAG_SIZE : TAG_SAM_HDR, MPI_COMM_WORLD,
                       &flag, &ms);
            if (!flag) break;
            const int src = ms.MPI_SOURCE;
            if (rk.out_mode == OUT_DIRECT) {
                int64_t msg[2];
                MPI_Recv(msg, 2, MPI_INT64_T, src, TAG_SIZE, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                csize[(size_t) msg[0]] = msg[1];
            } else {
                int64_t hdr[4];
                char *buf = recv_blob(src, TAG_SAM_HDR, TAG_SAM_DATA, hdr);
                csize[(size_t) hdr[0]] = hdr[3];
                funnel[hdr[0]] = buf;
            }
            --held[src];
            progress = true;
        }

        /* edges of cohorts that other ranks are writing */
        while (edges_due > 0 && recv_edges(out_fd, false)) {
            --edges_due;
            progress = true;
        }

        /* finished cohorts of rank 0 itself */
        Done d;
        while (rk.pop_done(&d)) {
            csize[(size_t) d.k] = d.size;
            if (rk.out_mode == OUT_FUNNEL) funnel[d.k] = d.buf;
            --held[0];
            progress = true;
        }

        /* place cohorts in the output, in input order */
        while (next_k < (int64_t) csize.size() && csize[(size_t) next_k] >= 0) {
            const int64_t size = csize[(size_t) next_k];
            if (rk.out_mode == OUT_DIRECT) {
                if (owner[(size_t) next_k] == 0) mpi_writer_place(rk.wr, next_k, offset, NULL);
                else {
                    int64_t msg[2] = { next_k, offset };
                    MPI_Send(msg, 2, MPI_INT64_T, owner[(size_t) next_k], TAG_OFFSET, MPI_COMM_WORLD);
                    ++edges_due;
                }
            } else {
                char *buf = funnel[next_k];
                funnel.erase(next_k);
                if (size > 0 && fwrite(buf, 1, (size_t) size, out) != (size_t) size)
                    mpi_die("write to the output failed: %s", strerror(errno));
                free(buf);
            }
            offset += size;
            ++next_k;
            progress = true;
        }

        /* release messages that have been delivered */
        for (std::list<Outgoing *>::iterator it = outgoing.begin(); it != outgoing.end();) {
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

        if (done_sent && next_k == (int64_t) csize.size() && outgoing.empty() && rk.over()) break;
        if (!progress) usleep(200);
    }

    pthread_join(scanner.tid, 0);
    if (rk.out_mode == OUT_DIRECT)
        for (; edges_due > 0; --edges_due) recv_edges(out_fd, true);
    else if (fflush(out) != 0) mpi_die("write to the output failed: %s", strerror(errno));
    rk.finish();
    rk.aux->n_processed = scanner.reads;

    std::vector<RankStats> st((size_t) g_size);
    st[0] = rk.st;
    for (int r = 1; r < g_size; ++r)
        MPI_Recv(&st[(size_t) r], N_STATS, MPI_DOUBLE, r, TAG_STATS, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    print_report(st, scanner, mpi_now() - t_start, rk);
}

/************************* entry point *************************/

static uint64_t fnv1a(const char *p, int64_t n)
{
    uint64_t h = 1469598103934665603ULL;
    for (int64_t i = 0; i < n; ++i) {
        h ^= (unsigned char) p[i];
        h *= 1099511628211ULL;
    }
    return h;
}

/* A positive whole number from the environment, or dflt. */
static int64_t env_i64(const char *name, int64_t dflt, int64_t max)
{
    const char *e = getenv(name);
    if (e == NULL || *e == 0) return dflt;
    char *end = NULL;
    errno = 0;
    const long long v = strtoll(e, &end, 10);
    if (errno != 0 || *end != 0 || v < 1 || v > max) {
        if (g_rank == 0)
            fprintf(stderr, "[bwa-mem3-mpi] warning: %s=%s is not a number from 1 to %lld; ignored.\n", name,
                    e, (long long) max);
        return dflt;
    }
    return v;
}

int mpi_mem_run(ktp_aux_t *aux, mpi_mem_process_fn process, gzFile gfp, gzFile gfp2, int pipe_threads,
                const char *in1, const char *in2)
{
    if (!layer_active()) return process(aux, gfp, gfp2, pipe_threads);

    const mem_opt_t *opt = aux->opt;
    const char *unsupported =
        aux->legacy_reader ? "--legacy-reader"
        : opt->bam_mode ? "--bam"
        : opt->meth_mode ? "--meth"
        : (opt->mate_concordant_window == -1 && aux->pes0 == NULL)
              ? "--fast or --extend-mate-concordant without -I (the insert size estimate is carried "
                "from one cohort to the next)"
              : NULL;
    if (unsupported) {
        if (g_rank == 0)
            mpi_die("%s is not supported on more than one MPI rank yet%s.", unsupported,
                    g_size < 2 ? " (BWA_MEM3_MPI_ONE_RANK=1 is set)" : "");
        MPI_Barrier(MPI_COMM_WORLD);   /* rank 0 ends the job */
    }

    Rank rk;
    rk.n_files = aux->frks2 ? 2 : 1;
    rk.fn[0] = in1 ? in1 : "";
    rk.fn[1] = rk.n_files == 2 && in2 ? in2 : "";

    /* Rank 0 decides how input and output are done and tells the others.
     * info: output mode, header length, header checksum, message piece size,
     * output memory cap, input mode, kind of read file 1 and 2. */
    int64_t info[8] = { OUT_FUNNEL, 0, 0, PIECE_BYTES_MAX, 4096LL << 20, IN_TEXT, RS_STREAM, RS_STREAM };
    char spill_dir[4096] = "";
    FILE *const out = aux->fp;
    if (g_rank == 0) {
        struct stat sb;
        info[3] = env_i64("BWA_MEM3_MPI_PIECE_BYTES", PIECE_BYTES_MAX, PIECE_BYTES_MAX);
        info[4] = env_i64("BWA_MEM3_MPI_OUTBUF_MB", 4096, 1LL << 30) * (1LL << 20);
        const int k1 = rs_kind(rk.fn[0].c_str());
        const int k2 = rk.n_files == 2 ? rs_kind(rk.fn[1].c_str()) : RS_PLAIN;
        if (k1 != RS_STREAM && k2 != RS_STREAM && env_i64("BWA_MEM3_MPI_SEND_TEXT", 0, 1) == 0) {
            info[5] = IN_FILES;
            info[6] = k1;
            info[7] = rk.n_files == 2 ? k2 : RS_STREAM;
        }
        if (fflush(out) != 0) mpi_die("write to the output failed: %s", strerror(errno));
        if (!g_out_path.empty() && fstat(fileno(out), &sb) == 0 && S_ISREG(sb.st_mode)) {
            if (fsync(fileno(out)) != 0) mpi_die("fsync of %s failed: %s", g_out_path.c_str(), strerror(errno));
            info[0] = OUT_DIRECT;
            info[1] = (int64_t) ftello(out);
            char *header = (char *) malloc((size_t) info[1] + 1);
            const int fd = open(g_out_path.c_str(), O_RDONLY);
            if (header == NULL || fd < 0 || mpi_pread_all(fd, header, info[1], 0) != 0)
                mpi_die("cannot read back the header of %s: %s", g_out_path.c_str(), strerror(errno));
            close(fd);
            info[2] = (int64_t) fnv1a(header, info[1]);
            free(header);
        }
    }
    MPI_Bcast(info, 8, MPI_INT64_T, 0, MPI_COMM_WORLD);
    rk.out_mode = (int) info[0];
    g_piece = info[3];
    rk.in_mode = (int) info[5];
    rk.kind[0] = (int) info[6];
    rk.kind[1] = (int) info[7];
    if (rk.in_mode == IN_FILES && g_rank != 0
        && (rs_kind(rk.fn[0].c_str()) != rk.kind[0]
            || (rk.n_files == 2 && rs_kind(rk.fn[1].c_str()) != rk.kind[1])))
        mpi_die("cannot read the read files on this node. Every rank reads plain and BGZF read files\n"
                "itself, so they must be on storage that all nodes share (or set BWA_MEM3_MPI_SEND_TEXT=1).");
    /* a rank's own setting of the spill directory wins over the one of rank 0 */
    if (g_rank == 0 && getenv("BWA_MEM3_MPI_SPILL_DIR"))
        snprintf(spill_dir, sizeof(spill_dir), "%s", getenv("BWA_MEM3_MPI_SPILL_DIR"));
    MPI_Bcast(spill_dir, (int) sizeof(spill_dir), MPI_CHAR, 0, MPI_COMM_WORLD);
    if (getenv("BWA_MEM3_MPI_SPILL_DIR"))
        snprintf(spill_dir, sizeof(spill_dir), "%s", getenv("BWA_MEM3_MPI_SPILL_DIR"));

    /* BGZF: threads per read file that inflate for the border search on rank 0,
     * and half as many per file for a rank's own cohorts. */
    const int scan_threads = (int) env_i64("BWA_MEM3_MPI_INFLATE_THREADS", 8, 64);
    rk.feed_threads = scan_threads > 1 ? scan_threads / 2 : 1;

    if (rk.out_mode == OUT_DIRECT) {
        const int fd = open(g_out_path.c_str(), O_RDWR);
        if (fd < 0)
            mpi_die("cannot open the output file %s: %s.\n"
                    "With more than one MPI rank, -o must name a file on storage that all nodes share.",
                    g_out_path.c_str(), strerror(errno));
        if (g_rank != 0) {   /* make sure this is the file that rank 0 has just created */
            char *header = (char *) malloc((size_t) info[1] + 1);
            if (header == NULL || mpi_pread_all(fd, header, info[1], 0) != 0
                || (int64_t) fnv1a(header, info[1]) != info[2])
                mpi_die("%s on this node is not the file that rank 0 created.\n"
                        "With more than one MPI rank, -o must name a file on storage that all nodes share.",
                        g_out_path.c_str());
            free(header);
        }
        rk.wr = mpi_writer_open(fd, info[4], spill_dir);
    } else if (g_rank == 0 && g_out_path.empty())
        fprintf(stderr, "[bwa-mem3-mpi] warning: the output goes through standard output of the MPI launcher;\n"
                "[bwa-mem3-mpi] launchers are not made for that amount of data. Use -o.\n");

    FqScan *scan = NULL;
    if (g_rank == 0) {
        const RsPos p0 = { 0, 0 };
        TextIn *s1, *s2 = NULL;
        if (rk.in_mode == IN_FILES) {
            s1 = rs_open(rk.fn[0].c_str(), rk.kind[0], p0, scan_threads);
            if (rk.n_files == 2) s2 = rs_open(rk.fn[1].c_str(), rk.kind[1], p0, scan_threads);
            if (s1 == NULL || (rk.n_files == 2 && s2 == NULL))
                mpi_die("cannot open the read files: %s", strerror(errno));
        } else {
            s1 = rs_wrap_reader(aux->fr1);
            if (rk.n_files == 2) s2 = rs_wrap_reader(aux->fr2);
        }
        /* reading and inflating run ahead of the border search, per file */
        s1 = rs_read_ahead(s1, 32 << 20, 4);
        if (s2) s2 = rs_read_ahead(s2, 32 << 20, 4);
        scan = fq_scan_open(s1, rk.fn[0].c_str(), s2, rk.fn[1].c_str(), rk.in_mode == IN_TEXT);
    }

    rk.start(aux, process, gfp, gfp2, pipe_threads);
    if (g_rank == 0) coordinator_main(rk, scan, aux->task_size, out, info[1]);
    else worker_main(rk);
    if (scan) fq_scan_close(scan);
    return 0;
}

#endif /* USE_MPI */
