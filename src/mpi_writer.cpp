/* mpi_writer.cpp -- write one rank's finished cohorts into a shared output
 * file. See mpi_writer.h. No MPI calls here. */
#include "mpi_writer.h"

#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#include <deque>
#include <map>

#define SPILL_IO_BUF (16 << 20)

static void fail_default(const char *msg)
{
    fprintf(stderr, "ERROR: %s\n", msg);
    abort();
}

static void (*g_on_error)(const char *msg) = fail_default;

void mpi_writer_on_error(void (*fn)(const char *msg)) { g_on_error = fn ? fn : fail_default; }

static void fail(const char *fmt, ...) __attribute__((noreturn, format(printf, 1, 2)));
static void fail(const char *fmt, ...)
{
    char msg[1024];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof(msg), fmt, ap);
    va_end(ap);
    g_on_error(msg);
    abort();   /* the handler must not return */
}

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + (double) ts.tv_nsec * 1e-9;
}

int mpi_pwrite_all(int fd, const char *buf, int64_t n, int64_t off)
{
    while (n > 0) {
        ssize_t r = pwrite(fd, buf, (size_t) n, off);
        if (r < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        buf += r;
        off += r;
        n -= r;
    }
    return 0;
}

int mpi_pread_all(int fd, char *buf, int64_t n, int64_t off)
{
    while (n > 0) {
        ssize_t r = pread(fd, buf, (size_t) n, off);
        if (r < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        if (r == 0) {
            errno = EIO;
            return -1;
        }
        buf += r;
        off += r;
        n -= r;
    }
    return 0;
}

struct WEntry {
    int64_t k, size, off;
    char *buf;          /* NULL when the data is in the spill file */
    int64_t spill_off;
    int64_t skip_head, skip_tail;   /* edge bytes that rank 0 writes instead */
};

/* Writes finished cohorts of this rank into the shared output file. A cohort is
 * submitted when it is mapped and becomes writable when its offset is known. */
struct MpiWriter {
    int fd;
    int spill_fd;                /* -1 if there is no spill file */
    bool spill_on;               /* park new cohorts in the spill file */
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

    MpiWriter(int fd_, int64_t cap_, const char *fast_dir)
        : fd(fd_), spill_fd(-1), spill_on(false), cap(cap_), ram_bytes(0), spill_end(0),
          ram_entries(0), spill_live(0), stop(false), write_s(0),
          bytes_written(0), bytes_spilled(0)
    {
        pthread_mutex_init(&mu, 0);
        pthread_cond_init(&cv, 0);
        if (fast_dir && *fast_dir) {
            char host[256] = "host", path[4096];
            gethostname(host, sizeof(host) - 1);
            snprintf(path, sizeof(path), "%s/bwa-mem3-mpi.spill.%s.%ld",
                     fast_dir, host, (long) getpid());
            spill_fd = open(path, O_RDWR | O_CREAT | O_EXCL, 0600);
            if (spill_fd < 0)
                fail("cannot create a spill file in %s: %s",
                        fast_dir, strerror(errno));
            unlink(path); /* the space is released when the process ends, however it ends */
            spill_on = true;
        }
        if (pthread_create(&tid, 0, MpiWriter::run, this) != 0)
            fail("cannot start the output thread");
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
            if (mpi_pwrite_all(spill_fd, buf, size, e.spill_off) == 0) {
                free(buf);
                e.buf = NULL;
            } else {
                fprintf(stderr, "[bwa-mem3-mpi] warning: cannot write to the spill file "
                        "(%s); keeping output in memory from now on.\n", strerror(errno));
                pthread_mutex_lock(&mu);
                --spill_live; ram_bytes += size; ++ram_entries;
                spill_on = false;  /* cohorts already parked are still read back */
                pthread_mutex_unlock(&mu);
                e.spill_off = -1;
            }
        }
        pthread_mutex_lock(&mu);
        if (e.buf == NULL) bytes_spilled += size;
        pending[k] = e;
        pthread_mutex_unlock(&mu);
    }

    /* The cohort k goes to offset off. With edge != NULL the edges of the cohort
       are not written here: they are put into *edge (MPI_EDGE_HDR bytes of header,
       then the bytes) for rank 0. */
    void set_offset(int64_t k, int64_t off, std::vector<char> *edge = NULL)
    {
        pthread_mutex_lock(&mu);
        std::map<int64_t, WEntry>::iterator it = pending.find(k);
        if (it == pending.end()) {
            pthread_mutex_unlock(&mu);
            fail("internal error: offset for unknown cohort %ld", (long) k);
        }
        WEntry e = it->second;
        pending.erase(it);
        e.off = off;
        if (edge) {
            int64_t end = off + e.size;
            int64_t a = (off + MPI_EDGE_ALIGN - 1) / MPI_EDGE_ALIGN * MPI_EDGE_ALIGN;
            if (a > end) a = end;
            int64_t b = end / MPI_EDGE_ALIGN * MPI_EDGE_ALIGN;
            if (b < a) b = a;
            e.skip_head = a - off;
            e.skip_tail = end - b;
            int64_t hdr[4] = { off, e.skip_head, b, e.skip_tail };
            edge->resize(MPI_EDGE_HDR + e.skip_head + e.skip_tail);
            memcpy(&(*edge)[0], hdr, MPI_EDGE_HDR);
            char *dst = &(*edge)[0] + MPI_EDGE_HDR;
            if (e.buf) {
                memcpy(dst, e.buf, e.skip_head);
                memcpy(dst + e.skip_head, e.buf + e.size - e.skip_tail, e.skip_tail);
            } else if (mpi_pread_all(spill_fd, dst, e.skip_head, e.spill_off) != 0 ||
                       mpi_pread_all(spill_fd, dst + e.skip_head, e.skip_tail,
                                 e.spill_off + e.size - e.skip_tail) != 0)
                fail("read from the spill file failed: %s", strerror(errno));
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
        MpiWriter *w = (MpiWriter *) arg;
        char *iobuf = NULL;
        pthread_mutex_lock(&w->mu);
        for (;;) {
            while (w->ready.empty() && !w->stop) pthread_cond_wait(&w->cv, &w->mu);
            if (w->ready.empty()) break;
            WEntry e = w->ready.front();
            w->ready.pop_front();
            pthread_mutex_unlock(&w->mu);

            double t = now();
            const int64_t body_end = e.size - e.skip_tail;
            if (e.buf) {
                if (mpi_pwrite_all(w->fd, e.buf + e.skip_head, body_end - e.skip_head,
                               e.off + e.skip_head) != 0)
                    fail("write to the output file failed: %s", strerror(errno));
                free(e.buf);
            } else {
                if (iobuf == NULL) iobuf = (char *) malloc(SPILL_IO_BUF);
                if (iobuf == NULL) fail("out of memory");
                for (int64_t done = e.skip_head; done < body_end; ) {
                    int64_t n = body_end - done < SPILL_IO_BUF ? body_end - done : SPILL_IO_BUF;
                    if (mpi_pread_all(w->spill_fd, iobuf, n, e.spill_off + done) != 0)
                        fail("read from the spill file failed: %s", strerror(errno));
                    if (mpi_pwrite_all(w->fd, iobuf, n, e.off + done) != 0)
                        fail("write to the output file failed: %s", strerror(errno));
                    done += n;
                }
            }
            t = now() - t;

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
            fail("internal error: %ld cohorts never got an offset", (long) pending.size());
        if (fsync(fd) != 0) fail("fsync of the output file failed: %s", strerror(errno));
        if (close(fd) != 0) fail("close of the output file failed: %s", strerror(errno));
        if (spill_fd >= 0) close(spill_fd);
        pthread_mutex_destroy(&mu);
        pthread_cond_destroy(&cv);
    }
};

MpiWriter *mpi_writer_open(int fd, int64_t cap, const char *spill_dir) { return new MpiWriter(fd, cap, spill_dir); }

void mpi_writer_submit(MpiWriter *w, int64_t k, char *buf, int64_t size) { w->submit(k, buf, size); }

void mpi_writer_place(MpiWriter *w, int64_t k, int64_t off, std::vector<char> *edge) { w->set_offset(k, off, edge); }

bool mpi_writer_full(MpiWriter *w) { return w->must_wait(); }

int mpi_writer_fd(const MpiWriter *w) { return w->fd; }

void mpi_writer_edge(int fd, const char *msg, int64_t n)
{
    int64_t hdr[4];
    if (n < MPI_EDGE_HDR) fail("internal error: short edge message");
    memcpy(hdr, msg, MPI_EDGE_HDR);
    if (hdr[1] < 0 || hdr[3] < 0 || MPI_EDGE_HDR + hdr[1] + hdr[3] != n)
        fail("internal error: malformed edge message");
    const char *p = msg + MPI_EDGE_HDR;
    if (mpi_pwrite_all(fd, p, hdr[1], hdr[0]) != 0 || mpi_pwrite_all(fd, p + hdr[1], hdr[3], hdr[2]) != 0)
        fail("write to the output file failed: %s", strerror(errno));
}

void mpi_writer_finish(MpiWriter *w, double *write_s, double *bytes_written, double *bytes_spilled)
{
    w->finish();
    if (write_s) *write_s = w->write_s;
    if (bytes_written) *bytes_written = (double) w->bytes_written;
    if (bytes_spilled) *bytes_spilled = (double) w->bytes_spilled;
    delete w;
}
