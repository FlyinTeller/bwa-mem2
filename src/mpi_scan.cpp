/* mpi_scan.cpp -- find the cohort borders of FASTQ input without parsing
 * reads. See mpi_scan.h. */
#include "mpi_scan.h"

#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <deque>
#include <string>
#include <vector>

/* Walks over the lines of one FASTQ file. */
struct FqFile {
    TextIn *src;
    std::string name;
    bool keep;          /* keep the text since the last release() */
    std::vector<char> buf;
    int64_t base;       /* text offset of buf[0] */
    size_t len, pos;
    size_t mark;        /* with keep: start of the text that is still needed */
    bool eof;
    std::string err;
    pthread_mutex_t *src_mu;   /* held around src->read() if another thread asks src for positions */

    FqFile() : src(NULL), keep(false), base(0), len(0), pos(0), mark(0), eof(false), src_mu(NULL) {}
    ~FqFile() { delete src; }

    int64_t offset() const { return base + (int64_t) pos; }
    const char *kept() const { return &buf[mark]; }
    size_t kept_len() const { return pos - mark; }
    void release() { mark = pos; }

    /* Next line: its length without the line end; -1 at the end, -2 on error. */
    int64_t line(char *first)
    {
        for (;;) {
            char *b = &buf[0];
            char *nl = len > pos ? (char *) memchr(b + pos, '\n', len - pos) : NULL;
            if (nl || (eof && len > pos)) {
                const size_t end = nl ? (size_t) (nl - b) : len;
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
                base += (int64_t) from;
                len -= from;
                pos -= from;
                mark = 0;
            }
            if (len == buf.size()) {
                buf.resize(buf.size() * 2);
                b = &buf[0];
            }
            if (src_mu) pthread_mutex_lock(src_mu);
            const int64_t r = src->read(b + len, (int64_t) (buf.size() - len));
            if (src_mu) pthread_mutex_unlock(src_mu);
            if (r < 0) {
                err = name + ": " + src->error();
                return -2;
            }
            if (r == 0) eof = true;
            len += (size_t) r;
        }
    }

    /* Next read: 1 and its number of bases, 0 at the end, -1 on error. */
    int next(int64_t *bases)
    {
        char c1 = 0, c3 = 0, c = 0;
        int64_t l1, l2, l3, l4;
        do l1 = line(&c1);
        while (l1 == 0);   /* empty lines between reads */
        if (l1 == -1) return 0;
        if (l1 == -2) return -1;
        l2 = line(&c);
        l3 = line(&c3);
        l4 = line(&c);
        if (l2 == -2 || l3 == -2 || l4 == -2) return -1;
        if (c1 != '@' || l2 < 0 || l3 < 1 || c3 != '+' || l4 != l2) {
            char at[64];
            snprintf(at, sizeof(at), "%lld", (long long) offset());
            err = name + ", near byte " + at + " of its text: not FASTQ with four lines per read"
                  + (c1 == '>' ? " (FASTA is not supported on several ranks)" : "");
            return -1;
        }
        *bases = l2;
        return 1;
    }
};

/* Seekable input: one thread per file walks over its reads and passes on, in
 * blocks, the number of bases and the bytes of text of each read. The cohort
 * borders are then found from those numbers alone. */
#define WALK_BLOCK 8192   /* reads per block */
#define WALK_QUEUE 64     /* blocks a walker may be ahead */

struct WalkBlock {
    std::vector<uint32_t> bases, span;   /* per read; span: text from the end of the read before */
};

struct Walker {
    FqFile *f;
    pthread_t tid;
    pthread_mutex_t mu, src_mu;
    pthread_cond_t cv;
    std::deque<WalkBlock *> q;
    bool done, failed, stop, started;
    WalkBlock *cur;   /* the consumer's block and its place in it */
    size_t cur_i;

    Walker() : f(NULL), done(false), failed(false), stop(false), started(false), cur(NULL), cur_i(0)
    {
        pthread_mutex_init(&mu, 0);
        pthread_mutex_init(&src_mu, 0);
        pthread_cond_init(&cv, 0);
    }
    ~Walker()
    {
        if (started) {
            pthread_mutex_lock(&mu);
            stop = true;
            pthread_cond_broadcast(&cv);
            pthread_mutex_unlock(&mu);
            pthread_join(tid, 0);
        }
        delete cur;
        for (size_t i = 0; i < q.size(); ++i) delete q[i];
        pthread_mutex_destroy(&mu);
        pthread_mutex_destroy(&src_mu);
        pthread_cond_destroy(&cv);
    }

    static void *run(void *arg)
    {
        Walker *w = (Walker *) arg;
        int64_t at = w->f->offset();
        for (bool last = false; !last;) {
            WalkBlock *b = new WalkBlock;
            b->bases.reserve(WALK_BLOCK);
            b->span.reserve(WALK_BLOCK);
            bool failed = false;
            while (b->bases.size() < WALK_BLOCK) {
                int64_t l = 0;
                const int r = w->f->next(&l);
                if (r <= 0) {
                    failed = r < 0;
                    last = true;
                    break;
                }
                const int64_t end = w->f->offset();
                if (l > 0x7fffffff || end - at > 0x7fffffff) {
                    w->f->err = w->f->name + ": a read of more than 2 GB";
                    failed = last = true;
                    break;
                }
                b->bases.push_back((uint32_t) l);
                b->span.push_back((uint32_t) (end - at));
                at = end;
            }
            pthread_mutex_lock(&w->mu);
            while (w->q.size() >= WALK_QUEUE && !w->stop) pthread_cond_wait(&w->cv, &w->mu);
            if (w->stop) last = true;
            w->q.push_back(b);   /* the reads before an error are still valid */
            if (last) {
                w->failed = failed;
                w->done = true;
            }
            pthread_cond_broadcast(&w->cv);
            pthread_mutex_unlock(&w->mu);
        }
        return 0;
    }

    void start(FqFile *f_)
    {
        f = f_;
        f->src_mu = &src_mu;
        started = pthread_create(&tid, 0, run, this) == 0;
    }

    /* The next read: 1, or 0 at the end, or -1 on error (f->err). */
    int next(int64_t *bases, int64_t *span)
    {
        while (cur == NULL || cur_i == cur->bases.size()) {
            delete cur;
            cur = NULL;
            cur_i = 0;
            pthread_mutex_lock(&mu);
            while (q.empty() && !done) pthread_cond_wait(&cv, &mu);
            if (!q.empty()) {
                cur = q.front();
                q.pop_front();
                pthread_cond_broadcast(&cv);
            }
            const bool bad = failed;
            pthread_mutex_unlock(&mu);
            if (cur == NULL) return bad ? -1 : 0;
        }
        *bases = cur->bases[cur_i];
        *span = cur->span[cur_i];
        ++cur_i;
        return 1;
    }
    RsPos pos_of(int64_t t)
    {
        pthread_mutex_lock(&src_mu);
        f->src->forget(t);
        const RsPos p = f->src->pos_of(t);
        pthread_mutex_unlock(&src_mu);
        return p;
    }
};

struct FqScan {
    FqFile f[2];
    Walker w[2];       /* used unless the text is kept */
    int64_t at[2];     /* with walkers: text offset of the next cohort */
    bool walking;
    int n_files;
    std::string err;
};

FqScan *fq_scan_open(TextIn *src1, const char *name1, TextIn *src2, const char *name2, bool keep_text)
{
    FqScan *s = new FqScan;
    s->n_files = src2 ? 2 : 1;
    s->f[0].src = src1;
    s->f[0].name = name1 ? name1 : "input";
    s->f[1].src = src2;
    s->f[1].name = name2 ? name2 : "input";
    for (int i = 0; i < s->n_files; ++i) {
        s->f[i].keep = keep_text;
        s->f[i].buf.resize(keep_text ? (64u << 20) : (16u << 20));
        s->at[i] = 0;
    }
    s->walking = !keep_text;
    if (s->walking) {
        for (int i = 0; i < s->n_files; ++i) s->w[i].start(&s->f[i]);
        if (!s->w[0].started || (s->n_files == 2 && !s->w[1].started)) {
            /* the walkers of a scan that could not start its threads report it */
            s->err = "cannot start a thread";
        }
    }
    return s;
}

const char *fq_scan_error(const FqScan *s) { return s->err.c_str(); }

void fq_scan_close(FqScan *s) { delete s; }

/* Cohort borders from the numbers the walkers pass on. */
static int scan_next_walking(FqScan *s, int64_t task_size, ScanCohort *c)
{
    const bool two = s->n_files == 2;
    memset(c, 0, sizeof(*c));
    if (!s->err.empty()) return -1;
    for (int i = 0; i < s->n_files; ++i) c->pos[i] = s->w[i].pos_of(s->at[i]);
    for (;;) {
        int64_t l1 = 0, l2 = 0, t1 = 0, t2 = 0;
        int r = s->w[0].next(&l1, &t1);
        if (r < 0) {
            s->err = s->f[0].err;
            return -1;
        }
        if (r == 0) break;
        if (two) {
            r = s->w[1].next(&l2, &t2);
            if (r < 0) {
                s->err = s->f[1].err;
                return -1;
            }
            if (r == 0) break;   /* the 2nd file is shorter: the reader will say so */
        }
        c->n_reads += two ? 2 : 1;
        c->bases += l1 + l2;
        c->len[0] += t1;
        c->len[1] += t2;
        if (c->bases >= task_size && (c->n_reads & 1) == 0) break;
    }
    for (int i = 0; i < s->n_files; ++i) s->at[i] += c->len[i];
    return c->n_reads > 0 ? 1 : 0;
}

int fq_scan_next(FqScan *s, int64_t task_size, ScanCohort *c)
{
    if (s->walking) return scan_next_walking(s, task_size, c);
    const bool two = s->n_files == 2;
    const bool keep = s->f[0].keep;
    int64_t start[2] = { 0, 0 };
    memset(c, 0, sizeof(*c));
    for (int i = 0; i < s->n_files; ++i) {
        start[i] = s->f[i].offset();
        if (!keep) {
            s->f[i].src->forget(start[i]);
            c->pos[i] = s->f[i].src->pos_of(start[i]);
        }
    }
    for (;;) {
        int64_t l1 = 0, l2 = 0;
        int r = s->f[0].next(&l1);
        if (r < 0) {
            s->err = s->f[0].err;
            return -1;
        }
        if (r == 0) break;
        if (two) {
            r = s->f[1].next(&l2);
            if (r < 0) {
                s->err = s->f[1].err;
                return -1;
            }
            if (r == 0) break;   /* the 2nd file is shorter: the reader will say so */
        }
        c->n_reads += two ? 2 : 1;
        c->bases += l1 + l2;
        if (c->bases >= task_size && (c->n_reads & 1) == 0) break;
    }
    for (int i = 0; i < s->n_files; ++i) c->len[i] = s->f[i].offset() - start[i];
    if (c->n_reads > 0 && keep) {
        c->text = (char *) malloc((size_t) (c->len[0] + c->len[1]) + 1);
        if (c->text == NULL) {
            s->err = "out of memory";
            return -1;
        }
        memcpy(c->text, s->f[0].kept(), (size_t) c->len[0]);
        if (two) memcpy(c->text + c->len[0], s->f[1].kept(), (size_t) c->len[1]);
    }
    for (int i = 0; i < s->n_files; ++i) s->f[i].release();
    return c->n_reads > 0 ? 1 : 0;
}
