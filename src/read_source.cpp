/* read_source.cpp -- read files as text that can be entered in the middle.
 * See read_source.h. */
#include "read_source.h"

#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include <deque>
#include <string>
#include <utility>
#include <vector>

#include <libdeflate.h>

#define BGZF_MAX_BLOCK 65536   /* largest block, compressed or not */
#define BGZF_MIN_BLOCK 26      /* header, BC field, empty deflate stream, trailer */

static int64_t pread_full(int fd, char *buf, int64_t n, int64_t off)
{
    int64_t got = 0;
    while (got < n) {
        ssize_t r = pread(fd, buf + got, (size_t) (n - got), off + got);
        if (r < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        if (r == 0) break;
        got += r;
    }
    return got;
}

/* Total size of the BGZF block whose header is at h, or 0 if it is not one. */
static int bgzf_block_size(const unsigned char *h, int64_t avail)
{
    if (avail < 18 || h[0] != 0x1f || h[1] != 0x8b || h[2] != 8 || !(h[3] & 4)) return 0;
    const int xlen = h[10] | h[11] << 8;
    if (avail < 12 + xlen) return 0;
    for (int i = 12; i + 4 <= 12 + xlen;) {
        const int slen = h[i + 2] | h[i + 3] << 8;
        if (h[i] == 'B' && h[i + 1] == 'C' && slen == 2 && i + 6 <= 12 + xlen)
            return (h[i + 4] | h[i + 5] << 8) + 1;
        i += 4 + slen;
    }
    return 0;
}

int rs_kind(const char *fn)
{
    struct stat sb;
    unsigned char h[64];
    int kind = RS_STREAM;
    const int fd = open(fn, O_RDONLY);
    if (fd < 0) return RS_STREAM;
    if (fstat(fd, &sb) == 0 && S_ISREG(sb.st_mode)) {
        const int64_t n = pread_full(fd, (char *) h, sizeof(h), 0);
        if (bgzf_block_size(h, n) > 0) kind = RS_BGZF;
        else if (n >= 0 && fr_detect(h, (size_t) n) == FR_PLAIN) kind = RS_PLAIN;
    }
    close(fd);
    return kind;
}

const char *rs_kind_name(int kind)
{
    return kind == RS_PLAIN ? "plain" : kind == RS_BGZF ? "BGZF" : "stream";
}

/************************* plain *************************/

class PlainIn : public TextIn {
    int fd;
    int64_t start, off;
    std::string err;

public:
    PlainIn(int fd_, int64_t start_) : fd(fd_), start(start_), off(start_) {}
    ~PlainIn() { close(fd); }
    const char *error() const { return err.c_str(); }
    int64_t read(char *buf, int64_t n)
    {
        const int64_t r = pread_full(fd, buf, n, off);
        if (r < 0) err = strerror(errno);
        else off += r;
        return r;
    }
    RsPos pos_of(int64_t t)
    {
        RsPos p = { start + t, 0 };
        return p;
    }
};

/************************* BGZF *************************/

class BgzfIn : public TextIn {
    struct Blk {
        int64_t file_off;
        const unsigned char *raw;
        int raw_len;
        char *out;
        int out_len;
    };
    struct Job {
        BgzfIn *self;
        size_t from, to;
        bool bad;
    };

    int fd, threads;
    int64_t file_off;   /* next block to read */
    int64_t skip;       /* text bytes to drop at the start */
    int64_t text_off;   /* text offset of the end of out */
    int64_t need;       /* text bytes still to inflate, skip included (expect()); -1: no limit */
    std::vector<char> raw, out;
    size_t out_pos;
    std::vector<Blk> blks;
    std::deque<std::pair<int64_t, int64_t> > where;   /* text offset of a block, its file offset */
    bool eof;
    std::string err;

    static void *work(void *arg)
    {
        Job *j = (Job *) arg;
        struct libdeflate_decompressor *d = libdeflate_alloc_decompressor();
        if (d == NULL) {
            j->bad = true;
            return 0;
        }
        for (size_t i = j->from; i < j->to && !j->bad; ++i) {
            const Blk &b = j->self->blks[i];
            const int xlen = b.raw[10] | b.raw[11] << 8;
            const unsigned char *t = b.raw + b.raw_len - 8;   /* CRC32, ISIZE */
            const uint32_t crc = t[0] | t[1] << 8 | t[2] << 16 | (uint32_t) t[3] << 24;
            size_t got = 0;
            if (libdeflate_deflate_decompress(d, b.raw + 12 + xlen, (size_t) (b.raw_len - 12 - xlen - 8),
                                              b.out, (size_t) b.out_len, &got) != LIBDEFLATE_SUCCESS
                || got != (size_t) b.out_len || libdeflate_crc32(0, b.out, got) != crc)
                j->bad = true;
        }
        libdeflate_free_decompressor(d);
        return 0;
    }

    /* Read and inflate the next group of blocks into out. */
    bool fill()
    {
        int64_t want = (int64_t) threads * (8 << 20);   /* compressed bytes per group */
        /* text does not compress to more than itself plus the block frames */
        if (need >= 0 && need + need / 64 + BGZF_MAX_BLOCK < want) want = need + need / 64 + BGZF_MAX_BLOCK;
        out.clear();
        out_pos = 0;
        blks.clear();
        if (eof) return true;
        raw.resize((size_t) want + BGZF_MAX_BLOCK);
        const int64_t got = pread_full(fd, &raw[0], (int64_t) raw.size(), file_off);
        if (got < 0) {
            err = strerror(errno);
            return false;
        }
        if (got == 0) {
            eof = true;
            return true;
        }
        int64_t p = 0, total = 0;
        while (p < got && (p < want || blks.empty()) && (need < 0 || total < need || blks.empty())) {
            const unsigned char *b = (const unsigned char *) &raw[p];
            const int bs = bgzf_block_size(b, got - p);
            if (bs < BGZF_MIN_BLOCK) {
                err = "not a BGZF block (damaged or cut off file?)";
                return false;
            }
            if (p + bs > got) {
                if (got < (int64_t) raw.size()) {
                    err = "BGZF block cut off at the end of the file";
                    return false;
                }
                break;   /* next group */
            }
            Blk k;
            k.file_off = file_off + p;
            k.raw = b;
            k.raw_len = bs;
            k.out_len = (int) (b[bs - 4] | b[bs - 3] << 8 | b[bs - 2] << 16 | (uint32_t) b[bs - 1] << 24);
            if (k.out_len < 0 || k.out_len > BGZF_MAX_BLOCK) {
                err = "BGZF block with a wrong size";
                return false;
            }
            k.out = 0;
            total += k.out_len;
            blks.push_back(k);
            p += bs;
        }
        out.resize((size_t) total);
        int64_t o = 0;
        for (size_t i = 0; i < blks.size(); ++i) {
            blks[i].out = total ? &out[0] + o : 0;
            where.push_back(std::make_pair(text_off + o, blks[i].file_off));
            o += blks[i].out_len;
        }
        const int nt = threads < (int) blks.size() ? threads : (int) blks.size();
        std::vector<Job> jobs((size_t) nt);
        std::vector<pthread_t> tid((size_t) nt);
        int started = 1;
        for (int t = 0; t < nt; ++t) {
            jobs[t].self = this;
            jobs[t].bad = false;
            jobs[t].from = blks.size() * t / nt;
            jobs[t].to = blks.size() * (t + 1) / nt;
        }
        for (int t = 1; t < nt; ++t) {
            if (pthread_create(&tid[t], 0, work, &jobs[t]) != 0) break;
            ++started;
        }
        for (int t = started; t < nt; ++t) work(&jobs[t]);   /* threads that did not start */
        work(&jobs[0]);
        bool bad = false;
        for (int t = 1; t < started; ++t) pthread_join(tid[t], 0);
        for (int t = 0; t < nt; ++t) bad = bad || jobs[t].bad;
        if (bad) {
            err = "damaged BGZF block";
            return false;
        }
        file_off += p;
        text_off += total;
        if (need >= 0) need = total < need ? need - total : -1;   /* read past the hint: no limit */
        return true;
    }

public:
    BgzfIn(int fd_, RsPos pos, int threads_)
        : fd(fd_), threads(threads_ < 1 ? 1 : threads_), file_off(pos.a), skip(pos.b),
          text_off(-pos.b), need(-1), out_pos(0), eof(false) {}
    ~BgzfIn() { close(fd); }
    void expect(int64_t n) { need = n < 0 ? -1 : skip + n; }
    const char *error() const { return err.c_str(); }
    int64_t read(char *buf, int64_t n)
    {
        int64_t done = 0;
        while (done < n) {
            if (out_pos == out.size()) {
                if (!fill()) return -1;
                if (out.empty() && eof) break;
            }
            int64_t k = (int64_t) (out.size() - out_pos);
            if (skip > 0) {
                const int64_t s = skip < k ? skip : k;
                out_pos += (size_t) s;
                skip -= s;
                continue;
            }
            if (k > n - done) k = n - done;
            memcpy(buf + done, &out[out_pos], (size_t) k);
            out_pos += (size_t) k;
            done += k;
        }
        return done;
    }
    RsPos pos_of(int64_t t)
    {
        RsPos p = { -1, 0 };
        if (t >= text_off) {   /* in a block that has not been read yet */
            p.a = file_off;
            p.b = t - text_off;
            return p;
        }
        for (size_t i = where.size(); i-- > 0;)
            if (where[i].first <= t) {
                p.a = where[i].second;
                p.b = t - where[i].first;
                break;
            }
        return p;
    }
    void forget(int64_t t)
    {
        while (where.size() > 1 && where[1].first <= t) where.pop_front();
    }
};

TextIn *rs_open(const char *fn, int kind, RsPos pos, int threads)
{
    if (kind != RS_PLAIN && kind != RS_BGZF) {
        errno = EINVAL;
        return NULL;
    }
    const int fd = open(fn, O_RDONLY);
    if (fd < 0) return NULL;
    if (kind == RS_PLAIN) return new PlainIn(fd, pos.a);
    return new BgzfIn(fd, pos, threads);
}

/************************* read-ahead *************************/

class AheadIn : public TextIn {
    struct Chunk {
        std::vector<char> data;
        int64_t len;
    };
    TextIn *in;
    const int64_t chunk;
    const size_t depth;
    pthread_t tid;
    pthread_mutex_t mu;        /* the queue and the flags */
    pthread_mutex_t in_mu;     /* calls into `in` */
    pthread_cond_t cv;
    std::deque<Chunk *> q, spare;
    Chunk *cur;
    int64_t cur_pos;
    bool eof, failed, stop, started;

    static void *run(void *arg)
    {
        AheadIn *a = (AheadIn *) arg;
        for (;;) {
            pthread_mutex_lock(&a->mu);
            while (a->q.size() >= a->depth && !a->stop) pthread_cond_wait(&a->cv, &a->mu);
            if (a->stop) {
                pthread_mutex_unlock(&a->mu);
                break;
            }
            Chunk *c = NULL;
            if (!a->spare.empty()) {
                c = a->spare.front();
                a->spare.pop_front();
            }
            pthread_mutex_unlock(&a->mu);
            if (c == NULL) {
                c = new Chunk;
                c->data.resize((size_t) a->chunk);
            }
            pthread_mutex_lock(&a->in_mu);
            c->len = a->in->read(&c->data[0], a->chunk);
            pthread_mutex_unlock(&a->in_mu);
            pthread_mutex_lock(&a->mu);
            const bool last = c->len < a->chunk;
            if (c->len < 0) a->failed = true;
            else if (c->len > 0) a->q.push_back(c);
            if (c->len <= 0) a->spare.push_back(c);
            if (last) a->eof = true;
            pthread_cond_broadcast(&a->cv);
            pthread_mutex_unlock(&a->mu);
            if (last) break;
        }
        return 0;
    }

public:
    AheadIn(TextIn *in_, int64_t chunk_, int depth_)
        : in(in_), chunk(chunk_ < 65536 ? 65536 : chunk_), depth(depth_ < 1 ? 1 : (size_t) depth_),
          cur(NULL), cur_pos(0), eof(false), failed(false), stop(false), started(false)
    {
        pthread_mutex_init(&mu, 0);
        pthread_mutex_init(&in_mu, 0);
        pthread_cond_init(&cv, 0);
        started = pthread_create(&tid, 0, run, this) == 0;
    }
    ~AheadIn()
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
        for (size_t i = 0; i < spare.size(); ++i) delete spare[i];
        delete in;
        pthread_mutex_destroy(&mu);
        pthread_mutex_destroy(&in_mu);
        pthread_cond_destroy(&cv);
    }
    const char *error() const { return in->error(); }
    int64_t read(char *buf, int64_t n)
    {
        if (!started) {   /* no thread: read straight through */
            return in->read(buf, n);
        }
        int64_t done = 0;
        while (done < n) {
            if (cur == NULL) {
                pthread_mutex_lock(&mu);
                while (q.empty() && !eof && !failed) pthread_cond_wait(&cv, &mu);
                if (!q.empty()) {
                    cur = q.front();
                    q.pop_front();
                    cur_pos = 0;
                    pthread_cond_broadcast(&cv);
                }
                const bool bad = q.empty() && cur == NULL && failed;
                pthread_mutex_unlock(&mu);
                if (bad) return -1;
                if (cur == NULL) break;   /* end of the text */
            }
            int64_t k = cur->len - cur_pos;
            if (k > n - done) k = n - done;
            memcpy(buf + done, &cur->data[(size_t) cur_pos], (size_t) k);
            cur_pos += k;
            done += k;
            if (cur_pos == cur->len) {
                pthread_mutex_lock(&mu);
                spare.push_back(cur);
                pthread_mutex_unlock(&mu);
                cur = NULL;
            }
        }
        return done;
    }
    RsPos pos_of(int64_t t)
    {
        pthread_mutex_lock(&in_mu);
        const RsPos p = in->pos_of(t);
        pthread_mutex_unlock(&in_mu);
        return p;
    }
    void forget(int64_t t)
    {
        pthread_mutex_lock(&in_mu);
        in->forget(t);
        pthread_mutex_unlock(&in_mu);
    }
};

TextIn *rs_read_ahead(TextIn *in, int64_t chunk, int depth) { return new AheadIn(in, chunk, depth); }

/************************* streams *************************/

class ReaderIn : public TextIn {
    fast_reader_t *fr;

public:
    explicit ReaderIn(fast_reader_t *fr_) : fr(fr_) {}
    int64_t read(char *buf, int64_t n)
    {
        int64_t done = 0;
        while (done < n) {
            const int64_t want = n - done < (1 << 30) ? n - done : (1 << 30);
            const int r = fast_reader_read(fr, buf + done, (int) want);
            if (r < 0) return -1;
            if (r == 0) break;
            done += r;
        }
        return done;
    }
    RsPos pos_of(int64_t)
    {
        RsPos p = { -1, 0 };
        return p;
    }
    const char *error() const { return "damaged or cut off input"; }
};

TextIn *rs_wrap_reader(fast_reader_t *fr) { return new ReaderIn(fr); }
