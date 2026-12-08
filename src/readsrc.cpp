/*************************************************************************************
                           The MIT License

   See readsrc.h.
*****************************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <fcntl.h>
#include <unistd.h>
#include <pthread.h>
#include <sys/stat.h>
#include <deque>
#include <vector>
#include <string>
#include "readsrc.h"

static int64_t pread_full(int fd, char *buf, int64_t n, int64_t off)
{
    int64_t got = 0;
    while (got < n) {
        ssize_t r = pread(fd, buf + got, n - got, off + got);
        if (r < 0) { if (errno == EINTR) continue; return -1; }
        if (r == 0) break;
        got += r;
    }
    return got;
}

/* gzip member header of a BGZF block: its total size, or 0 if it is not one. */
static int bgzf_block_size(const unsigned char *h, int64_t avail)
{
    if (avail < 18 || h[0] != 0x1f || h[1] != 0x8b || h[2] != 8 || !(h[3] & 4)) return 0;
    int xlen = h[10] | h[11] << 8;
    if (avail < 12 + xlen) return 0;
    for (int i = 12; i + 4 <= 12 + xlen; ) {
        int slen = h[i + 2] | h[i + 3] << 8;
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
    int fd = open(fn, O_RDONLY);
    if (fd < 0) return RS_OTHER;
    int kind = RS_OTHER;
    if (fstat(fd, &sb) == 0 && S_ISREG(sb.st_mode)) {
        int64_t n = pread_full(fd, (char *) h, sizeof(h), 0);
        if (n >= 1 && (h[0] == '@' || h[0] == '>')) kind = RS_PLAIN;   /* FASTQ or FASTA text */
        else if (bgzf_block_size(h, n) > 0) kind = RS_BGZF;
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
public:
    PlainIn(int fd_, int64_t start_) : fd(fd_), start(start_), off(start_) {}
    ~PlainIn() { close(fd); }
    int64_t read(char *buf, int64_t n)
    {
        int64_t r = pread_full(fd, buf, n, off);
        if (r > 0) off += r;
        return r;
    }
    RsPos pos_of(int64_t t) { RsPos p = { start + t, 0 }; return p; }
};

/************************* BGZF *************************/

class BgzfIn : public TextIn {
    struct Blk { int64_t file_off; const unsigned char *raw; int raw_len; char *out; int out_len; };
    struct Job { BgzfIn *self; size_t from, to; bool bad; };

    int fd, threads;
    int64_t file_off;                 /* next block to read */
    int64_t skip;                     /* text bytes to drop at the start */
    int64_t text_off;                 /* text offset of the end of out */
    std::vector<char> raw, out;
    size_t out_pos;
    std::vector<Blk> blks;
    std::deque<std::pair<int64_t, int64_t> > where;   /* text offset of a block, file offset */
    bool eof;
    std::string err;

    static bool inflate_one(z_stream *zs, Blk &b)
    {
        int xlen = b.raw[10] | b.raw[11] << 8;
        if (inflateReset(zs) != Z_OK) return false;
        zs->next_in = (Bytef *) b.raw + 12 + xlen;
        zs->avail_in = b.raw_len - 12 - xlen - 8;
        zs->next_out = (Bytef *) b.out;
        zs->avail_out = b.out_len;
        int r = b.out_len > 0 || zs->avail_in > 0 ? inflate(zs, Z_FINISH) : Z_STREAM_END;
        return r == Z_STREAM_END && zs->avail_out == 0;
    }
    static void *work(void *arg)
    {
        Job *j = (Job *) arg;
        z_stream zs;
        memset(&zs, 0, sizeof(zs));
        if (inflateInit2(&zs, -15) != Z_OK) { j->bad = true; return 0; }
        for (size_t i = j->from; i < j->to; ++i)
            if (!inflate_one(&zs, j->self->blks[i])) { j->bad = true; break; }
        inflateEnd(&zs);
        return 0;
    }

    /* Read and inflate the next group of blocks into out. */
    bool fill()
    {
        const int64_t want = (int64_t) threads * (8 << 20);   /* compressed bytes per group */
        out.clear(); out_pos = 0; blks.clear();
        if (eof) return true;
        raw.resize(want + 65536);
        int64_t got = pread_full(fd, &raw[0], (int64_t) raw.size(), file_off);
        if (got < 0) { err = strerror(errno); return false; }
        if (got == 0) { eof = true; return true; }
        int64_t p = 0, total = 0;
        while (p < got && (p < want || blks.empty())) {
            int bs = bgzf_block_size((const unsigned char *) &raw[p], got - p);
            if (bs == 0 || bs < 26) { err = "not a BGZF block (damaged or cut off file?)"; return false; }
            if (p + bs > got) {
                if (got < (int64_t) raw.size()) { err = "BGZF block cut off at the end of the file"; return false; }
                break;   /* next group */
            }
            const unsigned char *b = (const unsigned char *) &raw[p];
            Blk k;
            k.file_off = file_off + p; k.raw = b; k.raw_len = bs;
            k.out_len = b[bs - 4] | b[bs - 3] << 8 | b[bs - 2] << 16 | (int) b[bs - 1] << 24;
            if (k.out_len < 0 || k.out_len > 65536) { err = "BGZF block with a wrong size"; return false; }
            k.out = 0;
            total += k.out_len;
            blks.push_back(k);
            p += bs;
        }
        if (blks.empty()) { err = "BGZF block cut off"; return false; }
        out.resize(total);
        int64_t o = 0;
        for (size_t i = 0; i < blks.size(); ++i) {
            blks[i].out = total ? &out[0] + o : 0;
            where.push_back(std::make_pair(text_off + o, blks[i].file_off));
            o += blks[i].out_len;
        }
        int nt = threads < (int) blks.size() ? threads : (int) blks.size();
        std::vector<Job> jobs(nt);
        std::vector<pthread_t> tid(nt);
        for (int t = 0; t < nt; ++t) {
            jobs[t].self = this; jobs[t].bad = false;
            jobs[t].from = blks.size() * t / nt; jobs[t].to = blks.size() * (t + 1) / nt;
            if (t > 0 && pthread_create(&tid[t], 0, work, &jobs[t]) != 0) { err = "cannot start a thread"; return false; }
        }
        work(&jobs[0]);
        bool bad = jobs[0].bad;
        for (int t = 1; t < nt; ++t) { pthread_join(tid[t], 0); bad = bad || jobs[t].bad; }
        if (bad) { err = "damaged BGZF block"; return false; }
        file_off += p;
        text_off += total;
        return true;
    }

public:
    BgzfIn(int fd_, RsPos pos, int threads_)
        : fd(fd_), threads(threads_ < 1 ? 1 : threads_), file_off(pos.a), skip(pos.b),
          text_off(-pos.b), out_pos(0), eof(false) {}
    ~BgzfIn() { close(fd); }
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
                int64_t s = skip < k ? skip : k;
                out_pos += s; skip -= s;
                continue;
            }
            if (k > n - done) k = n - done;
            memcpy(buf + done, &out[out_pos], k);
            out_pos += k; done += k;
        }
        return done;
    }
    RsPos pos_of(int64_t t)
    {
        RsPos p = { -1, 0 };
        if (t >= text_off) {   /* in a block that has not been read yet */
            p.a = file_off; p.b = t - text_off;
            return p;
        }
        for (size_t i = where.size(); i-- > 0; )
            if (where[i].first <= t) { p.a = where[i].second; p.b = t - where[i].first; break; }
        return p;
    }
    void forget(int64_t t)
    {
        while (where.size() > 1 && where[1].first <= t) where.pop_front();
    }
};

TextIn *rs_open(const char *fn, int kind, RsPos pos, int threads)
{
    int fd = open(fn, O_RDONLY);
    if (fd < 0) return NULL;
    if (kind == RS_PLAIN) return new PlainIn(fd, pos.a);
    if (kind == RS_BGZF) return new BgzfIn(fd, pos, threads);
    close(fd);
    return NULL;
}

/************************* gzFile *************************/

class GzIn : public TextIn {
    gzFile gz;
public:
    explicit GzIn(gzFile g) : gz(g) {}
    int64_t read(char *buf, int64_t n)
    {
        /* small steps, as the serial reader takes them: with two piped inputs,
           asking one for much more than the other has been asked for can block both */
        return gzread(gz, buf, (unsigned) (n < 16384 ? n : 16384));
    }
    RsPos pos_of(int64_t) { RsPos p = { -1, 0 }; return p; }
    const char *error() const { return "damaged or cut off compressed data"; }
};

TextIn *rs_wrap_gz(gzFile gz) { return new GzIn(gz); }
