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

/************************* ordinary gzip *************************/

#define GZ_WIN 32768

/* Inflates a gzip file (one or more members) front to back or from a restart
   point of an index. Can report the borders of deflate blocks, where a
   restart point may be taken. */
class GzFileIn : public TextIn {
    int fd;
    int64_t in_off;                  /* file offset of the end of inbuf */
    std::vector<unsigned char> inbuf;
    z_stream zs;
    bool live, raw, eof_in, done;
    bool fresh;                      /* no data of the current member seen yet */
    int64_t skip, trailer;           /* text to drop; bytes of a member trailer to drop */
    std::string err;
    const FqIndex *idx;

    bool refill()
    {
        if (eof_in) return false;
        int64_t r = pread_full(fd, (char *) &inbuf[0], (int64_t) inbuf.size(), in_off);
        if (r < 0) { err = strerror(errno); return false; }
        if (r == 0) { eof_in = true; return false; }
        in_off += r;
        zs.next_in = &inbuf[0]; zs.avail_in = (uInt) r;
        return true;
    }

public:
    unsigned char win[GZ_WIN];       /* last text bytes, as a ring */
    int64_t out_total;               /* text bytes produced (after the restart point) */
    bool block_end;                  /* the last inflate_some() stopped at a block border */

    GzFileIn(int fd_, const FqIndex *idx_) : fd(fd_), in_off(0), inbuf(1 << 20), live(false), raw(false),
          eof_in(false), done(false), fresh(true), skip(0), trailer(0), idx(idx_), out_total(0), block_end(false)
    { memset(&zs, 0, sizeof(zs)); }
    ~GzFileIn() { if (live) inflateEnd(&zs); close(fd); }
    const char *error() const { return err.c_str(); }
    int64_t in_pos() const { return in_off - zs.avail_in; }   /* file offset of the next input byte */
    int bits() const { return zs.data_type & 7; }

    bool start(const FqPoint *p, int64_t skip_)
    {
        skip = skip_;
        if (p == NULL || p->ap_bits < 0) {
            if (inflateInit2(&zs, 47) != Z_OK) { err = "zlib"; return false; }
            live = true;
            return true;
        }
        raw = true; fresh = false;
        if (inflateInit2(&zs, -15) != Z_OK) { err = "zlib"; return false; }
        live = true;
        in_off = p->ap_in - (p->ap_bits ? 1 : 0);
        if (p->ap_bits) {
            unsigned char c;
            if (pread_full(fd, (char *) &c, 1, in_off) != 1) { err = "cannot read"; return false; }
            in_off += 1;
            if (inflatePrime(&zs, (int) p->ap_bits, c >> (8 - p->ap_bits)) != Z_OK) { err = "zlib"; return false; }
        }
        /* the history of the restart point is stored compressed in the index */
        unsigned char w[GZ_WIN];
        uLongf wl = GZ_WIN;
        int64_t clen;
        memcpy(&clen, idx->windows + p->win_off, 8);
        if (uncompress(w, &wl, (const Bytef *) idx->windows + p->win_off + 8, (uLong) clen) != Z_OK ||
            inflateSetDictionary(&zs, w, (uInt) wl) != Z_OK) { err = "damaged index"; return false; }
        return true;
    }

    /* Inflate up to n bytes into buf; with stop_at_blocks, also return at the
       border of a deflate block (block_end is set). 0 at the end, -1 on error. */
    int64_t inflate_some(char *buf, int64_t n, bool stop_at_blocks)
    {
        block_end = false;
        if (done) return 0;
        zs.next_out = (Bytef *) buf;
        zs.avail_out = (uInt) (n < (1 << 30) ? n : (1 << 30));
        const uInt out0 = zs.avail_out;
        while (zs.avail_out > 0) {
            if (zs.avail_in == 0 && !refill()) {
                if (!err.empty()) return -1;
                if (!fresh) { err = "gzip data cut off"; return -1; }
                done = true;   /* the file ends after a member */
                break;
            }
            if (trailer > 0) {   /* drop the trailer of a member read in raw mode, then go on normally */
                int64_t k = trailer < zs.avail_in ? trailer : zs.avail_in;
                zs.next_in += k; zs.avail_in -= (uInt) k; trailer -= k;
                if (trailer == 0) {
                    Bytef *ni = zs.next_in; uInt ai = zs.avail_in; Bytef *no = zs.next_out; uInt ao = zs.avail_out;
                    inflateEnd(&zs);
                    memset(&zs, 0, sizeof(zs));
                    if (inflateInit2(&zs, 47) != Z_OK) { live = false; err = "zlib"; return -1; }
                    zs.next_in = ni; zs.avail_in = ai; zs.next_out = no; zs.avail_out = ao;
                    raw = false; fresh = true;
                }
                continue;
            }
            const uInt in0 = zs.avail_in;
            int r = inflate(&zs, stop_at_blocks ? Z_BLOCK : Z_NO_FLUSH);
            if (zs.avail_in != in0) fresh = false;
            if (r == Z_STREAM_END) {
                if (raw) trailer = 8;
                else if (inflateReset(&zs) != Z_OK) { err = "zlib"; return -1; }
                fresh = true;   /* a new member may follow, or the end of the file */
                continue;
            }
            if (r != Z_OK && r != Z_BUF_ERROR) { err = "damaged gzip data"; return -1; }
            if (stop_at_blocks && (zs.data_type & 128) && !(zs.data_type & 64)) { block_end = true; break; }
            if (r == Z_BUF_ERROR && zs.avail_in == 0 && eof_in) { err = "gzip data cut off"; return -1; }
        }
        int64_t got = out0 - zs.avail_out;
        /* keep the last 32 KiB as a ring, for restart points */
        if (stop_at_blocks)
            for (int64_t i = got > GZ_WIN ? got - GZ_WIN : 0; i < got; ++i)
                win[(out_total + i) % GZ_WIN] = (unsigned char) buf[i];
        out_total += got;
        return got;
    }

    int64_t read(char *buf, int64_t n)
    {
        char tmp[65536];
        while (skip > 0) {
            int64_t r = inflate_some(tmp, skip < (int64_t) sizeof(tmp) ? skip : (int64_t) sizeof(tmp), false);
            if (r <= 0) return r;
            skip -= r;
        }
        for (;;) {
            int64_t r = inflate_some(buf, n, false);
            if (r != 0 || done) return r;
        }
    }
    RsPos pos_of(int64_t) { RsPos p = { -1, 0 }; return p; }
};

TextIn *rs_open(const char *fn, int kind, RsPos pos, int threads, const FqIndex *idx)
{
    int fd = open(fn, O_RDONLY);
    if (fd < 0) return NULL;
    if (kind == RS_PLAIN) return new PlainIn(fd, pos.a);
    if (kind == RS_BGZF) return new BgzfIn(fd, pos, threads);
    if (kind == RS_GZIDX && idx && pos.a >= 0 && pos.a < idx->n_pt) {
        GzFileIn *g = new GzFileIn(fd, idx);
        if (g->start(&idx->pt[pos.a], pos.b)) return g;
        delete g;
        return NULL;
    }
    close(fd);
    return NULL;
}

/************************* index *************************/

static const char FQI_MAGIC[8] = { 'B', 'W', 'M', '2', 'F', 'Q', 'I', '1' };

RsPos fqidx_pos(const FqIndex *idx, int64_t t)
{
    /* last point whose reading start is at or before t */
    int64_t lo = 0, hi = idx->n_pt - 1;
    while (lo < hi) {
        int64_t mid = (lo + hi + 1) / 2;
        int64_t start = idx->kind == RS_GZIDX ? idx->pt[mid].ap_out : idx->pt[mid].text_off;
        if (start <= t) lo = mid; else hi = mid - 1;
    }
    const FqPoint &p = idx->pt[lo];
    RsPos r;
    if (idx->kind == RS_GZIDX) { r.a = lo; r.b = t - p.ap_out; }
    else if (idx->kind == RS_PLAIN) { r.a = t; r.b = 0; }
    else { r.a = p.pos.a; r.b = p.pos.b + (t - p.text_off); }
    return r;
}

void fqidx_free(FqIndex *idx)
{
    if (idx) { free(idx->pt); free(idx->windows); free(idx); }
}

static bool file_id(const char *fn, int64_t *size, int64_t *mtime)
{
    /* fstat, not stat: bwa-mem2 has a global variable named stat, which takes
       the place of the function when linking against newer C libraries */
    struct stat sb;
    int fd = open(fn, O_RDONLY);
    if (fd < 0) return false;
    const bool ok = fstat(fd, &sb) == 0;
    close(fd);
    if (!ok) return false;
    *size = (int64_t) sb.st_size; *mtime = (int64_t) sb.st_mtime;
    return true;
}

FqIndex *fqidx_load(const char *fn)
{
    std::string ifn = std::string(fn) + ".bwi";
    FILE *f = fopen(ifn.c_str(), "rb");
    if (f == NULL) return NULL;
    char magic[8];
    int64_t h[10], size = 0, mtime = 0;
    FqIndex *idx = (FqIndex *) calloc(1, sizeof(FqIndex));
    bool ok = fread(magic, 1, 8, f) == 8 && memcmp(magic, FQI_MAGIC, 8) == 0 && fread(h, 8, 10, f) == 10 &&
              file_id(fn, &size, &mtime) && h[3] == size && h[4] == mtime && h[8] > 0;
    if (ok) {
        idx->kind = h[0]; idx->every = h[1]; idx->max_len = h[2]; idx->file_size = h[3]; idx->mtime = h[4];
        idx->n_reads = h[5]; idx->n_bases = h[6]; idx->text_len = h[7]; idx->n_pt = h[8]; idx->win_bytes = h[9];
        idx->pt = (FqPoint *) malloc(idx->n_pt * sizeof(FqPoint));
        idx->windows = (char *) malloc(idx->win_bytes > 0 ? idx->win_bytes : 1);
        ok = idx->pt && idx->windows && fread(idx->pt, sizeof(FqPoint), idx->n_pt, f) == (size_t) idx->n_pt &&
             fread(idx->windows, 1, idx->win_bytes, f) == (size_t) idx->win_bytes;
    }
    fclose(f);
    if (!ok) { fqidx_free(idx); return NULL; }
    return idx;
}

int fqidx_build(const char *fn, int64_t every, int64_t max_len, int threads, char *errbuf, int errlen)
{
#define FQI_FAIL(...) do { snprintf(errbuf, errlen, __VA_ARGS__); delete in; return -1; } while (0)
    int kind = rs_kind(fn);
    TextIn *in = NULL;
    GzFileIn *gz = NULL;
    RsPos p0 = { 0, 0 };
    if (kind == RS_OTHER) {
        unsigned char h[2] = { 0, 0 };
        int fd = open(fn, O_RDONLY);
        if (fd < 0) FQI_FAIL("cannot open %s: %s", fn, strerror(errno));
        if (pread_full(fd, (char *) h, 2, 0) != 2 || h[0] != 0x1f || h[1] != 0x8b) {
            close(fd);
            FQI_FAIL("%s is neither plain text nor gzip", fn);
        }
        kind = RS_GZIDX;
        gz = new GzFileIn(fd, NULL);
        in = gz;
        if (!gz->start(NULL, 0)) FQI_FAIL("zlib failed");
    } else {
        in = rs_open(fn, kind, p0, threads);
        if (in == NULL) FQI_FAIL("cannot open %s: %s", fn, strerror(errno));
    }

    std::vector<FqPoint> pts;
    std::string windows;
    std::vector<char> buf(4 << 20);
    int64_t text = 0, reads = 0, bases = 0, line_len = 0, read_start = 0;
    int line_no = 0;
    char first = 0;
    bool cr = false;
    /* the latest restart point taken (ordinary gzip) */
    FqPoint ap;
    memset(&ap, 0, sizeof(ap));
    ap.ap_bits = -1;   /* the start of the file */
    FqPoint cur = ap;

    for (;;) {
        int64_t n = gz ? gz->inflate_some(&buf[0], (int64_t) buf.size(), true) : in->read(&buf[0], (int64_t) buf.size());
        if (n < 0) FQI_FAIL("%s: %s", fn, in->error());
        for (int64_t i = 0; i < n; ++i) {
            const char c = buf[i];
            if (c != '\n') {
                if (line_len == 0) first = c;
                cr = c == '\r';
                ++line_len;
                continue;
            }
            int64_t l = line_len - (cr ? 1 : 0);
            line_len = 0; cr = false;
            if (line_no == 0) {
                if (l == 0) { read_start = text + i + 1; continue; }   /* empty line between reads */
                if (first != '@') FQI_FAIL("%s, near byte %ld of the text: not a FASTQ file with four lines per read", fn, (long) (text + i));
                if (reads % every == 0) {   /* an index point: this read */
                    FqPoint p = cur;
                    p.reads = reads; p.bases = bases; p.text_off = read_start;
                    if (!gz) p.pos = in->pos_of(read_start);
                    pts.push_back(p);
                }
            }
            else if (line_no == 1) bases += l < max_len ? l : max_len;
            else if (line_no == 2 && first != '+') FQI_FAIL("%s, near byte %ld of the text: not a FASTQ file with four lines per read", fn, (long) (text + i));
            if (++line_no == 4) { line_no = 0; ++reads; read_start = text + i + 1; }
        }
        text += n;
        if (!gz) in->forget(read_start);
        /* take a restart point at a block border shortly before the next index point */
        if (gz && gz->block_end && reads % every >= every - every / 8 - 1 && text > cur.ap_out) {
            unsigned char w[GZ_WIN];
            int64_t wl = text < GZ_WIN ? text : GZ_WIN;
            for (int64_t k = 0; k < wl; ++k) w[k] = gz->win[(text - wl + k) % GZ_WIN];
            std::vector<unsigned char> cz(compressBound(GZ_WIN));
            uLongf cl = (uLongf) cz.size();
            if (compress2(&cz[0], &cl, w, (uLong) wl, 1) != Z_OK) FQI_FAIL("zlib failed");
            int64_t clen = (int64_t) cl;
            cur.ap_out = text; cur.ap_in = gz->in_pos(); cur.ap_bits = gz->bits();
            cur.win_off = (int64_t) windows.size();
            windows.append((const char *) &clen, 8);
            windows.append((const char *) &cz[0], cl);
        }
        if (n == 0 && !(gz && gz->block_end)) break;   /* a block border can come without text */
    }
    if (line_len > 0 && line_no == 3) ++reads;   /* no line end after the last read */
    else if (line_no != 0 || line_len > 0) FQI_FAIL("%s: the file ends in the middle of a read", fn);
    if (pts.empty()) FQI_FAIL("%s: no reads", fn);
    delete in;
    in = NULL;

    int64_t size = 0, mtime = 0;
    if (!file_id(fn, &size, &mtime)) FQI_FAIL("cannot stat %s", fn);
    int64_t h[10] = { kind, every, max_len, size, mtime, reads, bases, text,
                      (int64_t) pts.size(), (int64_t) windows.size() };
    std::string ifn = std::string(fn) + ".bwi", tmp = ifn + ".tmp";
    FILE *f = fopen(tmp.c_str(), "wb");
    if (f == NULL) FQI_FAIL("cannot write %s: %s", tmp.c_str(), strerror(errno));
    bool ok = fwrite(FQI_MAGIC, 1, 8, f) == 8 && fwrite(h, 8, 10, f) == 10 &&
              fwrite(&pts[0], sizeof(FqPoint), pts.size(), f) == pts.size() &&
              fwrite(windows.data(), 1, windows.size(), f) == windows.size();
    ok = fclose(f) == 0 && ok;
    if (!ok || rename(tmp.c_str(), ifn.c_str()) != 0) FQI_FAIL("cannot write %s: %s", ifn.c_str(), strerror(errno));
    return 0;
#undef FQI_FAIL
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
