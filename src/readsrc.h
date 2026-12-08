/*************************************************************************************
                           The MIT License

   Read files as text, whatever their format: plain FASTQ, BGZF (bgzip) and,
   on one rank only, anything that zlib can read as a stream. Formats that
   can be entered in the middle let every MPI rank read its own batches.
*****************************************************************************************/

#ifndef READSRC_HPP
#define READSRC_HPP

#include <stdint.h>
#include <zlib.h>

enum { RS_OTHER = 0,   /* gzip stream, pipe, ...: one reader, front to back */
       RS_PLAIN = 1,   /* not compressed */
       RS_BGZF  = 2,   /* gzip in independent blocks (bgzip, BAM) */
       RS_GZIDX = 3 }; /* ordinary gzip with an index file (see FqIndex) */

/* A place in a file where reading can start. PLAIN: a = byte offset.
   BGZF: a = file offset of a block, b = bytes of its text to skip.
   GZIDX: a = number of an index point, b = bytes of text to skip after it. */
struct RsPos { int64_t a, b; };

/* Index of a FASTQ file, in the file <name>.bwi: one point every `every`
   reads. A point says where its read starts, how many bases precede it, and
   how reading can start there. For ordinary gzip that needs the state of the
   inflater, which is why such files cannot be entered without an index. */
struct FqPoint {
    int64_t reads, bases;   /* reads and bases before this point */
    int64_t text_off;       /* text offset where read number `reads` starts */
    RsPos pos;              /* PLAIN, BGZF: where to start reading for text_off */
    int64_t ap_out;         /* GZIDX: text offset of the restart point (<= text_off), */
    int64_t ap_in;          /*        its offset in the file, */
    int64_t ap_bits;        /*        bits of the byte before that belong to it; -1: start of the file, */
    int64_t win_off;        /*        and where its 32 KiB of history are in `windows` */
};
struct FqIndex {
    int64_t kind, every, max_len, file_size, mtime, n_reads, n_bases, text_len;
    FqPoint *pt;
    int64_t n_pt;
    char *windows;
    int64_t win_bytes;
};
/* Build the index of fn into fn.bwi. max_len: longer reads count as max_len
   bases. 0, or -1 with a message in err. */
int fqidx_build(const char *fn, int64_t every, int64_t max_len, int threads, char *err, int errlen);
/* Load fn.bwi if it is there and belongs to fn as it is now; else NULL. */
FqIndex *fqidx_load(const char *fn);
void fqidx_free(FqIndex *idx);
/* Start position for the text offset t, for a file with an index. */
RsPos fqidx_pos(const FqIndex *idx, int64_t t);

class TextIn {
public:
    virtual ~TextIn() {}
    /* Next text bytes: number read (at least 1), 0 at the end, -1 on error. */
    virtual int64_t read(char *buf, int64_t n) = 0;
    /* Where text byte number t (counted from where reading started) can be
       read from again. Only for bytes not yet given up with forget(). */
    virtual RsPos pos_of(int64_t t) = 0;
    virtual void forget(int64_t t) { (void) t; }
    virtual const char *error() const { return ""; }
};

/* Kind of a file, by its first bytes; RS_OTHER also for anything that is not a
   regular file. */
int rs_kind(const char *fn);
const char *rs_kind_name(int kind);

/* Open fn at pos; threads > 1 inflates BGZF blocks in parallel. RS_GZIDX
   needs the index. NULL if the file cannot be opened. */
TextIn *rs_open(const char *fn, int kind, RsPos pos, int threads, const FqIndex *idx = 0);

/* A gzFile as TextIn (no pos_of). Reads in small steps like the serial reader. */
TextIn *rs_wrap_gz(gzFile gz);

#endif
