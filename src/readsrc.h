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
       RS_BGZF  = 2 }; /* gzip in independent blocks (bgzip, BAM) */

/* A place in a file where reading can start. PLAIN: a = byte offset.
   BGZF: a = file offset of a block, b = bytes of its text to skip. */
struct RsPos { int64_t a, b; };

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

/* Open fn (RS_PLAIN or RS_BGZF) at pos; threads > 1 inflates BGZF blocks in
   parallel. NULL if the file cannot be opened. */
TextIn *rs_open(const char *fn, int kind, RsPos pos, int threads);

/* A gzFile as TextIn (no pos_of). Reads in small steps like the serial reader. */
TextIn *rs_wrap_gz(gzFile gz);

#endif
