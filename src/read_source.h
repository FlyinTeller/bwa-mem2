/* read_source.h -- read files as text that can be entered in the middle.
 *
 * A FASTQ file is seen as one stream of text, whatever its container. Plain
 * files and BGZF files (bgzip) can be opened at any position, which lets
 * several readers work on parts of the same file. Anything else (ordinary
 * gzip, pipes) is a stream with one reader that starts at the front; for it,
 * rs_wrap_reader() puts the same interface on an open fast_reader.
 *
 * Text offsets count from where a source was opened. */
#ifndef READ_SOURCE_H
#define READ_SOURCE_H

#include <stdint.h>
#include "fast_reader.h"

enum {
    RS_STREAM = 0,   /* one reader, front to back */
    RS_PLAIN  = 1,   /* not compressed */
    RS_BGZF   = 2    /* gzip in independent blocks */
};

/* A place where reading can start. RS_PLAIN: a = byte offset in the file.
 * RS_BGZF: a = file offset of a block, b = bytes of its text to skip. */
struct RsPos { int64_t a, b; };

class TextIn {
public:
    virtual ~TextIn() {}
    /* Up to n bytes of text; fewer only at the end. 0: end, -1: error. */
    virtual int64_t read(char *buf, int64_t n) = 0;
    /* Where a reader has to start to get the text from offset t on. Only for
     * seekable sources, and only for t that forget() has not passed. */
    virtual RsPos pos_of(int64_t t) = 0;
    /* Only about n more bytes of text will be read: a source that works ahead
     * in groups (BGZF) need not prepare more. A hint; reading on still works. */
    virtual void expect(int64_t) {}
    /* Positions before text offset t are no longer asked for. */
    virtual void forget(int64_t) {}
    virtual const char *error() const { return "read error"; }
};

/* RS_PLAIN or RS_BGZF for a regular file of that kind, else RS_STREAM. */
int rs_kind(const char *fn);
const char *rs_kind_name(int kind);

/* Open fn (RS_PLAIN or RS_BGZF) at pos. threads > 1 inflates BGZF blocks in
 * parallel. NULL if the file cannot be opened (errno is set). */
TextIn *rs_open(const char *fn, int kind, RsPos pos, int threads);

/* Reads `in` ahead in a thread of its own, so that the caller's work on the
 * text and the reading (and inflating) overlap. Takes over `in`; pos_of() and
 * forget() are passed on. Up to `depth` chunks of `chunk` bytes are held. */
TextIn *rs_read_ahead(TextIn *in, int64_t chunk, int depth);

/* The text an open reader delivers; the reader stays the caller's. */
TextIn *rs_wrap_reader(fast_reader_t *fr);

#endif /* READ_SOURCE_H */
