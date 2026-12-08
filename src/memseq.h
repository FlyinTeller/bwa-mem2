/*************************************************************************************
                           The MIT License

   FASTA/Q parser of bwa (kseq.h) reading from memory.
*****************************************************************************************/

#ifndef MEMSEQ_HPP
#define MEMSEQ_HPP

#include <stdint.h>

struct memseq_t;
/* One read; the strings are valid until the next call. comment and qual may be NULL. */
struct memseq_rec_t { const char *name, *comment, *seq, *qual; int64_t l_seq; };

memseq_t *memseq_open(const char *text, int64_t len);
/* Text from a function instead: it returns the number of bytes, 0 at the end. */
typedef int (*memseq_read_fn)(void *ctx, void *buf, int len);
memseq_t *memseq_open_fn(memseq_read_fn fn, void *ctx);
int memseq_next(memseq_t *m, memseq_rec_t *r);   /* 1, or 0 at the end */
void memseq_close(memseq_t *m);

#endif
