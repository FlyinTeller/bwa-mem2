/*************************************************************************************
                           The MIT License

   FASTA/Q parser of bwa (kseq.h) reading from memory. In a file of its own
   because kseq.h can be set up for one kind of input per source file only.
*****************************************************************************************/

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include "kseq.h"
#include "memseq.h"

struct MemSrc { const char *p; int64_t n, pos; memseq_read_fn fn; void *ctx; };

static int memsrc_read(MemSrc *m, void *buf, int len)
{
    if (m->fn) return m->fn(m->ctx, buf, len);
    int64_t k = m->n - m->pos < len ? m->n - m->pos : len;
    memcpy(buf, m->p + m->pos, k);
    m->pos += k;
    return (int) k;
}
KSEQ_INIT(MemSrc *, memsrc_read)

struct memseq_t { MemSrc src; kseq_t *ks; };

memseq_t *memseq_open(const char *text, int64_t len)
{
    memseq_t *m = (memseq_t *) calloc(1, sizeof(memseq_t));
    m->src.p = text; m->src.n = len; m->src.pos = 0;
    m->ks = kseq_init(&m->src);
    return m;
}

memseq_t *memseq_open_fn(memseq_read_fn fn, void *ctx)
{
    memseq_t *m = (memseq_t *) calloc(1, sizeof(memseq_t));
    m->src.fn = fn; m->src.ctx = ctx;
    m->ks = kseq_init(&m->src);
    return m;
}

int memseq_next(memseq_t *m, memseq_rec_t *r)
{
    kseq_t *ks = m->ks;
    if (kseq_read(ks) < 0) return 0;
    /* as trim_readno() of bwa.cpp */
    if (ks->name.l > 2 && ks->name.s[ks->name.l - 2] == '/' && isdigit(ks->name.s[ks->name.l - 1]))
        ks->name.l -= 2, ks->name.s[ks->name.l] = 0;
    r->name = ks->name.s;
    r->comment = ks->comment.l ? ks->comment.s : 0;
    r->seq = ks->seq.s;
    r->qual = ks->qual.l ? ks->qual.s : 0;
    r->l_seq = (int64_t) ks->seq.l;
    return 1;
}

void memseq_close(memseq_t *m)
{
    kseq_destroy(m->ks);
    free(m);
}
