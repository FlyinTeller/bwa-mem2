/* mpi_scan.h -- find the cohort borders of FASTQ input without parsing reads.
 *
 * The reader of `mem` ends a cohort at the first even read count at which the
 * cohort holds at least task_size bases. A scan walks over the same text and
 * reports where each cohort starts and how long its text is, so that another
 * reader can be given exactly one cohort. With streams it keeps the text. */
#ifndef MPI_SCAN_H
#define MPI_SCAN_H

#include <stdint.h>
#include "read_source.h"

struct ScanCohort {
    int64_t n_reads;      /* reads of both files */
    int64_t bases;
    RsPos pos[2];         /* seekable files: where the cohort starts */
    int64_t len[2];       /* bytes of text per file */
    char *text;           /* streams: the text, file 1 then file 2 (malloc); else NULL */
};

struct FqScan;

/* Scan one file or a pair. The sources become the scan's and are deleted by
 * fq_scan_close(). src2 may be NULL. keep_text: copy each cohort's text into
 * ScanCohort::text (for sources that cannot be opened in the middle). */
FqScan *fq_scan_open(TextIn *src1, const char *name1, TextIn *src2, const char *name2, bool keep_text);
/* The next cohort: 1, or 0 at the end of the input, or -1 with a message in
 * fq_scan_error(). */
int fq_scan_next(FqScan *s, int64_t task_size, ScanCohort *c);
const char *fq_scan_error(const FqScan *s);
void fq_scan_close(FqScan *s);

#endif /* MPI_SCAN_H */
