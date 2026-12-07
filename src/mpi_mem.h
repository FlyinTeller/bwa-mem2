/*************************************************************************************
                           The MIT License

   MPI driver for "bwa-mem2 mem": distributes batches of reads over MPI ranks.
   See mpi_mem.cpp for the design.
*****************************************************************************************/

#ifndef MPI_MEM_HPP
#define MPI_MEM_HPP

#include "fastmap.h"

#ifdef USE_MPI

/* Start/stop MPI. After mpi_mem_init, any exit of the process that does not go
 * through mpi_mem_finalize aborts the whole MPI job. */
void mpi_mem_init(int *argc, char ***argv);
void mpi_mem_finalize(void);
int  mpi_mem_rank(void);
int  mpi_mem_size(void);

/* Map all reads using every rank. Called on all ranks after the index is loaded.
 * On rank 0, aux->ks/ks2 are the opened read files and aux->fp is the output
 * with the SAM header already written. out_fn is the -o argument or NULL;
 * in1 and in2 (or NULL) are the names of the read files, n_inflate is the
 * number of decompression threads that rank 0 runs, gz1 and gz2 (or NULL)
 * are the gzFile handles of the read files, nothing read from them yet. */
int  mpi_mem_run(ktp_aux_t *aux, char *ert_idx_prefix, const char *out_fn,
                 const char *in1, const char *in2, int n_inflate,
                 void *gz1, void *gz2);

#else

static inline int mpi_mem_rank(void) { return 0; }
static inline int mpi_mem_size(void) { return 1; }

#endif
#endif
