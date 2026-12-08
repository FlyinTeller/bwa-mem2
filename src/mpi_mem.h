/* mpi_mem.h -- MPI build of `mem`: one mapping run on several nodes.
 *
 * Built only with USE_MPI=1. See mpi_mem.cpp for how it works. */
#ifndef MPI_MEM_H
#define MPI_MEM_H

#ifdef USE_MPI

#include "fastmap.h"

/* MPI_Init/MPI_Finalize around a `mem` run. After mpi_mem_init() an exit()
 * anywhere in the program ends the whole job instead of leaving the other
 * ranks waiting. A process that no MPI launcher started stays an ordinary
 * process: MPI is not initialised and mpi_mem_size() is 1. */
void mpi_mem_init(int *argc, char ***argv);
void mpi_mem_finalize(void);
int mpi_mem_rank(void);
int mpi_mem_size(void);
/* Name and version of the MPI library, for `version`. Needs no mpi_mem_init(). */
const char *mpi_mem_library(char *buf, int n);

/* With several ranks only rank 0 creates the output and writes the header:
 * on the others *out_path becomes "/dev/null". Call before the output is
 * opened. */
void mpi_mem_output_path(const char **out_path, bool *is_o);

typedef int (*mpi_mem_process_fn)(void *shared, gzFile gfp, gzFile gfp2, int pipe_threads);

/* Runs `process` (the pipeline of main_mem). With one rank that is all. With
 * several, rank 0 splits the input into cohorts, every rank runs the pipeline
 * on the cohorts it is given, and the output goes to the file in input order.
 * in1/in2: the read files as named on the command line (in2 may be NULL). */
int mpi_mem_run(ktp_aux_t *aux, mpi_mem_process_fn process, gzFile gfp, gzFile gfp2,
                int pipe_threads, const char *in1, const char *in2);

#endif /* USE_MPI */
#endif /* MPI_MEM_H */
