/* mpi_writer.h -- write one rank's finished cohorts into a shared output file.
 *
 * A cohort's SAM text is submitted when it is complete and written when its
 * offset in the file is known, which another rank decides. Text that waits can
 * be parked in a spill file on fast local storage.
 *
 * Several nodes must not write into the same block of the file: on file
 * systems without cluster-wide page consistency (NFS) a client that starts
 * writing in the middle of a page fills the head of that page with zeros, over
 * what another node wrote there. So a rank can write only the whole blocks of
 * MPI_EDGE_ALIGN bytes of a cohort and hand the bytes before the first and
 * after the last block border (the cohort's "edges") to one rank that writes
 * the edges of everybody. */
#ifndef MPI_WRITER_H
#define MPI_WRITER_H

#include <stdint.h>
#include <vector>

#define MPI_EDGE_ALIGN (1LL << 20)
/* An edge message: four int64 {offset, length, offset, length} of the head and
 * tail pieces, then the bytes of the head, then those of the tail. */
#define MPI_EDGE_HDR ((int) (4 * sizeof(int64_t)))

struct MpiWriter;

/* Errors (a failed write, a full disk) do not return to the caller: they go
 * to fn with a message, from whichever thread met them, and fn must not
 * return. Default: print the message and abort(). */
void mpi_writer_on_error(void (*fn)(const char *msg));

/* fd: the output file, open for writing; closed by mpi_writer_finish().
 * cap: bytes of text kept in memory. spill_dir: where to park more, or NULL. */
MpiWriter *mpi_writer_open(int fd, int64_t cap, const char *spill_dir);
/* Cohort k is complete. buf (malloc) becomes the writer's. Any thread. */
void mpi_writer_submit(MpiWriter *w, int64_t k, char *buf, int64_t size);
/* Cohort k goes to offset off. With edge != NULL its edges are not written
 * here but put into *edge as an edge message. */
void mpi_writer_place(MpiWriter *w, int64_t k, int64_t off, std::vector<char> *edge);
/* True while new cohorts should wait because too much text is held. */
bool mpi_writer_full(MpiWriter *w);
/* Write the pieces of an edge message. */
void mpi_writer_edge(int fd, const char *msg, int64_t n);
/* Write what is left, sync and close the file. Fills the counters if given. */
void mpi_writer_finish(MpiWriter *w, double *write_s, double *bytes_written, double *bytes_spilled);
int mpi_writer_fd(const MpiWriter *w);

int mpi_pwrite_all(int fd, const char *buf, int64_t n, int64_t off);
int mpi_pread_all(int fd, char *buf, int64_t n, int64_t off);

#endif /* MPI_WRITER_H */
