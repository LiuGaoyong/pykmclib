/*
 * Minimal private MPI header shim for pykmclib's runtime mpi4py bridge.
 *
 * When built with KMC_MPI_BACKEND=bridge (the default for portable PyPI
 * wheels), this header satisfies `#include <mpi.h>` inside upstream
 * third_party/KMCLib/c++/src/mpih.h without linking any system libmpi.
 *
 * Every MPI_* symbol used by KMCLib is mapped via preprocessor macros to a
 * private `kmc_mpi_*` function compiled into `_backend` with hidden
 * visibility, preventing any dynamic-linker symbol collision when mpi4py loads
 * a real libmpi.so / libmpi.dylib / msmpi.dll / impi.dll in the same process.
 */

#ifndef KMC_MPI_BRIDGE_MPI_H
#define KMC_MPI_BRIDGE_MPI_H

#define KMC_MPI_BRIDGE 1

typedef int MPI_Comm;
typedef int MPI_Datatype;
typedef int MPI_Op;

#define MPI_COMM_WORLD 91
#define MPI_INT 1
#define MPI_DOUBLE 2
#define MPI_SUM 1

int kmc_mpi_init(int *argc, char ***argv);
int kmc_mpi_finalize();
int kmc_mpi_comm_rank(MPI_Comm comm, int *rank);
int kmc_mpi_comm_size(MPI_Comm comm, int *size);
int kmc_mpi_barrier(MPI_Comm comm);
int kmc_mpi_bcast(void *buffer, int count, MPI_Datatype datatype, int root, MPI_Comm comm);
int kmc_mpi_allreduce(const void *sendbuf, void *recvbuf, int count, MPI_Datatype datatype, MPI_Op op,
                      MPI_Comm comm);

#define MPI_Init kmc_mpi_init
#define MPI_Finalize kmc_mpi_finalize
#define MPI_Comm_rank kmc_mpi_comm_rank
#define MPI_Comm_size kmc_mpi_comm_size
#define MPI_Barrier kmc_mpi_barrier
#define MPI_Bcast kmc_mpi_bcast
#define MPI_Allreduce kmc_mpi_allreduce

#endif  // KMC_MPI_BRIDGE_MPI_H
