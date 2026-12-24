#pragma once

#include <mpi.h>

namespace Mpi {
inline int num_procs() {
    int res;
    MPI_Comm_size(MPI_COMM_WORLD, &res);
    return res;
}

inline int proc_rank() {
    int res;
    MPI_Comm_rank(MPI_COMM_WORLD, &res);
    return res;
}
}   // namespace Mpi
