#pragma once

#include <mpi.h>

#include <cstdint>
#include <stdexcept>
#include <type_traits>

namespace Mpi {
inline int num_procs() {
    static int res = [] {
        int value = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &value);
        return value;
    }();
    return res;
}

inline int proc_rank() {
    static int res = [] {
        int value = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &value);
        return value;
    }();
    return res;
}

template <typename T>
inline void allreduce_sum(T& value) {
    static_assert(std::is_trivially_copyable_v<T>);
    MPI_Datatype type = MPI_BYTE;
    if constexpr (std::is_same_v<T, double>) {
        type = MPI_DOUBLE;
    } else if constexpr (std::is_same_v<T, float>) {
        type = MPI_FLOAT;
    } else if constexpr (std::is_same_v<T, int>) {
        type = MPI_INT;
    } else if constexpr (std::is_same_v<T, int64_t>) {
        type = MPI_INT64_T;
    } else if constexpr (std::is_same_v<T, uint64_t>) {
        type = MPI_UINT64_T;
    } else if constexpr (std::is_same_v<T, long>) {
        type = MPI_LONG;
    }
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, type, MPI_SUM,
                  MPI_COMM_WORLD);
}

template <typename T>
inline void allreduce_max(T& value) {
    static_assert(std::is_trivially_copyable_v<T>);
    MPI_Datatype type = MPI_BYTE;
    if constexpr (std::is_same_v<T, double>) {
        type = MPI_DOUBLE;
    } else if constexpr (std::is_same_v<T, float>) {
        type = MPI_FLOAT;
    } else if constexpr (std::is_same_v<T, int>) {
        type = MPI_INT;
    } else if constexpr (std::is_same_v<T, int64_t>) {
        type = MPI_INT64_T;
    }
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, type, MPI_MAX, MPI_COMM_WORLD);
}

template <typename T>
inline void allreduce_min(T& value) {
    static_assert(std::is_trivially_copyable_v<T>);
    MPI_Datatype type = MPI_BYTE;
    if constexpr (std::is_same_v<T, double>) {
        type = MPI_DOUBLE;
    } else if constexpr (std::is_same_v<T, float>) {
        type = MPI_FLOAT;
    } else if constexpr (std::is_same_v<T, int>) {
        type = MPI_INT;
    } else if constexpr (std::is_same_v<T, int64_t>) {
        type = MPI_INT64_T;
    }
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, type, MPI_MIN, MPI_COMM_WORLD);
}

inline void barrier() {
    MPI_Barrier(MPI_COMM_WORLD);
}

}   // namespace Mpi
