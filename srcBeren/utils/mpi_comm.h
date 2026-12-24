#pragma once

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "core/vector3.h"

namespace Mpi {

inline bool initialized() {
    int flag = 0;
    MPI_Initialized(&flag);
    return flag != 0;
}

inline int num_procs() {
    if (!initialized()) {
        return 1;
    }
    int value = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &value);
    return value;
}

inline int proc_rank() {
    if (!initialized()) {
        return 0;
    }
    int value = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &value);
    return value;
}

template <typename T>
inline MPI_Datatype datatype() {
    static_assert(std::is_trivially_copyable_v<T>);
    if constexpr (std::is_same_v<T, double>) {
        return MPI_DOUBLE;
    } else if constexpr (std::is_same_v<T, float>) {
        return MPI_FLOAT;
    } else if constexpr (std::is_same_v<T, int>) {
        return MPI_INT;
    } else if constexpr (std::is_same_v<T, int64_t>) {
        return MPI_INT64_T;
    } else if constexpr (std::is_same_v<T, uint64_t>) {
        return MPI_UINT64_T;
    } else if constexpr (std::is_same_v<T, long>) {
        return MPI_LONG;
    } else if constexpr (std::is_same_v<T, unsigned char> || std::is_same_v<T, uint8_t>) {
        return MPI_UNSIGNED_CHAR;
    } else if constexpr (std::is_same_v<T, signed char> || std::is_same_v<T, int8_t>) {
        return MPI_INT8_T;
    } else {
        return MPI_BYTE;
    }
}

template <typename T>
inline void allreduce_sum(T* values, int count) {
    if (count <= 0 || num_procs() <= 1) {
        return;
    }
    MPI_Allreduce(MPI_IN_PLACE, values, count, datatype<T>(), MPI_SUM, MPI_COMM_WORLD);
}

template <typename T>
inline void allreduce_sum(T& value) {
    allreduce_sum(&value, 1);
}

template <typename T>
inline void allreduce_max(T* values, int count) {
    if (count <= 0 || num_procs() <= 1) {
        return;
    }
    MPI_Allreduce(MPI_IN_PLACE, values, count, datatype<T>(), MPI_MAX, MPI_COMM_WORLD);
}

template <typename T>
inline void allreduce_max(T& value) {
    allreduce_max(&value, 1);
}

template <typename T>
inline void allreduce_min(T& value) {
    if (num_procs() <= 1) {
        return;
    }
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, datatype<T>(), MPI_MIN, MPI_COMM_WORLD);
}

inline void barrier() {
    if (num_procs() <= 1) {
        return;
    }
    MPI_Barrier(MPI_COMM_WORLD);
}

// Sparse block-masked MPI_SUM allreduce for fields that are zero in most of
// the domain (e.g. plasma currents in a confined trap). Falls back to a single
// dense Allreduce when more than half of the blocks are active.
inline void allreduce_sparse_sum(double* values, int count) {
    if (count <= 0 || num_procs() <= 1) {
        return;
    }
    constexpr int width = 64;
    const int blocks = (count - 1) / width + 1;
    static std::vector<unsigned char> active;
    static std::vector<int> offsets;
    static std::vector<double> packed;
    active.resize(static_cast<size_t>(blocks));
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        int any = 0;
        const int first = b * width;
        const int len = std::min(width, count - first);
#pragma omp simd reduction(| : any)
        for (int i = 0; i < len; ++i) {
            any |= values[first + i] != 0.0;
        }
        active[b] = static_cast<unsigned char>(any);
    }
    MPI_Allreduce(MPI_IN_PLACE, active.data(), blocks, MPI_UNSIGNED_CHAR, MPI_MAX, MPI_COMM_WORLD);

    offsets.resize(static_cast<size_t>(blocks));
    int total = 0;
    for (int b = 0; b < blocks; ++b) {
        offsets[b] = total;
        if (active[b]) {
            total += std::min(width, count - b * width);
        }
    }
    if (total == 0) {
        return;
    }
    if (total > count / 2) {
        MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        return;
    }
    packed.resize(static_cast<size_t>(total));
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        if (active[b]) {
            std::copy_n(values + b * width, std::min(width, count - b * width), packed.data() + offsets[b]);
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, packed.data(), total, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        if (active[b]) {
            std::copy_n(packed.data() + offsets[b], std::min(width, count - b * width), values + b * width);
        }
    }
}

// Single source of truth for 3D Cartesian rank decomposition shared by
// particle containers (Array3DMpi) and the field equation system (EcsimFieldSystem).
struct DomainDecomp {
    Vector3I global_size{0, 0, 0};
    int px = 1, py = 1, pz = 1;
    int nprocs = 1;
    int rank = 0;
    Vector3I local_begin{0, 0, 0};
    Vector3I local_end{0, 0, 0};

    DomainDecomp() = default;

    explicit DomainDecomp(const Vector3I& size) {
        init(size);
    }

    void init(const Vector3I& size) {
        global_size = size;
        nprocs = num_procs();
        rank = proc_rank();
        const int n1 = size.x(), n2 = size.y(), n3 = size.z();
        int best_px = 1, best_py = 1, best_pz = 1;
        int best_score = std::numeric_limits<int>::max();
        long long best_sq_score = std::numeric_limits<long long>::max();
        for (int tx = 1; tx <= nprocs; ++tx) {
            if (nprocs % tx != 0) {
                continue;
            }
            for (int ty = 1; ty <= nprocs / tx; ++ty) {
                if ((nprocs / tx) % ty != 0) {
                    continue;
                }
                const int tz = nprocs / (tx * ty);
                const long long dx = (n1 + tx - 1) / tx;
                const long long dy = (n2 + ty - 1) / ty;
                const long long dz = (n3 + tz - 1) / tz;
                const int score = static_cast<int>(std::max({dx, dy, dz}));
                const long long sq_score = dx * dx + dy * dy + dz * dz;
                if (score < best_score || (score == best_score && sq_score < best_sq_score)) {
                    best_score = score;
                    best_sq_score = sq_score;
                    best_px = tx;
                    best_py = ty;
                    best_pz = tz;
                }
            }
        }
        px = best_px;
        py = best_py;
        pz = best_pz;
        auto [b, e] = box_of(rank);
        local_begin = b;
        local_end = e;
    }

    std::pair<Vector3I, Vector3I> box_of(int r) const noexcept {
        const int iz = r / (px * py);
        const int rem = r % (px * py);
        const int iy = rem / px;
        const int ix = rem % px;
        const Vector3I lo(global_size.x() * ix / px, global_size.y() * iy / py, global_size.z() * iz / pz);
        const Vector3I hi(global_size.x() * (ix + 1) / px, global_size.y() * (iy + 1) / py,
                          global_size.z() * (iz + 1) / pz);
        return {lo, hi};
    }

    Vector3I local_extent() const noexcept {
        return local_end - local_begin;
    }

    bool contains(int i, int j, int k) const noexcept {
        return i >= local_begin.x() && i < local_end.x() && j >= local_begin.y() && j < local_end.y() &&
               k >= local_begin.z() && k < local_end.z();
    }

    static int axis_owner(int coord, int n, int p) noexcept {
        int owner = static_cast<int>((static_cast<int64_t>(coord) + 1) * p - 1) / n;
        while (owner > 0 && coord < n * owner / p) {
            --owner;
        }
        while (owner + 1 < p && coord >= n * (owner + 1) / p) {
            ++owner;
        }
        return owner;
    }

    int owner_rank(int i, int j, int k) const noexcept {
        const int ox = axis_owner(i, global_size.x(), px);
        const int oy = axis_owner(j, global_size.y(), py);
        const int oz = axis_owner(k, global_size.z(), pz);
        return (oz * py + oy) * px + ox;
    }
};

}   // namespace Mpi
