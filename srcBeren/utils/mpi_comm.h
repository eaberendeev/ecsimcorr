#pragma once

#ifdef BEREN_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "core/vector3.h"

namespace Mpi {

class Session {
   public:
    Session(int* argc, char*** argv) {
#ifdef BEREN_USE_MPI
        int flag = 0;
        MPI_Initialized(&flag);
        if (flag == 0) {
            int provided = 0;
            MPI_Init_thread(argc, argv, MPI_THREAD_FUNNELED, &provided);
            if (provided < MPI_THREAD_FUNNELED) {
                std::cerr << "MPI did not provide MPI_THREAD_FUNNELED support.\n";
                MPI_Finalize();
                std::exit(1);
            }
            owns_init_ = true;
        }
#else
        (void) argc;
        (void) argv;
#endif
    }

    ~Session() {
#ifdef BEREN_USE_MPI
        if (owns_init_) {
            int finalized = 0;
            MPI_Finalized(&finalized);
            if (finalized == 0) {
                MPI_Finalize();
            }
        }
#endif
    }

    Session(const Session&) = delete;
    Session& operator=(const Session&) = delete;

   private:
    bool owns_init_ = false;
};

inline bool initialized() {
#ifdef BEREN_USE_MPI
    int flag = 0;
    MPI_Initialized(&flag);
    return flag != 0;
#else
    return false;
#endif
}

inline int num_procs() {
#ifdef BEREN_USE_MPI
    if (!initialized()) {
        return 1;
    }
    int value = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &value);
    return value;
#else
    return 1;
#endif
}

inline int proc_rank() {
#ifdef BEREN_USE_MPI
    if (!initialized()) {
        return 0;
    }
    int value = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &value);
    return value;
#else
    return 0;
#endif
}

inline bool is_root() {
    return proc_rank() == 0;
}

#ifdef BEREN_USE_MPI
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
#endif

template <typename T>
inline void allreduce_sum(T* values, int count) {
#ifdef BEREN_USE_MPI
    if (count <= 0 || num_procs() <= 1) {
        return;
    }
    MPI_Allreduce(MPI_IN_PLACE, values, count, datatype<T>(), MPI_SUM, MPI_COMM_WORLD);
#else
    (void) values;
    (void) count;
#endif
}

template <typename T>
inline void allreduce_sum(T& value) {
    allreduce_sum(&value, 1);
}

template <typename T>
inline void allreduce_max(T* values, int count) {
#ifdef BEREN_USE_MPI
    if (count <= 0 || num_procs() <= 1) {
        return;
    }
    MPI_Allreduce(MPI_IN_PLACE, values, count, datatype<T>(), MPI_MAX, MPI_COMM_WORLD);
#else
    (void) values;
    (void) count;
#endif
}

template <typename T>
inline void allreduce_max(T& value) {
    allreduce_max(&value, 1);
}

template <typename T>
inline void allreduce_min(T& value) {
#ifdef BEREN_USE_MPI
    if (num_procs() <= 1) {
        return;
    }
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, datatype<T>(), MPI_MIN, MPI_COMM_WORLD);
#else
    (void) value;
#endif
}

inline void barrier() {
#ifdef BEREN_USE_MPI
    if (num_procs() <= 1) {
        return;
    }
    MPI_Barrier(MPI_COMM_WORLD);
#endif
}

template <typename T>
inline void alltoall(const T* sendbuf, int count, T* recvbuf) {
#ifdef BEREN_USE_MPI
    if (num_procs() <= 1) {
        if (count > 0 && sendbuf != recvbuf) {
            std::copy_n(sendbuf, count, recvbuf);
        }
        return;
    }
    MPI_Alltoall(sendbuf, count, datatype<T>(), recvbuf, count, datatype<T>(), MPI_COMM_WORLD);
#else
    if (count > 0 && sendbuf != recvbuf) {
        std::copy_n(sendbuf, count, recvbuf);
    }
#endif
}

template <typename T>
inline void alltoallv(const T* sendbuf, const int* sendcounts, const int* sdispls, T* recvbuf, const int* recvcounts,
                      const int* rdispls) {
#ifdef BEREN_USE_MPI
    if (num_procs() <= 1) {
        if (sendcounts[0] > 0) {
            std::copy_n(sendbuf + sdispls[0], sendcounts[0], recvbuf + rdispls[0]);
        }
        return;
    }
    MPI_Alltoallv(sendbuf, sendcounts, sdispls, datatype<T>(), recvbuf, recvcounts, rdispls, datatype<T>(),
                  MPI_COMM_WORLD);
#else
    (void) recvcounts;
    if (sendcounts[0] > 0) {
        std::copy_n(sendbuf + sdispls[0], sendcounts[0], recvbuf + rdispls[0]);
    }
#endif
}

inline void alltoallv_bytes(const void* sendbuf, const int* sendbytes, const int* sdispls, void* recvbuf,
                            const int* recvbytes, const int* rdispls) {
#ifdef BEREN_USE_MPI
    if (num_procs() <= 1) {
        if (sendbytes[0] > 0) {
            std::memcpy(static_cast<char*>(recvbuf) + rdispls[0], static_cast<const char*>(sendbuf) + sdispls[0],
                        static_cast<size_t>(sendbytes[0]));
        }
        return;
    }
    MPI_Alltoallv(sendbuf, sendbytes, sdispls, MPI_BYTE, recvbuf, recvbytes, rdispls, MPI_BYTE, MPI_COMM_WORLD);
#else
    (void) recvbytes;
    if (sendbytes[0] > 0) {
        std::memcpy(static_cast<char*>(recvbuf) + rdispls[0], static_cast<const char*>(sendbuf) + sdispls[0],
                    static_cast<size_t>(sendbytes[0]));
    }
#endif
}

template <typename T>
inline void allgatherv_inplace(T* data, const int* counts, const int* displs) {
#ifdef BEREN_USE_MPI
    if (num_procs() <= 1) {
        return;
    }
    MPI_Allgatherv(MPI_IN_PLACE, 0, datatype<T>(), data, counts, displs, datatype<T>(), MPI_COMM_WORLD);
#else
    (void) data;
    (void) counts;
    (void) displs;
#endif
}

// Point-to-point block allgather directly into the destination buffer.
template <typename T>
inline void allgather_blocks(T* data, const std::vector<int>& counts, const std::vector<int>& displs, int tag = 101) {
#ifdef BEREN_USE_MPI
    const int nprocs = num_procs();
    if (nprocs <= 1) {
        return;
    }
    const int rank = proc_rank();
    const int my_count = counts[rank];
    std::vector<MPI_Request> requests;
    requests.reserve(static_cast<size_t>(2 * (nprocs - 1)));
    for (int r = 0; r < nprocs; ++r) {
        if (r == rank || counts[r] == 0) {
            continue;
        }
        MPI_Request req;
        MPI_Irecv(data + displs[r], counts[r], datatype<T>(), r, tag, MPI_COMM_WORLD, &req);
        requests.push_back(req);
    }
    for (int r = 0; r < nprocs; ++r) {
        if (r == rank || my_count == 0) {
            continue;
        }
        MPI_Request req;
        MPI_Isend(data + displs[rank], my_count, datatype<T>(), r, tag, MPI_COMM_WORLD, &req);
        requests.push_back(req);
    }
    if (!requests.empty()) {
        MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
    }
#else
    (void) data;
    (void) counts;
    (void) displs;
    (void) tag;
#endif
}

template <typename T>
inline void send_raw(const T* data, int count, int dest, int tag) {
#ifdef BEREN_USE_MPI
    MPI_Send(data, count, datatype<T>(), dest, tag, MPI_COMM_WORLD);
#else
    (void) data;
    (void) count;
    (void) dest;
    (void) tag;
#endif
}

template <typename T>
inline void recv_raw(T* data, int count, int src, int tag) {
#ifdef BEREN_USE_MPI
    MPI_Recv(data, count, datatype<T>(), src, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
#else
    (void) data;
    (void) count;
    (void) src;
    (void) tag;
#endif
}

inline void send_bytes(const void* data, int byte_count, int dest, int tag) {
#ifdef BEREN_USE_MPI
    MPI_Send(data, byte_count, MPI_BYTE, dest, tag, MPI_COMM_WORLD);
#else
    (void) data;
    (void) byte_count;
    (void) dest;
    (void) tag;
#endif
}

inline void recv_bytes(void* data, int byte_count, int src, int tag) {
#ifdef BEREN_USE_MPI
    MPI_Recv(data, byte_count, MPI_BYTE, src, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
#else
    (void) data;
    (void) byte_count;
    (void) src;
    (void) tag;
#endif
}

// Sparse block-masked MPI_SUM allreduce for fields that are zero in most of
// the domain (e.g. symplectic currents or tiny-grid fallback).
inline void allreduce_sparse_sum(double* values, int count) {
#ifdef BEREN_USE_MPI
    if (count <= 0 || num_procs() <= 1) {
        return;
    }
    constexpr int width = 64;
    const int blocks = (count - 1) / width + 1;
    std::vector<unsigned char> active(static_cast<size_t>(blocks));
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

    std::vector<int> offsets(static_cast<size_t>(blocks));
    int total = 0;
    for (int b = 0; b < blocks; ++b) {
        offsets[b] = total;
        if (active[b] != 0) {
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
    std::vector<double> packed(static_cast<size_t>(total));
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        if (active[b] != 0) {
            std::copy_n(values + b * width, std::min(width, count - b * width), packed.data() + offsets[b]);
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, packed.data(), total, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        if (active[b] != 0) {
            std::copy_n(packed.data() + offsets[b], std::min(width, count - b * width), values + b * width);
        }
    }
#else
    (void) values;
    (void) count;
#endif
}

// Single source of truth for 3D Cartesian rank decomposition shared by
// particle containers (Array3DMpi), local fields, and EcsimFieldSystem.
struct DomainDecomp {
    Vector3I global_size{0, 0, 0};
    Vector3I procs{1, 1, 1};
    Vector3I local_begin{0, 0, 0};
    Vector3I local_end{0, 0, 0};

    DomainDecomp() = default;

    explicit DomainDecomp(const Vector3I& size) {
        init(size);
    }

    void init(const Vector3I& size) {
        global_size = size;
        const int nprocs = num_procs();
        const int rank = proc_rank();
        const int n1 = size.x();
        const int n2 = size.y();
        const int n3 = size.z();
        Vector3I best_procs(1, 1, 1);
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
                // On ties prefer larger tz (symmetric along Z for cylindrical traps).
                const bool better = (score < best_score) || (score == best_score && sq_score < best_sq_score) ||
                                    (score == best_score && sq_score == best_sq_score && tz > best_procs.z());
                if (better) {
                    best_score = score;
                    best_sq_score = sq_score;
                    best_procs = Vector3I(tx, ty, tz);
                }
            }
        }
        procs = best_procs;
        const std::pair<Vector3I, Vector3I> box = box_of(rank);
        local_begin = box.first;
        local_end = box.second;
    }

    std::pair<Vector3I, Vector3I> box_of(int r) const noexcept {
        const Vector3I c = coords_of(r);
        const Vector3I lo(global_size.x() * c.x() / procs.x(), global_size.y() * c.y() / procs.y(),
                          global_size.z() * c.z() / procs.z());
        const Vector3I hi(global_size.x() * (c.x() + 1) / procs.x(), global_size.y() * (c.y() + 1) / procs.y(),
                          global_size.z() * (c.z() + 1) / procs.z());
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
        if (n <= 0 || p <= 1) {
            return 0;
        }
        int owner = static_cast<int>(((static_cast<int64_t>(coord) + 1) * p - 1) / n);
        owner = std::clamp(owner, 0, p - 1);
        while (owner > 0 && coord < n * owner / p) {
            --owner;
        }
        while (owner + 1 < p && coord >= n * (owner + 1) / p) {
            ++owner;
        }
        return owner;
    }

    int owner_rank(int i, int j, int k) const noexcept {
        const int ox = axis_owner(i, global_size.x(), procs.x());
        const int oy = axis_owner(j, global_size.y(), procs.y());
        const int oz = axis_owner(k, global_size.z(), procs.z());
        return rank_of(ox, oy, oz);
    }

    Vector3I coords_of(int r) const noexcept {
        const int px = procs.x();
        const int py = procs.y();
        const int iz = r / (px * py);
        const int rem = r % (px * py);
        return {rem % px, rem / px, iz};
    }

    int rank_of(int cx, int cy, int cz) const noexcept {
        return (cz * procs.y() + cy) * procs.x() + cx;
    }
};

// 3D Cartesian face-halo exchanger for Field3d buffers (both local-box and global)
// aligned with DomainDecomp. Replaces global field Allgather/Allreduce with
// O(surface) 3-sweep neighbor exchanges (halo width H=3 covers Linear, Quadratic
// Esirkepov, curl, and M). Falls back to global exchange on tiny grids.
class FieldHalo {
   public:
    static constexpr int kDefaultHalo = 3;

    FieldHalo() = default;

    void init(const Vector3I& size, const std::array<bool, 3>& periodic, int ghost_cells, int halo = kDefaultHalo) {
        decomp_.init(size);
        periodic_ = periodic;
        ghost_ = ghost_cells;
        halo_ = halo;

        const Vector3I procs = decomp_.procs;
        const Vector3I coords = decomp_.coords_of(proc_rank());
        const Vector3I lo = decomp_.local_begin;
        const Vector3I hi = decomp_.local_end;

        const int periodic_min_width = std::max(halo_, 2 * ghost_ + 2);
        can_halo_ = true;
        for (int a = 0; a < 3; ++a) {
            if (procs[a] > 1) {
                const int min_width = size[a] / procs[a];
                if (min_width < halo_) {
                    can_halo_ = false;
                }
                if (periodic_[a]) {
                    const int period = size[a] - 2 * ghost_ - 1;
                    if (period < periodic_min_width || min_width < periodic_min_width) {
                        can_halo_ = false;
                    }
                }
            }
        }

        if (!can_halo_ || num_procs() <= 1) {
            pad_lo_ = Vector3I(0, 0, 0);
            pad_hi_ = size;
            return;
        }

        const int periodic_extra = (ghost_ < 2) ? 1 : 0;
        for (int a = 0; a < 3; ++a) {
            if (procs[a] == 1) {
                pad_lo_[a] = 0;
                pad_hi_[a] = size[a];
            } else {
                if (coords[a] > 0) {
                    pad_lo_[a] = lo[a] - halo_;
                } else {
                    pad_lo_[a] = periodic_[a] ? -periodic_extra : 0;
                }
                if (coords[a] + 1 < procs[a]) {
                    pad_hi_[a] = hi[a] + halo_;
                } else {
                    pad_hi_[a] = periodic_[a] ? size[a] + periodic_extra : size[a];
                }
            }
        }
    }

    const DomainDecomp& decomp() const noexcept {
        return decomp_;
    }

    Vector3I lo() const noexcept {
        return decomp_.local_begin;
    }

    Vector3I hi() const noexcept {
        return decomp_.local_end;
    }

    Vector3I pad_lo() const noexcept {
        return pad_lo_;
    }

    Vector3I pad_hi() const noexcept {
        return pad_hi_;
    }

    // Storage-clamped padded bounds inside [0, global_size).
    Vector3I storage_pad_lo() const noexcept {
        return Vector3I(std::max(0, pad_lo_.x()), std::max(0, pad_lo_.y()), std::max(0, pad_lo_.z()));
    }

    Vector3I storage_pad_hi() const noexcept {
        const Vector3I s = decomp_.global_size;
        return Vector3I(std::min(s.x(), pad_hi_.x()), std::min(s.y(), pad_hi_.y()), std::min(s.z(), pad_hi_.z()));
    }

    bool can_halo() const noexcept {
        return can_halo_;
    }

    bool use_local_storage() const noexcept {
        return can_halo_ && num_procs() > 1;
    }

    // Synchronize the H-cell halo around [lo, hi) and periodic ghost bands.
    void exchange_halo(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd = 3) const {
        if (num_procs() <= 1) {
            return;
        }
        if (!can_halo_) {
            assert(origin == Vector3I(0, 0, 0) && alloc_size == decomp_.global_size);
            gather_all_global(data, nd);
            for (int a = 0; a < 3; ++a) {
                if (periodic_[a]) {
                    copy_local_periodic(data, decomp_.global_size, nd, a, ghost_);
                }
            }
            return;
        }
#ifdef BEREN_USE_MPI
        const Vector3I size = decomp_.global_size;
        const Vector3I procs = decomp_.procs;
        const Vector3I coords = decomp_.coords_of(proc_rank());
        const Vector3I lo = decomp_.local_begin;
        const Vector3I hi = decomp_.local_end;
        const Vector3I s_pad_lo = storage_pad_lo();
        const Vector3I s_pad_hi = storage_pad_hi();

        for (int a = 0; a < 3; ++a) {
            if (procs[a] <= 1) {
                continue;
            }
            Vector3I t_lo = lo;
            Vector3I t_hi = hi;
            for (int prev = 0; prev < a; ++prev) {
                t_lo[prev] = s_pad_lo[prev];
                t_hi[prev] = s_pad_hi[prev];
            }

            // 1) Synchronize periodic ghost bands across opposite ends of axis `a`.
            if (periodic_[a]) {
                const int period = size[a] - 2 * ghost_ - 1;
                if (coords[a] == 0) {
                    Vector3I peer = coords;
                    peer[a] = procs[a] - 1;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    const size_t send_n = slab_size(t_lo, t_hi, a, ghost_ + 1, nd);
                    const size_t recv_n = slab_size(t_lo, t_hi, a, ghost_, nd);
                    send_lo_.resize(send_n);
                    recv_lo_.resize(recv_n);
                    pack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_, 2 * ghost_ + 1, send_lo_.data());
                    MPI_Request reqs[2];
                    MPI_Irecv(recv_lo_.data(), static_cast<int>(recv_n), MPI_DOUBLE, peer_rank, 410 + a, MPI_COMM_WORLD,
                              &reqs[0]);
                    MPI_Isend(send_lo_.data(), static_cast<int>(send_n), MPI_DOUBLE, peer_rank, 420 + a, MPI_COMM_WORLD,
                              &reqs[1]);
                    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
                    unpack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, 0, ghost_, recv_lo_.data());
                } else if (coords[a] == procs[a] - 1) {
                    Vector3I peer = coords;
                    peer[a] = 0;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    const size_t send_n = slab_size(t_lo, t_hi, a, ghost_, nd);
                    const size_t recv_n = slab_size(t_lo, t_hi, a, ghost_ + 1, nd);
                    send_hi_.resize(send_n);
                    recv_hi_.resize(recv_n);
                    pack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, period, period + ghost_, send_hi_.data());
                    MPI_Request reqs[2];
                    MPI_Irecv(recv_hi_.data(), static_cast<int>(recv_n), MPI_DOUBLE, peer_rank, 420 + a, MPI_COMM_WORLD,
                              &reqs[0]);
                    MPI_Isend(send_hi_.data(), static_cast<int>(send_n), MPI_DOUBLE, peer_rank, 410 + a, MPI_COMM_WORLD,
                              &reqs[1]);
                    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
                    unpack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, period + ghost_, size[a], recv_hi_.data());
                }
            }

            // 2) Exchange internal H-cell halos with adjacent ranks along axis `a`.
            const bool has_prev = coords[a] > 0;
            const bool has_next = coords[a] + 1 < procs[a];
            const size_t slab_n = slab_size(t_lo, t_hi, a, halo_, nd);
            MPI_Request reqs[4];
            int nreq = 0;
            if (has_prev) {
                Vector3I peer = coords;
                peer[a] = coords[a] - 1;
                const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                send_lo_.resize(slab_n);
                recv_lo_.resize(slab_n);
                pack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, lo[a], lo[a] + halo_, send_lo_.data());
                MPI_Irecv(recv_lo_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 430 + a, MPI_COMM_WORLD,
                          &reqs[nreq++]);
                MPI_Isend(send_lo_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 440 + a, MPI_COMM_WORLD,
                          &reqs[nreq++]);
            }
            if (has_next) {
                Vector3I peer = coords;
                peer[a] = coords[a] + 1;
                const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                send_hi_.resize(slab_n);
                recv_hi_.resize(slab_n);
                pack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, hi[a] - halo_, hi[a], send_hi_.data());
                MPI_Irecv(recv_hi_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 440 + a, MPI_COMM_WORLD,
                          &reqs[nreq++]);
                MPI_Isend(send_hi_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 430 + a, MPI_COMM_WORLD,
                          &reqs[nreq++]);
            }
            if (nreq > 0) {
                MPI_Waitall(nreq, reqs, MPI_STATUSES_IGNORE);
            }
            if (has_prev) {
                unpack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, lo[a] - halo_, lo[a], recv_lo_.data());
            }
            if (has_next) {
                unpack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, hi[a], hi[a] + halo_, recv_hi_.data());
            }
        }
#else
        (void) data;
        (void) origin;
        (void) alloc_size;
        (void) nd;
#endif
    }

    // Sum deposited halo currents from neighbors into [lo, hi) and fold periodic
    // ghost & wrap bands so every owned node holds exact global current.
    void exchange_add_current(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd = 3) const {
        const Vector3I size = decomp_.global_size;
        const int overlap = 2 * ghost_ + 1;
        const int nprocs = num_procs();

        if (nprocs > 1 && !can_halo_) {
            assert(origin == Vector3I(0, 0, 0) && alloc_size == size);
            allreduce_sparse_sum(data, size.prod() * nd);
            for (int a = 0; a < 3; ++a) {
                if (periodic_[a]) {
                    fold_local_periodic(data, origin, alloc_size, size, nd, Vector3I(0, 0, 0), size, a, overlap);
                }
            }
            return;
        }

        const Vector3I procs = decomp_.procs;
#ifdef BEREN_USE_MPI
        const Vector3I coords = decomp_.coords_of(proc_rank());
#endif
        const Vector3I lo = decomp_.local_begin;
        const Vector3I hi = decomp_.local_end;

#ifdef BEREN_USE_MPI
        // 1) Reverse 3-sweep (Z -> Y -> X) adds internal halo deposits into owners and zeroes sent halos.
        if (nprocs > 1) {
            for (int a = 2; a >= 0; --a) {
                if (procs[a] <= 1) {
                    continue;
                }
                Vector3I t_lo = lo;
                Vector3I t_hi = hi;
                for (int prev = 0; prev < a; ++prev) {
                    t_lo[prev] = pad_lo_[prev];
                    t_hi[prev] = pad_hi_[prev];
                }
                const bool has_prev = coords[a] > 0;
                const bool has_next = coords[a] + 1 < procs[a];
                const size_t slab_n = slab_size(t_lo, t_hi, a, halo_, nd);
                MPI_Request reqs[4];
                int nreq = 0;
                if (has_prev) {
                    Vector3I peer = coords;
                    peer[a] = coords[a] - 1;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    send_lo_.resize(slab_n);
                    recv_lo_.resize(slab_n);
                    pack_and_zero_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, lo[a] - halo_, lo[a],
                                       send_lo_.data());
                    MPI_Irecv(recv_lo_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 450 + a, MPI_COMM_WORLD,
                              &reqs[nreq++]);
                    MPI_Isend(send_lo_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 460 + a, MPI_COMM_WORLD,
                              &reqs[nreq++]);
                }
                if (has_next) {
                    Vector3I peer = coords;
                    peer[a] = coords[a] + 1;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    send_hi_.resize(slab_n);
                    recv_hi_.resize(slab_n);
                    pack_and_zero_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, hi[a], hi[a] + halo_,
                                       send_hi_.data());
                    MPI_Irecv(recv_hi_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 460 + a, MPI_COMM_WORLD,
                              &reqs[nreq++]);
                    MPI_Isend(send_hi_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 450 + a, MPI_COMM_WORLD,
                              &reqs[nreq++]);
                }
                if (nreq > 0) {
                    MPI_Waitall(nreq, reqs, MPI_STATUSES_IGNORE);
                }
                if (has_prev) {
                    unpack_add_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, lo[a], lo[a] + halo_, recv_lo_.data());
                }
                if (has_next) {
                    unpack_add_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, hi[a] - halo_, hi[a], recv_hi_.data());
                }
            }
        }
#endif

        // 2) Fold periodic ghost + wrap bands along each periodic axis (X -> Y -> Z).
        for (int a = 0; a < 3; ++a) {
            if (!periodic_[a]) {
                continue;
            }
            Vector3I t_lo = lo;
            Vector3I t_hi = hi;
            for (int next = a + 1; next < 3; ++next) {
                if (periodic_[next] && procs[next] > 1) {
                    t_lo[next] = pad_lo_[next];
                    t_hi[next] = pad_hi_[next];
                }
            }
            if (procs[a] == 1) {
                fold_local_periodic(data, origin, alloc_size, size, nd, t_lo, t_hi, a, overlap);
            }
#ifdef BEREN_USE_MPI
            else {
                // Physical owners along axis `a` are [ghost_, ghost_ + period).
                // Rank 0 folds [pad_lo_[a], ghost_) -> rank P-1 [ghost_ + period - w_lo, ghost_ + period).
                // Rank P-1 folds [ghost_ + period, pad_hi_[a]) -> rank 0 [ghost_, ghost_ + w_hi).
                const int period = size[a] - overlap;
                const int periodic_extra = (ghost_ < 2) ? 1 : 0;
                const int w_lo = ghost_ + periodic_extra;
                const int w_hi = (ghost_ + 1) + periodic_extra;
                if (coords[a] == 0) {
                    Vector3I peer = coords;
                    peer[a] = procs[a] - 1;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    const size_t send_n = slab_size(t_lo, t_hi, a, w_lo, nd);
                    const size_t recv_n = slab_size(t_lo, t_hi, a, w_hi, nd);
                    send_lo_.resize(send_n);
                    recv_lo_.resize(recv_n);
                    pack_and_zero_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, -periodic_extra, ghost_,
                                       send_lo_.data());
                    MPI_Request reqs[2];
                    MPI_Irecv(recv_lo_.data(), static_cast<int>(recv_n), MPI_DOUBLE, peer_rank, 470 + a, MPI_COMM_WORLD,
                              &reqs[0]);
                    MPI_Isend(send_lo_.data(), static_cast<int>(send_n), MPI_DOUBLE, peer_rank, 480 + a, MPI_COMM_WORLD,
                              &reqs[1]);
                    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
                    unpack_add_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_, ghost_ + w_hi,
                                    recv_lo_.data());

                    // Copy finalized owner faces back to periodic ghost bands so J matches serial everywhere.
                    const size_t copy_send_n = slab_size(t_lo, t_hi, a, ghost_ + 1, nd);
                    const size_t copy_recv_n = slab_size(t_lo, t_hi, a, ghost_, nd);
                    send_lo_.resize(copy_send_n);
                    recv_lo_.resize(copy_recv_n);
                    pack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_, 2 * ghost_ + 1, send_lo_.data());
                    MPI_Irecv(recv_lo_.data(), static_cast<int>(copy_recv_n), MPI_DOUBLE, peer_rank, 490 + a,
                              MPI_COMM_WORLD, &reqs[0]);
                    MPI_Isend(send_lo_.data(), static_cast<int>(copy_send_n), MPI_DOUBLE, peer_rank, 495 + a,
                              MPI_COMM_WORLD, &reqs[1]);
                    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
                    unpack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, 0, ghost_, recv_lo_.data());
                } else if (coords[a] == procs[a] - 1) {
                    Vector3I peer = coords;
                    peer[a] = 0;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    const size_t send_n = slab_size(t_lo, t_hi, a, w_hi, nd);
                    const size_t recv_n = slab_size(t_lo, t_hi, a, w_lo, nd);
                    send_hi_.resize(send_n);
                    recv_hi_.resize(recv_n);
                    pack_and_zero_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_ + period,
                                       size[a] + periodic_extra, send_hi_.data());
                    MPI_Request reqs[2];
                    MPI_Irecv(recv_hi_.data(), static_cast<int>(recv_n), MPI_DOUBLE, peer_rank, 480 + a, MPI_COMM_WORLD,
                              &reqs[0]);
                    MPI_Isend(send_hi_.data(), static_cast<int>(send_n), MPI_DOUBLE, peer_rank, 470 + a, MPI_COMM_WORLD,
                              &reqs[1]);
                    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
                    unpack_add_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_ + period - w_lo,
                                    ghost_ + period, recv_hi_.data());

                    const size_t copy_send_n = slab_size(t_lo, t_hi, a, ghost_, nd);
                    const size_t copy_recv_n = slab_size(t_lo, t_hi, a, ghost_ + 1, nd);
                    send_hi_.resize(copy_send_n);
                    recv_hi_.resize(copy_recv_n);
                    pack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, period, period + ghost_, send_hi_.data());
                    MPI_Irecv(recv_hi_.data(), static_cast<int>(copy_recv_n), MPI_DOUBLE, peer_rank, 495 + a,
                              MPI_COMM_WORLD, &reqs[0]);
                    MPI_Isend(send_hi_.data(), static_cast<int>(copy_send_n), MPI_DOUBLE, peer_rank, 490 + a,
                              MPI_COMM_WORLD, &reqs[1]);
                    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
                    unpack_slab(data, origin, alloc_size, nd, t_lo, t_hi, a, period + ghost_, size[a], recv_hi_.data());
                }
            }
#endif
        }
    }

    // Gather every rank's owned box [lo, hi) from `src` (local or global layout)
    // into a globally complete buffer `dst` (global layout origin={0,0,0}, size=global_size).
    void gather_to_global(const double* src, const Vector3I& src_origin, const Vector3I& src_alloc, double* dst,
                          int nd = 3) const {
        const Vector3I size = decomp_.global_size;
        const int nprocs = num_procs();
        if (nprocs <= 1) {
            if (src != dst) {
                assert(src_origin == Vector3I(0, 0, 0) && src_alloc == size);
                std::copy_n(src, static_cast<size_t>(size.prod()) * nd, dst);
            }
            return;
        }
#ifdef BEREN_USE_MPI
        const int rank = proc_rank();
        std::vector<int> counts(nprocs);
        std::vector<int> displs(nprocs);
        int total = 0;
        for (int r = 0; r < nprocs; ++r) {
            const std::pair<Vector3I, Vector3I> box = decomp_.box_of(r);
            const Vector3I ext = box.second - box.first;
            counts[r] = ext.prod() * nd;
            displs[r] = total;
            total += counts[r];
        }
        std::vector<double> send_buf(static_cast<size_t>(counts[rank]));
        pack_box(src, src_origin, src_alloc, nd, decomp_.local_begin, decomp_.local_end, send_buf.data());
        std::vector<double> recv_buf(static_cast<size_t>(total));
        MPI_Allgatherv(send_buf.data(), counts[rank], MPI_DOUBLE, recv_buf.data(), counts.data(), displs.data(),
                       MPI_DOUBLE, MPI_COMM_WORLD);
        for (int r = 0; r < nprocs; ++r) {
            const std::pair<Vector3I, Vector3I> box = decomp_.box_of(r);
            unpack_box(dst, Vector3I(0, 0, 0), size, nd, box.first, box.second, recv_buf.data() + displs[r]);
        }
#else
        (void) src;
        (void) src_origin;
        (void) src_alloc;
        (void) dst;
        (void) nd;
#endif
    }

    void gather_all_global(double* data, int nd = 3) const {
        gather_to_global(data, Vector3I(0, 0, 0), decomp_.global_size, data, nd);
    }

   private:
    static size_t slab_size(const Vector3I& t_lo, const Vector3I& t_hi, int axis, int width, int nd) noexcept {
        Vector3I ext = t_hi - t_lo;
        ext[axis] = width;
        return static_cast<size_t>(ext.x()) * ext.y() * ext.z() * nd;
    }

    static void box_bounds(const Vector3I& t_lo, const Vector3I& t_hi, int axis, int a0, int a1, Vector3I& b,
                           Vector3I& e) noexcept {
        b = t_lo;
        e = t_hi;
        b[axis] = a0;
        e[axis] = a1;
    }

    static size_t line_offset(const Vector3I& origin, const Vector3I& alloc_size, int nd, int i, int j,
                              int k) noexcept {
        return static_cast<size_t>(nd) *
               (((static_cast<size_t>(i - origin.x()) * alloc_size.y()) + (j - origin.y())) * alloc_size.z() +
                (k - origin.z()));
    }

    enum class SlabOp { Pack, PackAndZero, Unpack, UnpackAdd };

    template <SlabOp Op, typename DataPtr, typename BufPtr>
    static void transfer_box(DataPtr data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                             const Vector3I& b, const Vector3I& e, BufPtr buf) noexcept {
        const int zlen = (e.z() - b.z()) * nd;
        const int dy = e.y() - b.y();
        const int total = (e.x() - b.x()) * dy * zlen;
#pragma omp parallel for collapse(2) schedule(static) if (total >= 16384)
        for (int i = b.x(); i < e.x(); ++i) {
            for (int j = b.y(); j < e.y(); ++j) {
                auto* field_line = data + line_offset(origin, alloc_size, nd, i, j, b.z());
                auto* buf_line = buf + static_cast<size_t>((i - b.x()) * dy + (j - b.y())) * zlen;
                if constexpr (Op == SlabOp::Pack) {
                    std::copy_n(field_line, zlen, buf_line);
                } else if constexpr (Op == SlabOp::PackAndZero) {
                    std::copy_n(field_line, zlen, buf_line);
                    std::fill_n(field_line, zlen, 0.0);
                } else if constexpr (Op == SlabOp::Unpack) {
                    std::copy_n(buf_line, zlen, field_line);
                } else if constexpr (Op == SlabOp::UnpackAdd) {
#pragma omp simd
                    for (int k = 0; k < zlen; ++k) {
                        field_line[k] += buf_line[k];
                    }
                }
            }
        }
    }

    static void pack_box(const double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                         const Vector3I& b, const Vector3I& e, double* out) noexcept {
        transfer_box<SlabOp::Pack>(data, origin, alloc_size, nd, b, e, out);
    }

    static void unpack_box(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd, const Vector3I& b,
                           const Vector3I& e, const double* in) noexcept {
        transfer_box<SlabOp::Unpack>(data, origin, alloc_size, nd, b, e, in);
    }

    static void pack_slab(const double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                          const Vector3I& t_lo, const Vector3I& t_hi, int axis, int a0, int a1, double* out) noexcept {
        Vector3I b;
        Vector3I e;
        box_bounds(t_lo, t_hi, axis, a0, a1, b, e);
        transfer_box<SlabOp::Pack>(data, origin, alloc_size, nd, b, e, out);
    }

    static void unpack_slab(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                            const Vector3I& t_lo, const Vector3I& t_hi, int axis, int a0, int a1,
                            const double* in) noexcept {
        Vector3I b;
        Vector3I e;
        box_bounds(t_lo, t_hi, axis, a0, a1, b, e);
        transfer_box<SlabOp::Unpack>(data, origin, alloc_size, nd, b, e, in);
    }

    static void pack_and_zero_slab(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                                   const Vector3I& t_lo, const Vector3I& t_hi, int axis, int a0, int a1,
                                   double* out) noexcept {
        Vector3I b;
        Vector3I e;
        box_bounds(t_lo, t_hi, axis, a0, a1, b, e);
        transfer_box<SlabOp::PackAndZero>(data, origin, alloc_size, nd, b, e, out);
    }

    static void unpack_add_slab(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                                const Vector3I& t_lo, const Vector3I& t_hi, int axis, int a0, int a1,
                                const double* in) noexcept {
        Vector3I b;
        Vector3I e;
        box_bounds(t_lo, t_hi, axis, a0, a1, b, e);
        transfer_box<SlabOp::UnpackAdd>(data, origin, alloc_size, nd, b, e, in);
    }

    static void copy_local_periodic(double* data, const Vector3I& size, int nd, int axis, int ghost) {
        const int overlap = 2 * ghost + 1;
        const int period = size[axis] - overlap;
        if (period <= 0) {
            return;
        }
        const int a1 = (axis + 1) % 3;
        const int a2 = (axis + 2) % 3;
        const Vector3I origin(0, 0, 0);
        for (int u = 0; u < size[a1]; ++u) {
            for (int v = 0; v < size[a2]; ++v) {
                Vector3I src;
                Vector3I dst;
                src[a1] = u;
                src[a2] = v;
                dst[a1] = u;
                dst[a2] = v;
                for (int k = 0; k < ghost; ++k) {
                    int mod = (k - ghost) % period;
                    if (mod < 0) {
                        mod += period;
                    }
                    src[axis] = ghost + mod;
                    dst[axis] = k;
                    const size_t s_off = line_offset(origin, size, nd, src.x(), src.y(), src.z());
                    const size_t d_off = line_offset(origin, size, nd, dst.x(), dst.y(), dst.z());
                    std::copy_n(data + s_off, nd, data + d_off);
                }
                for (int k = ghost + period; k < size[axis]; ++k) {
                    const int mod = (k - ghost) % period;
                    src[axis] = ghost + mod;
                    dst[axis] = k;
                    const size_t s_off = line_offset(origin, size, nd, src.x(), src.y(), src.z());
                    const size_t d_off = line_offset(origin, size, nd, dst.x(), dst.y(), dst.z());
                    std::copy_n(data + s_off, nd, data + d_off);
                }
            }
        }
    }

    static void fold_local_periodic(double* data, const Vector3I& origin, const Vector3I& alloc_size,
                                    const Vector3I& size, int nd, const Vector3I& lo, const Vector3I& hi, int axis,
                                    int overlap) {
        const int period = size[axis] - overlap;
        const auto idx = [&](int i, int j, int k, int d) noexcept {
            return static_cast<size_t>(d) + line_offset(origin, alloc_size, nd, i, j, k);
        };
        if (period < overlap) {
            const int ghost = (overlap - 1) / 2;
            const int a1 = (axis + 1) % 3;
            const int a2 = (axis + 2) % 3;
            std::vector<double> sums(static_cast<size_t>(period));
            for (int u = lo[a1]; u < hi[a1]; ++u) {
                for (int v = lo[a2]; v < hi[a2]; ++v) {
                    Vector3I node;
                    node[a1] = u;
                    node[a2] = v;
                    for (int d = 0; d < nd; ++d) {
                        std::fill(sums.begin(), sums.end(), 0.0);
                        for (int k = 0; k < size[axis]; ++k) {
                            node[axis] = k;
                            int mod = (k - ghost) % period;
                            if (mod < 0) {
                                mod += period;
                            }
                            sums[mod] += data[idx(node.x(), node.y(), node.z(), d)];
                        }
                        for (int k = 0; k < size[axis]; ++k) {
                            node[axis] = k;
                            int mod = (k - ghost) % period;
                            if (mod < 0) {
                                mod += period;
                            }
                            data[idx(node.x(), node.y(), node.z(), d)] = sums[mod];
                        }
                    }
                }
            }
            return;
        }
        if (axis == 0) {
            const int work = overlap * (hi.y() - lo.y()) * (hi.z() - lo.z());
#pragma omp parallel for collapse(2) schedule(static) if (work >= 4096)
            for (int i = 0; i < overlap; ++i) {
                for (int j = lo.y(); j < hi.y(); ++j) {
                    double* a_ptr = data + idx(i, j, lo.z(), 0);
                    double* b_ptr = data + idx(i + period, j, lo.z(), 0);
                    const int len = (hi.z() - lo.z()) * nd;
#pragma omp simd
                    for (int k = 0; k < len; ++k) {
                        const double s = a_ptr[k] + b_ptr[k];
                        a_ptr[k] = s;
                        b_ptr[k] = s;
                    }
                }
            }
        } else if (axis == 1) {
            const int work = (hi.x() - lo.x()) * overlap * (hi.z() - lo.z());
#pragma omp parallel for collapse(2) schedule(static) if (work >= 4096)
            for (int i = lo.x(); i < hi.x(); ++i) {
                for (int j = 0; j < overlap; ++j) {
                    double* a_ptr = data + idx(i, j, lo.z(), 0);
                    double* b_ptr = data + idx(i, j + period, lo.z(), 0);
                    const int len = (hi.z() - lo.z()) * nd;
#pragma omp simd
                    for (int k = 0; k < len; ++k) {
                        const double s = a_ptr[k] + b_ptr[k];
                        a_ptr[k] = s;
                        b_ptr[k] = s;
                    }
                }
            }
        } else {
            const int work = (hi.x() - lo.x()) * (hi.y() - lo.y()) * overlap;
#pragma omp parallel for collapse(2) schedule(static) if (work >= 4096)
            for (int i = lo.x(); i < hi.x(); ++i) {
                for (int j = lo.y(); j < hi.y(); ++j) {
                    for (int k = 0; k < overlap; ++k) {
                        for (int d = 0; d < nd; ++d) {
                            const size_t p1 = idx(i, j, k, d);
                            const size_t p2 = idx(i, j, k + period, d);
                            const double s = data[p1] + data[p2];
                            data[p1] = s;
                            data[p2] = s;
                        }
                    }
                }
            }
        }
    }

    DomainDecomp decomp_;
    std::array<bool, 3> periodic_{false, false, false};
    int ghost_ = 1;
    int halo_ = kDefaultHalo;
    Vector3I pad_lo_{0, 0, 0};
    Vector3I pad_hi_{0, 0, 0};
    bool can_halo_ = false;
    mutable std::vector<double> send_lo_;
    mutable std::vector<double> recv_lo_;
    mutable std::vector<double> send_hi_;
    mutable std::vector<double> recv_hi_;
};

}   // namespace Mpi
