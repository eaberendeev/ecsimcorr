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

    Vector3I coords_of(int r) const noexcept {
        const int iz = r / (px * py);
        const int rem = r % (px * py);
        return {rem % px, rem / px, iz};
    }

    int rank_of(int cx, int cy, int cz) const noexcept {
        return (cz * py + cy) * px + cx;
    }
};

// 3D Cartesian face-halo exchanger for Field3d buffers aligned with DomainDecomp.
// Replaces global field Allgather/Allreduce with O(surface) 3-sweep neighbor p2p
// exchanges (halo width H=3 covers Linear, Quadratic Esirkepov, curl, and M).
// Automatically falls back to global exchange on tiny grids narrower than H.
class FieldHalo {
   public:
    static constexpr int kDefaultHalo = 3;

    FieldHalo() = default;

    void init(const Vector3I& size, const std::array<bool, 3>& periodic, int ghost_cells, int halo = kDefaultHalo) {
        decomp_.init(size);
        periodic_ = periodic;
        ghost_ = ghost_cells;
        halo_ = halo;
        p_ = {decomp_.px, decomp_.py, decomp_.pz};
        coords_ = decomp_.coords_of(decomp_.rank);
        lo_ = decomp_.local_begin;
        hi_ = decomp_.local_end;
        for (int a = 0; a < 3; ++a) {
            pad_lo_[a] = std::max(0, lo_[a] - halo_);
            pad_hi_[a] = std::min(size[a], hi_[a] + halo_);
        }
        const int overlap = 2 * ghost_ + 1;
        can_halo_ = true;
        for (int a = 0; a < 3; ++a) {
            if (p_[a] > 1) {
                const int min_width = size[a] / p_[a];
                if (min_width < halo_) {
                    can_halo_ = false;
                }
                if (periodic_[a] && (size[a] - overlap < overlap || min_width < overlap)) {
                    can_halo_ = false;
                }
            }
        }
    }

    const DomainDecomp& decomp() const noexcept {
        return decomp_;
    }
    Vector3I lo() const noexcept {
        return lo_;
    }
    Vector3I hi() const noexcept {
        return hi_;
    }
    Vector3I pad_lo() const noexcept {
        return pad_lo_;
    }
    Vector3I pad_hi() const noexcept {
        return pad_hi_;
    }
    bool can_halo() const noexcept {
        return can_halo_;
    }

    // Synchronize the H-cell halo around [lo, hi) and periodic ghost bands.
    void exchange_halo(double* data, int nd = 3) const {
        if (decomp_.nprocs <= 1) {
            return;
        }
        if (!can_halo_) {
            gather_all(data, nd);
            return;
        }
        const Vector3I size = decomp_.global_size;
        for (int a = 0; a < 3; ++a) {
            if (p_[a] <= 1) {
                continue;
            }
            Vector3I t_lo = lo_;
            Vector3I t_hi = hi_;
            for (int prev = 0; prev < a; ++prev) {
                t_lo[prev] = pad_lo_[prev];
                t_hi[prev] = pad_hi_[prev];
            }

            // 1) Synchronize periodic ghost bands across opposite ends of axis `a`.
            if (periodic_[a]) {
                const int period = size[a] - 2 * ghost_ - 1;
                if (coords_[a] == 0) {
                    Vector3I peer = coords_;
                    peer[a] = p_[a] - 1;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    const size_t send_n = slab_size(t_lo, t_hi, a, ghost_ + 1, nd);
                    const size_t recv_n = slab_size(t_lo, t_hi, a, ghost_, nd);
                    send_lo_.resize(send_n);
                    recv_lo_.resize(recv_n);
                    pack_slab(data, size, nd, t_lo, t_hi, a, ghost_, 2 * ghost_ + 1, send_lo_.data());
                    MPI_Request reqs[2];
                    MPI_Irecv(recv_lo_.data(), static_cast<int>(recv_n), MPI_DOUBLE, peer_rank, 410 + a,
                              MPI_COMM_WORLD, &reqs[0]);
                    MPI_Isend(send_lo_.data(), static_cast<int>(send_n), MPI_DOUBLE, peer_rank, 420 + a,
                              MPI_COMM_WORLD, &reqs[1]);
                    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
                    unpack_slab(data, size, nd, t_lo, t_hi, a, 0, ghost_, recv_lo_.data());
                } else if (coords_[a] == p_[a] - 1) {
                    Vector3I peer = coords_;
                    peer[a] = 0;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    const size_t send_n = slab_size(t_lo, t_hi, a, ghost_, nd);
                    const size_t recv_n = slab_size(t_lo, t_hi, a, ghost_ + 1, nd);
                    send_hi_.resize(send_n);
                    recv_hi_.resize(recv_n);
                    pack_slab(data, size, nd, t_lo, t_hi, a, period, period + ghost_, send_hi_.data());
                    MPI_Request reqs[2];
                    MPI_Irecv(recv_hi_.data(), static_cast<int>(recv_n), MPI_DOUBLE, peer_rank, 420 + a,
                              MPI_COMM_WORLD, &reqs[0]);
                    MPI_Isend(send_hi_.data(), static_cast<int>(send_n), MPI_DOUBLE, peer_rank, 410 + a,
                              MPI_COMM_WORLD, &reqs[1]);
                    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
                    unpack_slab(data, size, nd, t_lo, t_hi, a, period + ghost_, size[a], recv_hi_.data());
                }
            }

            // 2) Exchange internal H-cell halos with adjacent ranks along axis `a`.
            const bool has_prev = coords_[a] > 0;
            const bool has_next = coords_[a] + 1 < p_[a];
            const size_t slab_n = slab_size(t_lo, t_hi, a, halo_, nd);
            MPI_Request reqs[4];
            int nreq = 0;
            if (has_prev) {
                Vector3I peer = coords_;
                peer[a] = coords_[a] - 1;
                const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                send_lo_.resize(slab_n);
                recv_lo_.resize(slab_n);
                pack_slab(data, size, nd, t_lo, t_hi, a, lo_[a], lo_[a] + halo_, send_lo_.data());
                MPI_Irecv(recv_lo_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 430 + a, MPI_COMM_WORLD,
                          &reqs[nreq++]);
                MPI_Isend(send_lo_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 440 + a, MPI_COMM_WORLD,
                          &reqs[nreq++]);
            }
            if (has_next) {
                Vector3I peer = coords_;
                peer[a] = coords_[a] + 1;
                const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                send_hi_.resize(slab_n);
                recv_hi_.resize(slab_n);
                pack_slab(data, size, nd, t_lo, t_hi, a, hi_[a] - halo_, hi_[a], send_hi_.data());
                MPI_Irecv(recv_hi_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 440 + a, MPI_COMM_WORLD,
                          &reqs[nreq++]);
                MPI_Isend(send_hi_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 430 + a, MPI_COMM_WORLD,
                          &reqs[nreq++]);
            }
            if (nreq > 0) {
                MPI_Waitall(nreq, reqs, MPI_STATUSES_IGNORE);
            }
            if (has_prev) {
                unpack_slab(data, size, nd, t_lo, t_hi, a, lo_[a] - halo_, lo_[a], recv_lo_.data());
            }
            if (has_next) {
                unpack_slab(data, size, nd, t_lo, t_hi, a, hi_[a], hi_[a] + halo_, recv_hi_.data());
            }
        }
    }

    // Sum deposited halo currents from neighbors into [lo, hi) and fold periodic
    // overlap bands so [lo, hi) holds exact global currents.
    void exchange_add_current(double* data, int nd = 3) const {
        const Vector3I size = decomp_.global_size;
        const int overlap = 2 * ghost_ + 1;

        if (decomp_.nprocs > 1 && !can_halo_) {
            allreduce_sparse_sum(data, size.prod() * nd);
            for (int a = 0; a < 3; ++a) {
                if (periodic_[a]) {
                    fold_local_periodic(data, size, nd, Vector3I(0, 0, 0), size, a, overlap);
                }
            }
            return;
        }

        // 1) Reverse 3-sweep (Z -> Y -> X) adds halo deposits into owners and clears sent halos.
        if (decomp_.nprocs > 1) {
            for (int a = 2; a >= 0; --a) {
                if (p_[a] <= 1) {
                    continue;
                }
                Vector3I t_lo = lo_;
                Vector3I t_hi = hi_;
                for (int prev = 0; prev < a; ++prev) {
                    t_lo[prev] = pad_lo_[prev];
                    t_hi[prev] = pad_hi_[prev];
                }
                const bool has_prev = coords_[a] > 0;
                const bool has_next = coords_[a] + 1 < p_[a];
                const size_t slab_n = slab_size(t_lo, t_hi, a, halo_, nd);
                MPI_Request reqs[4];
                int nreq = 0;
                if (has_prev) {
                    Vector3I peer = coords_;
                    peer[a] = coords_[a] - 1;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    send_lo_.resize(slab_n);
                    recv_lo_.resize(slab_n);
                    pack_and_zero_slab(data, size, nd, t_lo, t_hi, a, lo_[a] - halo_, lo_[a], send_lo_.data());
                    MPI_Irecv(recv_lo_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 450 + a,
                              MPI_COMM_WORLD, &reqs[nreq++]);
                    MPI_Isend(send_lo_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 460 + a,
                              MPI_COMM_WORLD, &reqs[nreq++]);
                }
                if (has_next) {
                    Vector3I peer = coords_;
                    peer[a] = coords_[a] + 1;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    send_hi_.resize(slab_n);
                    recv_hi_.resize(slab_n);
                    pack_and_zero_slab(data, size, nd, t_lo, t_hi, a, hi_[a], hi_[a] + halo_, send_hi_.data());
                    MPI_Irecv(recv_hi_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 460 + a,
                              MPI_COMM_WORLD, &reqs[nreq++]);
                    MPI_Isend(send_hi_.data(), static_cast<int>(slab_n), MPI_DOUBLE, peer_rank, 450 + a,
                              MPI_COMM_WORLD, &reqs[nreq++]);
                }
                if (nreq > 0) {
                    MPI_Waitall(nreq, reqs, MPI_STATUSES_IGNORE);
                }
                if (has_prev) {
                    unpack_add_slab(data, size, nd, t_lo, t_hi, a, lo_[a], lo_[a] + halo_, recv_lo_.data());
                }
                if (has_next) {
                    unpack_add_slab(data, size, nd, t_lo, t_hi, a, hi_[a] - halo_, hi_[a], recv_hi_.data());
                }
            }
        }

        // 2) Fold periodic overlap bands along each periodic axis (X -> Y -> Z).
        for (int a = 0; a < 3; ++a) {
            if (!periodic_[a]) {
                continue;
            }
            if (p_[a] == 1) {
                fold_local_periodic(data, size, nd, lo_, hi_, a, overlap);
            } else {
                const int period = size[a] - overlap;
                if (coords_[a] == 0) {
                    Vector3I peer = coords_;
                    peer[a] = p_[a] - 1;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    const size_t n = slab_size(lo_, hi_, a, overlap, nd);
                    send_lo_.resize(n);
                    recv_lo_.resize(n);
                    pack_slab(data, size, nd, lo_, hi_, a, 0, overlap, send_lo_.data());
                    MPI_Request reqs[2];
                    MPI_Irecv(recv_lo_.data(), static_cast<int>(n), MPI_DOUBLE, peer_rank, 470 + a, MPI_COMM_WORLD,
                              &reqs[0]);
                    MPI_Isend(send_lo_.data(), static_cast<int>(n), MPI_DOUBLE, peer_rank, 480 + a, MPI_COMM_WORLD,
                              &reqs[1]);
                    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
                    unpack_add_slab(data, size, nd, lo_, hi_, a, 0, overlap, recv_lo_.data());
                } else if (coords_[a] == p_[a] - 1) {
                    Vector3I peer = coords_;
                    peer[a] = 0;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    const size_t n = slab_size(lo_, hi_, a, overlap, nd);
                    send_hi_.resize(n);
                    recv_hi_.resize(n);
                    pack_slab(data, size, nd, lo_, hi_, a, period, size[a], send_hi_.data());
                    MPI_Request reqs[2];
                    MPI_Irecv(recv_hi_.data(), static_cast<int>(n), MPI_DOUBLE, peer_rank, 480 + a, MPI_COMM_WORLD,
                              &reqs[0]);
                    MPI_Isend(send_hi_.data(), static_cast<int>(n), MPI_DOUBLE, peer_rank, 470 + a, MPI_COMM_WORLD,
                              &reqs[1]);
                    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
                    unpack_add_slab(data, size, nd, lo_, hi_, a, period, size[a], recv_hi_.data());
                }
            }
        }
    }

    // Assemble a globally complete field from every rank's owned box [lo, hi).
    // Used only for infrequent global diagnostics, recovery I/O, or tiny-grid fallback.
    void gather_all(double* data, int nd = 3) const {
        if (decomp_.nprocs <= 1) {
            return;
        }
        const Vector3I size = decomp_.global_size;
        const int nprocs = decomp_.nprocs;
        std::vector<int> counts(nprocs), displs(nprocs);
        int total = 0;
        for (int r = 0; r < nprocs; ++r) {
            const auto [b, e] = decomp_.box_of(r);
            counts[r] = (e.x() - b.x()) * (e.y() - b.y()) * (e.z() - b.z()) * nd;
            displs[r] = total;
            total += counts[r];
        }
        std::vector<double> send_buf(static_cast<size_t>(counts[decomp_.rank]));
        pack_box(data, size, nd, lo_, hi_, send_buf.data());
        std::vector<double> recv_buf(static_cast<size_t>(total));
        MPI_Allgatherv(send_buf.data(), counts[decomp_.rank], MPI_DOUBLE, recv_buf.data(), counts.data(), displs.data(),
                       MPI_DOUBLE, MPI_COMM_WORLD);
        for (int r = 0; r < nprocs; ++r) {
            if (r == decomp_.rank) {
                continue;
            }
            const auto [b, e] = decomp_.box_of(r);
            unpack_box(data, size, nd, b, e, recv_buf.data() + displs[r]);
        }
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

    static void pack_box(const double* data, const Vector3I& size, int nd, const Vector3I& b, const Vector3I& e,
                         double* out) noexcept {
        const int ny = size.y(), nz = size.z();
        const int zlen = (e.z() - b.z()) * nd;
        const int dy = e.y() - b.y();
#pragma omp parallel for collapse(2) schedule(static) if ((e.x() - b.x()) * dy * zlen >= 16384)
        for (int i = b.x(); i < e.x(); ++i) {
            for (int j = b.y(); j < e.y(); ++j) {
                const double* src = data + nd * ((i * ny + j) * nz + b.z());
                double* dst = out + static_cast<size_t>((i - b.x()) * dy + (j - b.y())) * zlen;
                std::copy_n(src, zlen, dst);
            }
        }
    }

    static void unpack_box(double* data, const Vector3I& size, int nd, const Vector3I& b, const Vector3I& e,
                           const double* in) noexcept {
        const int ny = size.y(), nz = size.z();
        const int zlen = (e.z() - b.z()) * nd;
        const int dy = e.y() - b.y();
#pragma omp parallel for collapse(2) schedule(static) if ((e.x() - b.x()) * dy * zlen >= 16384)
        for (int i = b.x(); i < e.x(); ++i) {
            for (int j = b.y(); j < e.y(); ++j) {
                double* dst = data + nd * ((i * ny + j) * nz + b.z());
                const double* src = in + static_cast<size_t>((i - b.x()) * dy + (j - b.y())) * zlen;
                std::copy_n(src, zlen, dst);
            }
        }
    }

    static void pack_slab(const double* data, const Vector3I& size, int nd, const Vector3I& t_lo, const Vector3I& t_hi,
                          int axis, int a0, int a1, double* out) noexcept {
        Vector3I b, e;
        box_bounds(t_lo, t_hi, axis, a0, a1, b, e);
        pack_box(data, size, nd, b, e, out);
    }

    static void unpack_slab(double* data, const Vector3I& size, int nd, const Vector3I& t_lo, const Vector3I& t_hi,
                            int axis, int a0, int a1, const double* in) noexcept {
        Vector3I b, e;
        box_bounds(t_lo, t_hi, axis, a0, a1, b, e);
        unpack_box(data, size, nd, b, e, in);
    }

    static void pack_and_zero_slab(double* data, const Vector3I& size, int nd, const Vector3I& t_lo,
                                   const Vector3I& t_hi, int axis, int a0, int a1, double* out) noexcept {
        Vector3I b, e;
        box_bounds(t_lo, t_hi, axis, a0, a1, b, e);
        const int ny = size.y(), nz = size.z();
        const int zlen = (e.z() - b.z()) * nd;
        const int dy = e.y() - b.y();
#pragma omp parallel for collapse(2) schedule(static) if ((e.x() - b.x()) * dy * zlen >= 16384)
        for (int i = b.x(); i < e.x(); ++i) {
            for (int j = b.y(); j < e.y(); ++j) {
                double* src = data + nd * ((i * ny + j) * nz + b.z());
                double* dst = out + static_cast<size_t>((i - b.x()) * dy + (j - b.y())) * zlen;
                std::copy_n(src, zlen, dst);
                std::fill_n(src, zlen, 0.0);
            }
        }
    }

    static void unpack_add_slab(double* data, const Vector3I& size, int nd, const Vector3I& t_lo, const Vector3I& t_hi,
                                int axis, int a0, int a1, const double* in) noexcept {
        Vector3I b, e;
        box_bounds(t_lo, t_hi, axis, a0, a1, b, e);
        const int ny = size.y(), nz = size.z();
        const int zlen = (e.z() - b.z()) * nd;
        const int dy = e.y() - b.y();
#pragma omp parallel for collapse(2) schedule(static) if ((e.x() - b.x()) * dy * zlen >= 16384)
        for (int i = b.x(); i < e.x(); ++i) {
            for (int j = b.y(); j < e.y(); ++j) {
                double* __restrict__ dst = data + nd * ((i * ny + j) * nz + b.z());
                const double* __restrict__ src = in + static_cast<size_t>((i - b.x()) * dy + (j - b.y())) * zlen;
#pragma omp simd
                for (int k = 0; k < zlen; ++k) {
                    dst[k] += src[k];
                }
            }
        }
    }

    static void fold_local_periodic(double* data, const Vector3I& size, int nd, const Vector3I& lo, const Vector3I& hi,
                                    int axis, int overlap) {
        const int period = size[axis] - overlap;
        const int ny = size.y(), nz = size.z();
        const auto idx = [ny, nz, nd](int i, int j, int k, int d) noexcept {
            return d + nd * ((i * ny + j) * nz + k);
        };
        if (period < overlap) {
            const int ghost = (overlap - 1) / 2;
            const int a1 = (axis + 1) % 3, a2 = (axis + 2) % 3;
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
                            if (mod < 0) mod += period;
                            sums[mod] += data[idx(node.x(), node.y(), node.z(), d)];
                        }
                        for (int k = 0; k < size[axis]; ++k) {
                            node[axis] = k;
                            int mod = (k - ghost) % period;
                            if (mod < 0) mod += period;
                            data[idx(node.x(), node.y(), node.z(), d)] = sums[mod];
                        }
                    }
                }
            }
            return;
        }
        if (axis == 0) {
#pragma omp parallel for collapse(2) schedule(static) if (overlap * (hi.y() - lo.y()) * (hi.z() - lo.z()) >= 4096)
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
#pragma omp parallel for collapse(2) schedule(static) if ((hi.x() - lo.x()) * overlap * (hi.z() - lo.z()) >= 4096)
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
#pragma omp parallel for collapse(2) schedule(static) if ((hi.x() - lo.x()) * (hi.y() - lo.y()) * overlap >= 4096)
            for (int i = lo.x(); i < hi.x(); ++i) {
                for (int j = lo.y(); j < hi.y(); ++j) {
                    for (int k = 0; k < overlap; ++k) {
                        for (int d = 0; d < nd; ++d) {
                            const int p1 = idx(i, j, k, d);
                            const int p2 = idx(i, j, k + period, d);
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
    int ghost_ = 2;
    int halo_ = kDefaultHalo;
    Vector3I p_{1, 1, 1};
    Vector3I coords_{0, 0, 0};
    Vector3I lo_{0, 0, 0};
    Vector3I hi_{0, 0, 0};
    Vector3I pad_lo_{0, 0, 0};
    Vector3I pad_hi_{0, 0, 0};
    bool can_halo_ = false;
    mutable std::vector<double> send_lo_;
    mutable std::vector<double> recv_lo_;
    mutable std::vector<double> send_hi_;
    mutable std::vector<double> recv_hi_;
};

}   // namespace Mpi
