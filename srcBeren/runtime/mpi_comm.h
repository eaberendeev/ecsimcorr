#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "core/vector3.h"

#ifdef BEREN_USE_MPI
#include <mpi.h>
#endif

// Homogeneous-cluster MPI layer: all <mpi.h> calls and BEREN_USE_MPI compile
// guards live in this single header. Plain POD structs (e.g. Particle, Event)
// are transferred as raw bytes assuming identical ABI/endianness across ranks.
namespace Mpi {

enum class Op { Sum, Max, Min };

enum class Tag : int {
    MatrixGather = 101,
    SolverGather = 201,
    SolverHalo = 301,
    HaloPeriodicLo = 410,
    HaloPeriodicHi = 420,
    HaloInternalLo = 430,
    HaloInternalHi = 440,
    CurrentInternalLo = 450,
    CurrentInternalHi = 460,
    CurrentPeriodicLo = 470,
    CurrentPeriodicHi = 480,
    CurrentCopyLo = 490,
    CurrentCopyHi = 495,
    RecoveryChunkSize = 610,
    RecoveryChunkData = 611,
    ProfileHeader = 701,
    ProfileEvents = 702,
    ProfileNameOffsets = 703,
    ProfileStrings = 704,
};

constexpr Tag axis_tag(Tag base, int axis) noexcept {
    return static_cast<Tag>(static_cast<int>(base) + axis);
}

struct PeerSlice {
    int peer = 0;
    int offset = 0;
    int count = 0;
};

#ifdef BEREN_USE_MPI

namespace detail {

template <typename T>
constexpr bool is_builtin_datatype() noexcept {
    return std::is_same_v<T, double> || std::is_same_v<T, float> || std::is_same_v<T, int> ||
           std::is_same_v<T, int64_t> || std::is_same_v<T, uint64_t> || std::is_same_v<T, uint32_t> ||
           std::is_same_v<T, long> || std::is_same_v<T, char> || std::is_same_v<T, unsigned char> ||
           std::is_same_v<T, uint8_t> || std::is_same_v<T, signed char> || std::is_same_v<T, int8_t>;
}

template <typename T>
inline MPI_Datatype datatype() noexcept {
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
    } else if constexpr (std::is_same_v<T, uint32_t>) {
        return MPI_UINT32_T;
    } else if constexpr (std::is_same_v<T, long>) {
        return MPI_LONG;
    } else if constexpr (std::is_same_v<T, char>) {
        return MPI_CHAR;
    } else if constexpr (std::is_same_v<T, unsigned char> || std::is_same_v<T, uint8_t>) {
        return MPI_UNSIGNED_CHAR;
    } else if constexpr (std::is_same_v<T, signed char> || std::is_same_v<T, int8_t>) {
        return MPI_INT8_T;
    } else {
        return MPI_BYTE;
    }
}

inline MPI_Op mpi_op(Op op) noexcept {
    switch (op) {
        case Op::Sum:
            return MPI_SUM;
        case Op::Max:
            return MPI_MAX;
        case Op::Min:
            return MPI_MIN;
    }
    return MPI_SUM;
}

template <typename T>
inline int checked_mpi_count(int count) {
    if constexpr (is_builtin_datatype<T>()) {
        return count;
    } else {
        const int64_t bytes = static_cast<int64_t>(count) * static_cast<int64_t>(sizeof(T));
        if (bytes > std::numeric_limits<int>::max()) {
            throw std::runtime_error("MPI message byte count exceeds INT_MAX");
        }
        return static_cast<int>(bytes);
    }
}

}   // namespace detail

class Session {
   public:
    Session(int* argc, char*** argv) {
        int flag = 0;
        MPI_Initialized(&flag);
        if (flag == 0) {
            int provided = 0;
            MPI_Init_thread(argc, argv, MPI_THREAD_MULTIPLE, &provided);
            if (provided < MPI_THREAD_MULTIPLE) {
                std::cerr << "MPI did not provide MPI_THREAD_MULTIPLE support.\n";
                MPI_Finalize();
                std::exit(1);
            }
            owns_init_ = true;
        }
    }

    ~Session() {
        if (owns_init_) {
            int finalized = 0;
            MPI_Finalized(&finalized);
            if (finalized == 0) {
                MPI_Finalize();
            }
        }
    }

    Session(const Session&) = delete;
    Session& operator=(const Session&) = delete;

   private:
    bool owns_init_ = false;
};

inline bool initialized() noexcept {
    int flag = 0;
    MPI_Initialized(&flag);
    return flag != 0;
}

inline int num_procs() noexcept {
    if (!initialized()) {
        return 1;
    }
    int value = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &value);
    return value;
}

inline int proc_rank() noexcept {
    if (!initialized()) {
        return 0;
    }
    int value = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &value);
    return value;
}

inline void abort(int code = 1) {
    if (initialized()) {
        MPI_Abort(MPI_COMM_WORLD, code);
    }
    std::exit(code);
}

inline double wtime() noexcept {
    return initialized() ? MPI_Wtime() : 0.0;
}

inline bool wtime_is_global() noexcept {
    if (!initialized()) {
        return true;
    }
    void* val = nullptr;
    int flag = 0;
    MPI_Comm_get_attr(MPI_COMM_WORLD, MPI_WTIME_IS_GLOBAL, &val, &flag);
    return flag != 0 && val != nullptr && (*static_cast<int*>(val) != 0);
}

template <typename T>
inline void allreduce(T* values, int count, Op op) {
    static_assert(detail::is_builtin_datatype<T>());
    if (count <= 0 || num_procs() <= 1) {
        return;
    }
    MPI_Allreduce(MPI_IN_PLACE, values, count, detail::datatype<T>(), detail::mpi_op(op), MPI_COMM_WORLD);
}

inline void barrier() {
    if (num_procs() <= 1) {
        return;
    }
    MPI_Barrier(MPI_COMM_WORLD);
}

template <typename T>
inline void bcast(T* values, int count, int root = 0) {
    if (count <= 0 || num_procs() <= 1) {
        return;
    }
    MPI_Bcast(values, detail::checked_mpi_count<T>(count), detail::datatype<T>(), root, MPI_COMM_WORLD);
}

template <typename T>
inline void alltoall(const T* sendbuf, int count, T* recvbuf) {
    if (num_procs() <= 1) {
        if (count > 0 && sendbuf != recvbuf) {
            std::copy_n(sendbuf, count, recvbuf);
        }
        return;
    }
    const int n = detail::checked_mpi_count<T>(count);
    MPI_Alltoall(sendbuf, n, detail::datatype<T>(), recvbuf, n, detail::datatype<T>(), MPI_COMM_WORLD);
}

template <typename T>
inline void alltoallv(const T* sendbuf, const int* sendcounts, const int* sdispls, T* recvbuf, const int* recvcounts,
                      const int* rdispls) {
    const int nprocs = num_procs();
    if (nprocs <= 1) {
        if (sendcounts[0] > 0) {
            std::copy_n(sendbuf + sdispls[0], sendcounts[0], recvbuf + rdispls[0]);
        }
        return;
    }
    if constexpr (detail::is_builtin_datatype<T>()) {
        MPI_Alltoallv(sendbuf, sendcounts, sdispls, detail::datatype<T>(), recvbuf, recvcounts, rdispls,
                      detail::datatype<T>(), MPI_COMM_WORLD);
    } else {
        constexpr int elem_bytes = static_cast<int>(sizeof(T));
        std::vector<int> sb(nprocs), sd(nprocs), rb(nprocs), rd(nprocs);
        for (int r = 0; r < nprocs; ++r) {
            sb[r] = detail::checked_mpi_count<T>(sendcounts[r]);
            sd[r] = detail::checked_mpi_count<T>(sdispls[r]);
            rb[r] = detail::checked_mpi_count<T>(recvcounts[r]);
            rd[r] = detail::checked_mpi_count<T>(rdispls[r]);
            (void) elem_bytes;
        }
        MPI_Alltoallv(sendbuf, sb.data(), sd.data(), MPI_BYTE, recvbuf, rb.data(), rd.data(), MPI_BYTE, MPI_COMM_WORLD);
    }
}

template <typename T>
inline void allgatherv_inplace(T* data, const int* counts, const int* displs) {
    static_assert(detail::is_builtin_datatype<T>());
    if (num_procs() <= 1) {
        return;
    }
    MPI_Allgatherv(MPI_IN_PLACE, 0, detail::datatype<T>(), data, counts, displs, detail::datatype<T>(), MPI_COMM_WORLD);
}

template <typename T>
inline void allgatherv(const T* sendbuf, int sendcount, T* recvbuf, const int* recvcounts, const int* displs) {
    static_assert(detail::is_builtin_datatype<T>());
    if (num_procs() <= 1) {
        if (sendcount > 0 && sendbuf != recvbuf + displs[0]) {
            std::copy_n(sendbuf, sendcount, recvbuf + displs[0]);
        }
        return;
    }
    MPI_Allgatherv(sendbuf, sendcount, detail::datatype<T>(), recvbuf, recvcounts, displs, detail::datatype<T>(),
                   MPI_COMM_WORLD);
}

template <typename T>
inline void allgather_blocks(T* data, const std::vector<int>& counts, const std::vector<int>& displs, Tag tag) {
    static_assert(detail::is_builtin_datatype<T>());
    const int nprocs = num_procs();
    if (nprocs <= 1) {
        return;
    }
    const int rank = proc_rank();
    const int my_count = counts[rank];
    const int itag = static_cast<int>(tag);
    std::vector<MPI_Request> requests;
    requests.reserve(static_cast<size_t>(2 * (nprocs - 1)));
    for (int r = 0; r < nprocs; ++r) {
        if (r == rank || counts[r] == 0) {
            continue;
        }
        MPI_Request req;
        MPI_Irecv(data + displs[r], counts[r], detail::datatype<T>(), r, itag, MPI_COMM_WORLD, &req);
        requests.push_back(req);
    }
    for (int r = 0; r < nprocs; ++r) {
        if (r == rank || my_count == 0) {
            continue;
        }
        MPI_Request req;
        MPI_Isend(data + displs[rank], my_count, detail::datatype<T>(), r, itag, MPI_COMM_WORLD, &req);
        requests.push_back(req);
    }
    if (!requests.empty()) {
        MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
    }
}

template <typename T>
inline void send(const T* data, int count, int dest, Tag tag) {
    if (count <= 0) {
        return;
    }
    MPI_Send(data, detail::checked_mpi_count<T>(count), detail::datatype<T>(), dest, static_cast<int>(tag),
             MPI_COMM_WORLD);
}

template <typename T>
inline void recv(T* data, int count, int src, Tag tag) {
    if (count <= 0) {
        return;
    }
    MPI_Recv(data, detail::checked_mpi_count<T>(count), detail::datatype<T>(), src, static_cast<int>(tag),
             MPI_COMM_WORLD, MPI_STATUS_IGNORE);
}

template <typename T>
inline void exchange_peers(T* dst_buf, const T* src_buf, const std::vector<PeerSlice>& recv_peers,
                           const std::vector<PeerSlice>& send_peers, Tag tag) {
    static_assert(detail::is_builtin_datatype<T>());
    const size_t total = recv_peers.size() + send_peers.size();
    if (total == 0) {
        return;
    }
    const int itag = static_cast<int>(tag);
    std::vector<MPI_Request> reqs(total);
    int nreq = 0;
    for (const PeerSlice& p : recv_peers) {
        MPI_Irecv(dst_buf + p.offset, p.count, detail::datatype<T>(), p.peer, itag, MPI_COMM_WORLD, &reqs[nreq++]);
    }
    for (const PeerSlice& p : send_peers) {
        MPI_Isend(src_buf + p.offset, p.count, detail::datatype<T>(), p.peer, itag, MPI_COMM_WORLD, &reqs[nreq++]);
    }
    MPI_Waitall(nreq, reqs.data(), MPI_STATUSES_IGNORE);
}

template <typename T>
inline void exchange_pair(const T* sendbuf, int sendcount, int dest, Tag send_tag, T* recvbuf, int recvcount, int src,
                          Tag recv_tag) {
    static_assert(detail::is_builtin_datatype<T>());
    MPI_Request reqs[2];
    MPI_Irecv(recvbuf, recvcount, detail::datatype<T>(), src, static_cast<int>(recv_tag), MPI_COMM_WORLD, &reqs[0]);
    MPI_Isend(sendbuf, sendcount, detail::datatype<T>(), dest, static_cast<int>(send_tag), MPI_COMM_WORLD, &reqs[1]);
    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
}

template <typename T>
inline void exchange_two_neighbors(bool has_prev, int prev_rank, const T* send_lo, T* recv_lo, int slab_n,
                                   Tag lo_recv_tag, Tag lo_send_tag, bool has_next, int next_rank, const T* send_hi,
                                   T* recv_hi, Tag hi_recv_tag, Tag hi_send_tag) {
    static_assert(detail::is_builtin_datatype<T>());
    MPI_Request reqs[4];
    int nreq = 0;
    if (has_prev) {
        MPI_Irecv(recv_lo, slab_n, detail::datatype<T>(), prev_rank, static_cast<int>(lo_recv_tag), MPI_COMM_WORLD,
                  &reqs[nreq++]);
        MPI_Isend(send_lo, slab_n, detail::datatype<T>(), prev_rank, static_cast<int>(lo_send_tag), MPI_COMM_WORLD,
                  &reqs[nreq++]);
    }
    if (has_next) {
        MPI_Irecv(recv_hi, slab_n, detail::datatype<T>(), next_rank, static_cast<int>(hi_recv_tag), MPI_COMM_WORLD,
                  &reqs[nreq++]);
        MPI_Isend(send_hi, slab_n, detail::datatype<T>(), next_rank, static_cast<int>(hi_send_tag), MPI_COMM_WORLD,
                  &reqs[nreq++]);
    }
    if (nreq > 0) {
        MPI_Waitall(nreq, reqs, MPI_STATUSES_IGNORE);
    }
}

#else   // !BEREN_USE_MPI

class Session {
   public:
    Session(int*, char***) noexcept {
    }

    Session(const Session&) = delete;
    Session& operator=(const Session&) = delete;
};

inline bool initialized() noexcept {
    return false;
}

inline int num_procs() noexcept {
    return 1;
}

inline int proc_rank() noexcept {
    return 0;
}

inline void abort(int code = 1) {
    std::exit(code);
}

inline double wtime() noexcept {
    return 0.0;
}

inline bool wtime_is_global() noexcept {
    return true;
}

template <typename T>
inline void allreduce(T*, int, Op) noexcept {
}

inline void barrier() noexcept {
}

template <typename T>
inline void bcast(T*, int, int = 0) noexcept {
}

template <typename T>
inline void alltoall(const T* sendbuf, int count, T* recvbuf) {
    if (count > 0 && sendbuf != recvbuf) {
        std::copy_n(sendbuf, count, recvbuf);
    }
}

template <typename T>
inline void alltoallv(const T* sendbuf, const int* sendcounts, const int* sdispls, T* recvbuf, const int*,
                      const int* rdispls) {
    if (sendcounts[0] > 0) {
        std::copy_n(sendbuf + sdispls[0], sendcounts[0], recvbuf + rdispls[0]);
    }
}

template <typename T>
inline void allgatherv_inplace(T*, const int*, const int*) noexcept {
}

template <typename T>
inline void allgatherv(const T* sendbuf, int sendcount, T* recvbuf, const int*, const int* displs) {
    if (sendcount > 0 && sendbuf != recvbuf + displs[0]) {
        std::copy_n(sendbuf, sendcount, recvbuf + displs[0]);
    }
}

template <typename T>
inline void allgather_blocks(T*, const std::vector<int>&, const std::vector<int>&, Tag) noexcept {
}

template <typename T>
inline void send(const T*, int, int, Tag) noexcept {
}

template <typename T>
inline void recv(T*, int, int, Tag) noexcept {
}

template <typename T>
inline void exchange_peers(T*, const T*, const std::vector<PeerSlice>&, const std::vector<PeerSlice>&, Tag) noexcept {
}

template <typename T>
inline void exchange_pair(const T*, int, int, Tag, T*, int, int, Tag) noexcept {
}

template <typename T>
inline void exchange_two_neighbors(bool, int, const T*, T*, int, Tag, Tag, bool, int, const T*, T*, Tag, Tag) noexcept {
}

#endif   // BEREN_USE_MPI

// Convenience overloads built strictly on the primitives above (no #ifdefs).
inline bool is_root() noexcept {
    return proc_rank() == 0;
}

template <typename T>
inline void allreduce(T& value, Op op) {
    allreduce(&value, 1, op);
}

template <typename T>
inline void bcast(T& value, int root = 0) {
    bcast(&value, 1, root);
}

// Sparse block-masked sum allreduce for fields that are zero in most of
// the domain (e.g. symplectic currents or tiny-grid fallback).
inline void allreduce_sparse_sum(double* values, int count) {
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
    allreduce(active.data(), blocks, Op::Max);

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
        allreduce(values, count, Op::Sum);
        return;
    }
    std::vector<double> packed(static_cast<size_t>(total));
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        if (active[b] != 0) {
            std::copy_n(values + b * width, std::min(width, count - b * width), packed.data() + offsets[b]);
        }
    }
    allreduce(packed.data(), total, Op::Sum);
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        if (active[b] != 0) {
            std::copy_n(packed.data() + offsets[b], std::min(width, count - b * width), values + b * width);
        }
    }
}

// Single source of truth for 3D Cartesian rank decomposition shared by
// particle containers (CellArray), local fields, and EcsimFieldSystem.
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
    void exchange_halo(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd = 3) {
        if (num_procs() <= 1) {
            for (int a = 0; a < 3; ++a) {
                if (periodic_[a]) {
                    copy_local_periodic(data, origin, alloc_size, decomp_.global_size, nd, Vector3I(0, 0, 0),
                                        decomp_.global_size, a, ghost_);
                }
            }
            return;
        }
        if (!can_halo_) {
            assert(origin == Vector3I(0, 0, 0) && alloc_size == decomp_.global_size);
            gather_all_global(data, origin, alloc_size, nd);
            for (int a = 0; a < 3; ++a) {
                if (periodic_[a]) {
                    copy_local_periodic(data, origin, alloc_size, decomp_.global_size, nd, Vector3I(0, 0, 0),
                                        decomp_.global_size, a, ghost_);
                }
            }
            return;
        }

        const Vector3I size = decomp_.global_size;
        const Vector3I procs = decomp_.procs;
        const Vector3I coords = decomp_.coords_of(proc_rank());
        const Vector3I lo = decomp_.local_begin;
        const Vector3I hi = decomp_.local_end;
        const Vector3I s_pad_lo = storage_pad_lo();
        const Vector3I s_pad_hi = storage_pad_hi();

        for (int a = 0; a < 3; ++a) {
            Vector3I t_lo = lo;
            Vector3I t_hi = hi;
            for (int prev = 0; prev < a; ++prev) {
                t_lo[prev] = s_pad_lo[prev];
                t_hi[prev] = s_pad_hi[prev];
            }
            if (procs[a] <= 1) {
                if (periodic_[a]) {
                    copy_local_periodic(data, origin, alloc_size, size, nd, t_lo, t_hi, a, ghost_);
                }
                continue;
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
                    send_lo_.ensure(send_n);
                    recv_lo_.ensure(recv_n);
                    transfer_slab<SlabOp::Pack>(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_, 2 * ghost_ + 1,
                                                send_lo_.data());
                    exchange_pair(send_lo_.data(), static_cast<int>(send_n), peer_rank,
                                  axis_tag(Tag::HaloPeriodicHi, a), recv_lo_.data(), static_cast<int>(recv_n),
                                  peer_rank, axis_tag(Tag::HaloPeriodicLo, a));
                    transfer_slab<SlabOp::Unpack>(data, origin, alloc_size, nd, t_lo, t_hi, a, 0, ghost_,
                                                  recv_lo_.data());
                } else if (coords[a] == procs[a] - 1) {
                    Vector3I peer = coords;
                    peer[a] = 0;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    const size_t send_n = slab_size(t_lo, t_hi, a, ghost_, nd);
                    const size_t recv_n = slab_size(t_lo, t_hi, a, ghost_ + 1, nd);
                    send_hi_.ensure(send_n);
                    recv_hi_.ensure(recv_n);
                    transfer_slab<SlabOp::Pack>(data, origin, alloc_size, nd, t_lo, t_hi, a, period, period + ghost_,
                                                send_hi_.data());
                    exchange_pair(send_hi_.data(), static_cast<int>(send_n), peer_rank,
                                  axis_tag(Tag::HaloPeriodicLo, a), recv_hi_.data(), static_cast<int>(recv_n),
                                  peer_rank, axis_tag(Tag::HaloPeriodicHi, a));
                    transfer_slab<SlabOp::Unpack>(data, origin, alloc_size, nd, t_lo, t_hi, a, period + ghost_, size[a],
                                                  recv_hi_.data());
                }
            }

            // 2) Exchange internal H-cell halos with adjacent ranks along axis `a`.
            const bool has_prev = coords[a] > 0;
            const bool has_next = coords[a] + 1 < procs[a];
            const size_t slab_n = slab_size(t_lo, t_hi, a, halo_, nd);
            int prev_rank = -1;
            int next_rank = -1;
            if (has_prev) {
                Vector3I peer = coords;
                peer[a] = coords[a] - 1;
                prev_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                send_lo_.ensure(slab_n);
                recv_lo_.ensure(slab_n);
                transfer_slab<SlabOp::Pack>(data, origin, alloc_size, nd, t_lo, t_hi, a, lo[a], lo[a] + halo_,
                                            send_lo_.data());
            }
            if (has_next) {
                Vector3I peer = coords;
                peer[a] = coords[a] + 1;
                next_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                send_hi_.ensure(slab_n);
                recv_hi_.ensure(slab_n);
                transfer_slab<SlabOp::Pack>(data, origin, alloc_size, nd, t_lo, t_hi, a, hi[a] - halo_, hi[a],
                                            send_hi_.data());
            }
            exchange_two_neighbors(has_prev, prev_rank, send_lo_.data(), recv_lo_.data(), static_cast<int>(slab_n),
                                   axis_tag(Tag::HaloInternalLo, a), axis_tag(Tag::HaloInternalHi, a), has_next,
                                   next_rank, send_hi_.data(), recv_hi_.data(), axis_tag(Tag::HaloInternalHi, a),
                                   axis_tag(Tag::HaloInternalLo, a));
            if (has_prev) {
                transfer_slab<SlabOp::Unpack>(data, origin, alloc_size, nd, t_lo, t_hi, a, lo[a] - halo_, lo[a],
                                              recv_lo_.data());
            }
            if (has_next) {
                transfer_slab<SlabOp::Unpack>(data, origin, alloc_size, nd, t_lo, t_hi, a, hi[a], hi[a] + halo_,
                                              recv_hi_.data());
            }
        }
    }

    // Sum deposited halo currents from neighbors into [lo, hi) and fold periodic
    // ghost & wrap bands so every owned node holds exact global current.
    void exchange_add_current(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd = 3) {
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
        const Vector3I coords = decomp_.coords_of(proc_rank());
        const Vector3I lo = decomp_.local_begin;
        const Vector3I hi = decomp_.local_end;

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
                int prev_rank = -1;
                int next_rank = -1;
                if (has_prev) {
                    Vector3I peer = coords;
                    peer[a] = coords[a] - 1;
                    prev_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    send_lo_.ensure(slab_n);
                    recv_lo_.ensure(slab_n);
                    transfer_slab<SlabOp::PackAndZero>(data, origin, alloc_size, nd, t_lo, t_hi, a, lo[a] - halo_,
                                                       lo[a], send_lo_.data());
                }
                if (has_next) {
                    Vector3I peer = coords;
                    peer[a] = coords[a] + 1;
                    next_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    send_hi_.ensure(slab_n);
                    recv_hi_.ensure(slab_n);
                    transfer_slab<SlabOp::PackAndZero>(data, origin, alloc_size, nd, t_lo, t_hi, a, hi[a],
                                                       hi[a] + halo_, send_hi_.data());
                }
                exchange_two_neighbors(has_prev, prev_rank, send_lo_.data(), recv_lo_.data(), static_cast<int>(slab_n),
                                       axis_tag(Tag::CurrentInternalLo, a), axis_tag(Tag::CurrentInternalHi, a),
                                       has_next, next_rank, send_hi_.data(), recv_hi_.data(),
                                       axis_tag(Tag::CurrentInternalHi, a), axis_tag(Tag::CurrentInternalLo, a));
                if (has_prev) {
                    transfer_slab<SlabOp::UnpackAdd>(data, origin, alloc_size, nd, t_lo, t_hi, a, lo[a], lo[a] + halo_,
                                                     recv_lo_.data());
                }
                if (has_next) {
                    transfer_slab<SlabOp::UnpackAdd>(data, origin, alloc_size, nd, t_lo, t_hi, a, hi[a] - halo_, hi[a],
                                                     recv_hi_.data());
                }
            }
        }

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
            } else {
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
                    send_lo_.ensure(send_n);
                    recv_lo_.ensure(recv_n);
                    transfer_slab<SlabOp::PackAndZero>(data, origin, alloc_size, nd, t_lo, t_hi, a, -periodic_extra,
                                                       ghost_, send_lo_.data());
                    exchange_pair(send_lo_.data(), static_cast<int>(send_n), peer_rank,
                                  axis_tag(Tag::CurrentPeriodicHi, a), recv_lo_.data(), static_cast<int>(recv_n),
                                  peer_rank, axis_tag(Tag::CurrentPeriodicLo, a));
                    transfer_slab<SlabOp::UnpackAdd>(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_, ghost_ + w_hi,
                                                     recv_lo_.data());

                    // Copy finalized owner faces back to periodic ghost bands so J matches serial everywhere.
                    const size_t copy_send_n = slab_size(t_lo, t_hi, a, ghost_ + 1, nd);
                    const size_t copy_recv_n = slab_size(t_lo, t_hi, a, ghost_, nd);
                    send_lo_.ensure(copy_send_n);
                    recv_lo_.ensure(copy_recv_n);
                    transfer_slab<SlabOp::Pack>(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_, 2 * ghost_ + 1,
                                                send_lo_.data());
                    exchange_pair(send_lo_.data(), static_cast<int>(copy_send_n), peer_rank,
                                  axis_tag(Tag::CurrentCopyHi, a), recv_lo_.data(), static_cast<int>(copy_recv_n),
                                  peer_rank, axis_tag(Tag::CurrentCopyLo, a));
                    transfer_slab<SlabOp::Unpack>(data, origin, alloc_size, nd, t_lo, t_hi, a, 0, ghost_,
                                                  recv_lo_.data());
                } else if (coords[a] == procs[a] - 1) {
                    Vector3I peer = coords;
                    peer[a] = 0;
                    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                    const size_t send_n = slab_size(t_lo, t_hi, a, w_hi, nd);
                    const size_t recv_n = slab_size(t_lo, t_hi, a, w_lo, nd);
                    send_hi_.ensure(send_n);
                    recv_hi_.ensure(recv_n);
                    transfer_slab<SlabOp::PackAndZero>(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_ + period,
                                                       size[a] + periodic_extra, send_hi_.data());
                    exchange_pair(send_hi_.data(), static_cast<int>(send_n), peer_rank,
                                  axis_tag(Tag::CurrentPeriodicLo, a), recv_hi_.data(), static_cast<int>(recv_n),
                                  peer_rank, axis_tag(Tag::CurrentPeriodicHi, a));
                    transfer_slab<SlabOp::UnpackAdd>(data, origin, alloc_size, nd, t_lo, t_hi, a,
                                                     ghost_ + period - w_lo, ghost_ + period, recv_hi_.data());

                    const size_t copy_send_n = slab_size(t_lo, t_hi, a, ghost_, nd);
                    const size_t copy_recv_n = slab_size(t_lo, t_hi, a, ghost_ + 1, nd);
                    send_hi_.ensure(copy_send_n);
                    recv_hi_.ensure(copy_recv_n);
                    transfer_slab<SlabOp::Pack>(data, origin, alloc_size, nd, t_lo, t_hi, a, period, period + ghost_,
                                                send_hi_.data());
                    exchange_pair(send_hi_.data(), static_cast<int>(copy_send_n), peer_rank,
                                  axis_tag(Tag::CurrentCopyLo, a), recv_hi_.data(), static_cast<int>(copy_recv_n),
                                  peer_rank, axis_tag(Tag::CurrentCopyHi, a));
                    transfer_slab<SlabOp::Unpack>(data, origin, alloc_size, nd, t_lo, t_hi, a, period + ghost_, size[a],
                                                  recv_hi_.data());
                }
            }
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
        SlabBuffer send_buf;
        SlabBuffer recv_buf;
        send_buf.ensure(static_cast<size_t>(counts[rank]));
        recv_buf.ensure(static_cast<size_t>(total));
        transfer_box<SlabOp::Pack>(src, src_origin, src_alloc, nd, decomp_.local_begin, decomp_.local_end,
                                   send_buf.data());
        allgatherv(send_buf.data(), counts[rank], recv_buf.data(), counts.data(), displs.data());
        for (int r = 0; r < nprocs; ++r) {
            const std::pair<Vector3I, Vector3I> box = decomp_.box_of(r);
            transfer_box<SlabOp::Unpack>(dst, Vector3I(0, 0, 0), size, nd, box.first, box.second,
                                         recv_buf.data() + displs[r]);
        }
    }

    void gather_all_global(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd = 3) const {
        assert(origin == Vector3I(0, 0, 0) && alloc_size == decomp_.global_size &&
               "gather_all_global requires a globally allocated Field3d");
        gather_to_global(data, origin, alloc_size, data, nd);
    }

   private:
    // Non-initializing 64-byte-aligned reusable scratch buffer for halo slabs.
    class SlabBuffer {
       public:
        SlabBuffer() = default;

        ~SlabBuffer() {
            std::free(ptr_);
        }

        SlabBuffer(const SlabBuffer&) = delete;
        SlabBuffer& operator=(const SlabBuffer&) = delete;

        SlabBuffer(SlabBuffer&& o) noexcept : ptr_(o.ptr_), cap_(o.cap_) {
            o.ptr_ = nullptr;
            o.cap_ = 0;
        }

        SlabBuffer& operator=(SlabBuffer&& o) noexcept {
            if (this != &o) {
                std::free(ptr_);
                ptr_ = o.ptr_;
                cap_ = o.cap_;
                o.ptr_ = nullptr;
                o.cap_ = 0;
            }
            return *this;
        }

        void ensure(size_t n) {
            if (n <= cap_) {
                return;
            }
            std::free(ptr_);
            constexpr size_t align = 64;
            const size_t bytes = ((n * sizeof(double) + align - 1) / align) * align;
            ptr_ = static_cast<double*>(std::aligned_alloc(align, bytes));
            if (!ptr_) {
                cap_ = 0;
                throw std::bad_alloc();
            }
            cap_ = n;
        }

        double* data() noexcept {
            return ptr_;
        }

       private:
        double* ptr_ = nullptr;
        size_t cap_ = 0;
    };

    static size_t slab_size(const Vector3I& t_lo, const Vector3I& t_hi, int axis, int width, int nd) noexcept {
        Vector3I ext = t_hi - t_lo;
        ext[axis] = width;
        return static_cast<size_t>(ext.x()) * ext.y() * ext.z() * nd;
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

    template <SlabOp Op, typename DataPtr, typename BufPtr>
    static void transfer_slab(DataPtr data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                              const Vector3I& t_lo, const Vector3I& t_hi, int axis, int a0, int a1,
                              BufPtr buf) noexcept {
        Vector3I b = t_lo;
        Vector3I e = t_hi;
        b[axis] = a0;
        e[axis] = a1;
        transfer_box<Op>(data, origin, alloc_size, nd, b, e, buf);
    }

    static void copy_local_periodic(double* data, const Vector3I& origin, const Vector3I& alloc_size,
                                    const Vector3I& size, int nd, const Vector3I& lo, const Vector3I& hi, int axis,
                                    int ghost) {
        const int overlap = 2 * ghost + 1;
        const int period = size[axis] - overlap;
        if (period <= 0) {
            return;
        }
        const int a1 = (axis + 1) % 3;
        const int a2 = (axis + 2) % 3;
        for (int u = lo[a1]; u < hi[a1]; ++u) {
            for (int v = lo[a2]; v < hi[a2]; ++v) {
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
                    const size_t s_off = line_offset(origin, alloc_size, nd, src.x(), src.y(), src.z());
                    const size_t d_off = line_offset(origin, alloc_size, nd, dst.x(), dst.y(), dst.z());
                    std::copy_n(data + s_off, nd, data + d_off);
                }
                for (int k = ghost + period; k < size[axis]; ++k) {
                    const int mod = (k - ghost) % period;
                    src[axis] = ghost + mod;
                    dst[axis] = k;
                    const size_t s_off = line_offset(origin, alloc_size, nd, src.x(), src.y(), src.z());
                    const size_t d_off = line_offset(origin, alloc_size, nd, dst.x(), dst.y(), dst.z());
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
    SlabBuffer send_lo_;
    SlabBuffer recv_lo_;
    SlabBuffer send_hi_;
    SlabBuffer recv_hi_;
};

}   // namespace Mpi
