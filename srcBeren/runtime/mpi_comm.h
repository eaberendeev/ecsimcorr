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
#include <string>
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

// Each axis-indexed tag occupies [base, base + 2]; verify ranges never overlap.
static_assert(static_cast<int>(Tag::HaloPeriodicLo) + 3 <= static_cast<int>(Tag::HaloPeriodicHi));
static_assert(static_cast<int>(Tag::HaloPeriodicHi) + 3 <= static_cast<int>(Tag::HaloInternalLo));
static_assert(static_cast<int>(Tag::HaloInternalLo) + 3 <= static_cast<int>(Tag::HaloInternalHi));
static_assert(static_cast<int>(Tag::HaloInternalHi) + 3 <= static_cast<int>(Tag::CurrentInternalLo));
static_assert(static_cast<int>(Tag::CurrentInternalLo) + 3 <= static_cast<int>(Tag::CurrentInternalHi));
static_assert(static_cast<int>(Tag::CurrentInternalHi) + 3 <= static_cast<int>(Tag::CurrentPeriodicLo));
static_assert(static_cast<int>(Tag::CurrentPeriodicLo) + 3 <= static_cast<int>(Tag::CurrentPeriodicHi));
static_assert(static_cast<int>(Tag::CurrentPeriodicHi) + 3 <= static_cast<int>(Tag::CurrentCopyLo));
static_assert(static_cast<int>(Tag::CurrentCopyLo) + 3 <= static_cast<int>(Tag::CurrentCopyHi));
static_assert(static_cast<int>(Tag::CurrentCopyHi) + 3 <= static_cast<int>(Tag::RecoveryChunkSize));

struct PeerSlice {
    int peer = 0;
    int offset = 0;
    int count = 0;
};

template <typename T>
struct NeighborSide {
    bool active = false;
    int rank = -1;
    const T* send = nullptr;
    T* recv = nullptr;
    Tag send_tag = Tag::HaloInternalLo;
    Tag recv_tag = Tag::HaloInternalHi;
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

    // Terminate all MPI ranks on an unrecoverable rank-local error so peers
    // waiting in a collective cannot hang until batch-job timeout.
    void abort(int code) noexcept {
        int flag = 0;
        MPI_Initialized(&flag);
        if (flag != 0) {
            int nprocs = 1;
            MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
            if (nprocs > 1) {
                MPI_Abort(MPI_COMM_WORLD, code);
            }
        }
    }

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
        std::vector<int> sb(nprocs), sd(nprocs), rb(nprocs), rd(nprocs);
        for (int r = 0; r < nprocs; ++r) {
            sb[r] = detail::checked_mpi_count<T>(sendcounts[r]);
            sd[r] = detail::checked_mpi_count<T>(sdispls[r]);
            rb[r] = detail::checked_mpi_count<T>(recvcounts[r]);
            rd[r] = detail::checked_mpi_count<T>(rdispls[r]);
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
inline void exchange_two_neighbors(const NeighborSide<T>& lo, const NeighborSide<T>& hi, int slab_n) {
    static_assert(detail::is_builtin_datatype<T>());
    MPI_Request reqs[4];
    int nreq = 0;
    if (lo.active) {
        MPI_Irecv(lo.recv, slab_n, detail::datatype<T>(), lo.rank, static_cast<int>(lo.recv_tag), MPI_COMM_WORLD,
                  &reqs[nreq++]);
        MPI_Isend(lo.send, slab_n, detail::datatype<T>(), lo.rank, static_cast<int>(lo.send_tag), MPI_COMM_WORLD,
                  &reqs[nreq++]);
    }
    if (hi.active) {
        MPI_Irecv(hi.recv, slab_n, detail::datatype<T>(), hi.rank, static_cast<int>(hi.recv_tag), MPI_COMM_WORLD,
                  &reqs[nreq++]);
        MPI_Isend(hi.send, slab_n, detail::datatype<T>(), hi.rank, static_cast<int>(hi.send_tag), MPI_COMM_WORLD,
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

    void abort(int) noexcept {
    }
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
inline void exchange_two_neighbors(const NeighborSide<T>&, const NeighborSide<T>&, int) noexcept {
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

// Run an I/O action on rank 0, broadcast its success status, and throw on all
// ranks if it failed so peers never hang waiting in subsequent collectives.
template <typename Fn>
inline void root_io(Fn&& action, const std::string& fallback_error) {
    int ok = 1;
    std::string root_error;
    if (is_root()) {
        try {
            action();
        } catch (const std::exception& e) {
            ok = 0;
            root_error = e.what();
        } catch (...) {
            ok = 0;
        }
    }
    bcast(ok, 0);
    if (ok == 0) {
        throw std::runtime_error(root_error.empty() ? fallback_error : root_error);
    }
}

// Sparse block-masked sum allreduce for fields that are zero in most of
// the domain (e.g. symplectic currents or tiny-grid fallback).
void allreduce_sparse_sum(double* values, int count);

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

    void init(const Vector3I& size);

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

    void init(const Vector3I& size, const std::array<bool, 3>& periodic, int ghost_cells, int halo = kDefaultHalo);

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
    void exchange_halo(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd = 3);

    // Sum deposited halo currents from neighbors into [lo, hi) and fold periodic
    // ghost & wrap bands so every owned node holds exact global current.
    void exchange_add_current(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd = 3);

    // Gather every rank's owned box [lo, hi) from `src` (local or global layout)
    // into a globally complete buffer `dst` (global layout origin={0,0,0}, size=global_size).
    void gather_to_global(const double* src, const Vector3I& src_origin, const Vector3I& src_alloc, double* dst,
                          int nd = 3) const;

    void gather_all_global(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd = 3) const;

   private:
    enum class SlabOp { Pack, PackAndZero, Unpack, UnpackAdd };

    // Extra 1-cell wrap margin on split periodic axes when ghost_ == 1 so the
    // 4-node Esirkepov envelope at a periodic seam never writes past local storage.
    int periodic_wrap_extra() const noexcept {
        return (ghost_ < 2) ? 1 : 0;
    }

    // Non-initializing 64-byte-aligned reusable scratch buffer for halo slabs.
    class SlabBuffer {
       public:
        SlabBuffer() = default;
        ~SlabBuffer();
        SlabBuffer(const SlabBuffer&) = delete;
        SlabBuffer& operator=(const SlabBuffer&) = delete;
        SlabBuffer(SlabBuffer&& o) noexcept;
        SlabBuffer& operator=(SlabBuffer&& o) noexcept;

        void ensure(size_t n);

        double* data() noexcept {
            return ptr_;
        }

       private:
        double* ptr_ = nullptr;
        size_t cap_ = 0;
    };

    template <SlabOp PackOp, SlabOp UnpackOp>
    void exchange_internal_axis(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                                const Vector3I& t_lo, const Vector3I& t_hi, int axis, const Vector3I& coords,
                                int send_lo_a0, int recv_lo_a0, int send_hi_a0, int recv_hi_a0, Tag tag_lo, Tag tag_hi);

    template <SlabOp PackOp, SlabOp UnpackOp>
    void exchange_periodic_ends(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                                const Vector3I& t_lo, const Vector3I& t_hi, int axis, const Vector3I& coords,
                                int lo_send_a0, int lo_send_w, int lo_recv_a0, int lo_recv_w, int hi_send_a0,
                                int hi_recv_a0, Tag tag_lo, Tag tag_hi);

    void copy_periodic_faces(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                             const Vector3I& t_lo, const Vector3I& t_hi, int axis, const Vector3I& coords, Tag tag_lo,
                             Tag tag_hi);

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
