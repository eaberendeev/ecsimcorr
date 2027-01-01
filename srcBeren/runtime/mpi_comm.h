#pragma once

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>

#include "core/vector3.h"
#include "runtime/profiler.h"

#ifdef BEREN_USE_MPI
#include <mpi.h>
#endif

// Homogeneous-cluster MPI layer: all <mpi.h> calls and BEREN_USE_MPI compile
// guards live in this single header. Plain structs (e.g. Particle) are
// transferred as raw bytes assuming identical ABI/endianness across ranks.
namespace Mpi {

enum class Op { Sum, Max, Min };

// Every exchange completes before the next one starts, so a tag only separates
// messages that can be in flight between the same two ranks.
enum class Tag : int { SolverHalo, HaloDown, HaloUp, Recovery, Profile };

// Output stream proxy that forwards writes to std::cout / std::cerr on rank 0
// and skips formatting on non-root ranks (and before Session attaches a target).
class MasterStream {
   public:
    constexpr MasterStream() noexcept = default;

    MasterStream(const MasterStream&) = delete;
    MasterStream& operator=(const MasterStream&) = delete;

    template <typename T>
    MasterStream& operator<<(const T& value) {
        if (target_ != nullptr) {
            (*target_) << value;
        }
        return *this;
    }

    MasterStream& operator<<(std::ostream& (*manip)(std::ostream&) ) {
        if (target_ != nullptr) {
            (*target_) << manip;
        }
        return *this;
    }

    void attach(std::ostream& target) noexcept {
        target_ = &target;
    }

    void detach() noexcept {
        target_ = nullptr;
    }

   private:
    std::ostream* target_ = nullptr;
};

inline constinit MasterStream cout_master;
inline constinit MasterStream cerr_master;

struct PeerSlice {
    int peer = 0;
    int offset = 0;
    int count = 0;
};

// Exchange with one neighbor along an axis; rank < 0 means there is none.
template <typename T>
struct NeighborSide {
    int rank = -1;
    const T* send = nullptr;
    int send_count = 0;
    T* recv = nullptr;
    int recv_count = 0;
};

template <typename T>
constexpr int64_t byte_size(int64_t count) noexcept {
    return count * static_cast<int64_t>(sizeof(T));
}

namespace detail {

template <typename T>
inline void copy_if_needed(const T* src, int count, T* dst) {
    if (count > 0 && dst != src) {
        std::copy_n(src, count, dst);
    }
}

}   // namespace detail

#ifdef BEREN_USE_MPI

namespace detail {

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
    } else if constexpr (std::is_same_v<T, int8_t>) {
        return MPI_INT8_T;
    } else if constexpr (std::is_same_v<T, uint8_t>) {
        return MPI_UINT8_T;
    } else if constexpr (std::is_same_v<T, uint32_t>) {
        return MPI_UINT32_T;
    } else {
        static_assert(sizeof(T) == 1 && !std::is_same_v<T, bool>);
        return MPI_BYTE;
    }
}

struct TransferTypeRegistry {
    static constexpr int kMaxTypes = 32;
    MPI_Datatype* slots[kMaxTypes] = {};
    int count = 0;
};

inline TransferTypeRegistry& transfer_type_registry() noexcept {
    static TransferTypeRegistry registry;
    return registry;
}

inline void free_transfer_types() noexcept {
    int finalized = 0;
    MPI_Finalized(&finalized);
    TransferTypeRegistry& registry = transfer_type_registry();
    for (int i = 0; i < registry.count; ++i) {
        MPI_Datatype* slot = registry.slots[i];
        if (finalized == 0 && *slot != MPI_DATATYPE_NULL) {
            MPI_Type_free(slot);
        }
        *slot = MPI_DATATYPE_NULL;
    }
    registry.count = 0;
}

// Struct counts and displacements stay in elements, even for transfers over 2 GiB.
// Committed datatypes are cached per T and freed in Session::~Session().
template <typename T>
inline MPI_Datatype transfer_datatype() {
    static_assert(std::is_trivially_copyable_v<T>);
    if constexpr (std::is_arithmetic_v<T>) {
        return datatype<T>();
    } else {
        static MPI_Datatype cached = MPI_DATATYPE_NULL;
        if (cached == MPI_DATATYPE_NULL) {
            MPI_Type_contiguous(sizeof(T), MPI_BYTE, &cached);
            MPI_Type_commit(&cached);
            TransferTypeRegistry& registry = transfer_type_registry();
            assert(registry.count < TransferTypeRegistry::kMaxTypes);
            registry.slots[registry.count++] = &cached;
        }
        return cached;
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
inline int64_t alltoallv_bytes(int nprocs, const int* sendcounts, const int* recvcounts) noexcept {
    const int64_t total = std::accumulate(sendcounts, sendcounts + nprocs, int64_t{0}) +
                          std::accumulate(recvcounts, recvcounts + nprocs, int64_t{0});
    return byte_size<T>(total);
}

template <typename T>
inline int64_t peer_slice_bytes(const std::vector<PeerSlice>& recv_peers,
                                const std::vector<PeerSlice>& send_peers) noexcept {
    int64_t total = 0;
    for (const PeerSlice& p : recv_peers) {
        total += p.count;
    }
    for (const PeerSlice& p : send_peers) {
        total += p.count;
    }
    return byte_size<T>(total);
}

}   // namespace detail

inline bool initialized() noexcept {
    int flag = 0;
    MPI_Initialized(&flag);
    return flag != 0;
}

inline int num_procs() noexcept {
    assert(initialized());
    int value = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &value);
    return value;
}

inline int proc_rank() noexcept {
    assert(initialized());
    int value = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &value);
    return value;
}

inline double wtime() noexcept {
    assert(initialized());
    return MPI_Wtime();
}

inline bool wtime_is_global() noexcept {
    assert(initialized());
    void* val = nullptr;
    int flag = 0;
    MPI_Comm_get_attr(MPI_COMM_WORLD, MPI_WTIME_IS_GLOBAL, &val, &flag);
    return flag != 0 && val != nullptr && (*static_cast<int*>(val) != 0);
}

class Session {
   public:
    Session(int* argc, char*** argv) {
        if (!initialized()) {
            int provided = 0;
            MPI_Init_thread(argc, argv, MPI_THREAD_MULTIPLE, &provided);
            if (provided < MPI_THREAD_MULTIPLE) {
                std::cerr << "MPI did not provide MPI_THREAD_MULTIPLE support.\n";
                MPI_Finalize();
                std::exit(1);
            }
            owns_init_ = true;
        }
        if (proc_rank() == 0) {
            cout_master.attach(std::cout);
            cerr_master.attach(std::cerr);
        }
    }

    ~Session() {
        if (owns_init_) {
            int finalized = 0;
            MPI_Finalized(&finalized);
            if (finalized == 0) {
                detail::free_transfer_types();
                MPI_Finalize();
            }
        }
    }

    Session(const Session&) = delete;
    Session& operator=(const Session&) = delete;

   private:
    bool owns_init_ = false;
};

template <typename T>
inline void allreduce(T* values, int count, Op op) {
    static_assert(std::is_arithmetic_v<T>);
    assert(count >= 0);
    RECORD_TIMER_PARAMS(byte_size<T>(count), timer::MeasureUnit::byte);
    if (num_procs() == 1) {
        return;
    }
    MPI_Allreduce(MPI_IN_PLACE, values, count, detail::datatype<T>(), detail::mpi_op(op), MPI_COMM_WORLD);
}

// Only the writer needs the assembled samples.
inline void sum_to_root(double* data, int count) {
    assert(count >= 0);
    RECORD_TIMER_PARAMS(byte_size<double>(count), timer::MeasureUnit::byte);
    if (num_procs() == 1) {
        return;
    }
    MPI_Reduce(proc_rank() == 0 ? MPI_IN_PLACE : data, data, count, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
}

inline void barrier() {
    RECORD_TIMER;
    if (num_procs() == 1) {
        return;
    }
    MPI_Barrier(MPI_COMM_WORLD);
}

template <typename T>
inline void bcast(T& value) {
    RECORD_TIMER_PARAMS(byte_size<T>(1), timer::MeasureUnit::byte);
    if (num_procs() == 1) {
        return;
    }
    MPI_Bcast(&value, 1, detail::datatype<T>(), 0, MPI_COMM_WORLD);
}

// One element per pair of ranks.
template <typename T>
inline void alltoall(const T* sendbuf, T* recvbuf) {
    const int nprocs = num_procs();
    RECORD_TIMER_PARAMS(byte_size<T>(nprocs), timer::MeasureUnit::byte);
    if (nprocs == 1) {
        if (recvbuf != sendbuf) {
            recvbuf[0] = sendbuf[0];
        }
        return;
    }
    MPI_Alltoall(sendbuf, 1, detail::datatype<T>(), recvbuf, 1, detail::datatype<T>(), MPI_COMM_WORLD);
}

template <typename T>
inline void alltoallv(const T* sendbuf, const int* sendcounts, const int* sdispls, T* recvbuf, const int* recvcounts,
                      const int* rdispls) {
    const int nprocs = num_procs();
    RECORD_TIMER_PARAMS(detail::alltoallv_bytes<T>(nprocs, sendcounts, recvcounts), timer::MeasureUnit::byte);
    if (nprocs == 1) {
        assert(sendcounts[0] >= 0 && recvcounts[0] == sendcounts[0]);
        detail::copy_if_needed(sendbuf + sdispls[0], sendcounts[0], recvbuf + rdispls[0]);
        return;
    }
    const MPI_Datatype type = detail::transfer_datatype<T>();
    MPI_Alltoallv(sendbuf, sendcounts, sdispls, type, recvbuf, recvcounts, rdispls, type, MPI_COMM_WORLD);
}

template <typename T>
inline void allgatherv(const T* sendbuf, int sendcount, T* recvbuf, const int* recvcounts, const int* displs) {
    assert(sendcount >= 0);
    RECORD_TIMER_PARAMS(byte_size<T>(sendcount), timer::MeasureUnit::byte);
    if (num_procs() == 1) {
        assert(recvcounts[0] == sendcount);
        detail::copy_if_needed(sendbuf, sendcount, recvbuf + displs[0]);
        return;
    }
    MPI_Allgatherv(sendbuf, sendcount, detail::datatype<T>(), recvbuf, recvcounts, displs, detail::datatype<T>(),
                   MPI_COMM_WORLD);
}

// Every rank already holds its own block in `data`.
template <typename T>
inline void allgatherv_inplace(T* data, const int* counts, const int* displs) {
    RECORD_TIMER_PARAMS(byte_size<T>(counts[proc_rank()]), timer::MeasureUnit::byte);
    if (num_procs() == 1) {
        return;
    }
    MPI_Allgatherv(MPI_IN_PLACE, 0, detail::datatype<T>(), data, counts, displs, detail::datatype<T>(), MPI_COMM_WORLD);
}

inline void gather_to_root(const double* src, int count, double* dst, const int* counts, const int* displs) {
    assert(count >= 0);
    RECORD_TIMER_PARAMS(byte_size<double>(count), timer::MeasureUnit::byte);
    if (num_procs() == 1) {
        assert(counts[0] == count);
        detail::copy_if_needed(src, count, dst + displs[0]);
        return;
    }
    MPI_Gatherv(src, count, MPI_DOUBLE, dst, counts, displs, MPI_DOUBLE, 0, MPI_COMM_WORLD);
}

template <typename T>
inline void send(const T* data, int count, int dest, Tag tag) {
    assert(count >= 0);
    RECORD_TIMER_PARAMS(byte_size<T>(count), timer::MeasureUnit::byte);
    MPI_Send(data, count, detail::transfer_datatype<T>(), dest, static_cast<int>(tag), MPI_COMM_WORLD);
}

template <typename T>
inline void recv(T* data, int count, int src, Tag tag) {
    assert(count >= 0);
    RECORD_TIMER_PARAMS(byte_size<T>(count), timer::MeasureUnit::byte);
    MPI_Recv(data, count, detail::transfer_datatype<T>(), src, static_cast<int>(tag), MPI_COMM_WORLD,
             MPI_STATUS_IGNORE);
}

template <typename T>
inline void exchange_peers(T* dst_buf, const T* src_buf, const std::vector<PeerSlice>& recv_peers,
                           const std::vector<PeerSlice>& send_peers, Tag tag) {
    RECORD_TIMER_PARAMS(detail::peer_slice_bytes<T>(recv_peers, send_peers), timer::MeasureUnit::byte);
    const int total = static_cast<int>(recv_peers.size() + send_peers.size());
    if (total == 0) {
        return;
    }
    const int itag = static_cast<int>(tag);
    // 3D subdomains have at most 26 neighbors (52 bidirectional requests);
    // keep the common case off the heap in hot SpMV calls.
    constexpr int kStackRequests = 64;
    MPI_Request stack_requests[kStackRequests];
    std::unique_ptr<MPI_Request[]> heap_requests;
    MPI_Request* requests = stack_requests;
    if (total > kStackRequests) {
        heap_requests = std::make_unique<MPI_Request[]>(static_cast<std::size_t>(total));
        requests = heap_requests.get();
    }
    int n = 0;
    for (const PeerSlice& p : recv_peers) {
        MPI_Irecv(dst_buf + p.offset, p.count, detail::datatype<T>(), p.peer, itag, MPI_COMM_WORLD, &requests[n++]);
    }
    for (const PeerSlice& p : send_peers) {
        MPI_Isend(src_buf + p.offset, p.count, detail::datatype<T>(), p.peer, itag, MPI_COMM_WORLD, &requests[n++]);
    }
    MPI_Waitall(n, requests, MPI_STATUSES_IGNORE);
}

// Both sides may be the same rank, so messages carry their direction along the axis.
template <typename T>
inline void exchange_neighbors(const NeighborSide<T>& lo, const NeighborSide<T>& hi) {
    RECORD_TIMER_PARAMS(byte_size<T>(int64_t{lo.send_count} + lo.recv_count + hi.send_count + hi.recv_count),
                        timer::MeasureUnit::byte);
    MPI_Request requests[4];
    int n = 0;
    const auto post = [&](const NeighborSide<T>& side, Tag send_tag, Tag recv_tag) {
        if (side.rank >= 0) {
            MPI_Irecv(side.recv, side.recv_count, detail::datatype<T>(), side.rank, static_cast<int>(recv_tag),
                      MPI_COMM_WORLD, &requests[n++]);
            MPI_Isend(side.send, side.send_count, detail::datatype<T>(), side.rank, static_cast<int>(send_tag),
                      MPI_COMM_WORLD, &requests[n++]);
        }
    };
    post(lo, Tag::HaloDown, Tag::HaloUp);
    post(hi, Tag::HaloUp, Tag::HaloDown);
    MPI_Waitall(n, requests, MPI_STATUSES_IGNORE);
}

#else   // !BEREN_USE_MPI: one process already holds every result.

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

class Session {
   public:
    Session(int*, char***) {
        cout_master.attach(std::cout);
        cerr_master.attach(std::cerr);
    }

    Session(const Session&) = delete;
    Session& operator=(const Session&) = delete;
};

template <typename T>
inline void allreduce(T*, int, Op) noexcept {
}

inline void sum_to_root(double*, int) noexcept {
}

inline void barrier() noexcept {
}

template <typename T>
inline void bcast(T&) noexcept {
}

template <typename T>
inline void alltoall(const T* sendbuf, T* recvbuf) noexcept {
    if (recvbuf != sendbuf) {
        recvbuf[0] = sendbuf[0];
    }
}

template <typename T>
inline void alltoallv(const T* sendbuf, const int* sendcounts, const int* sdispls, T* recvbuf,
                      [[maybe_unused]] const int* recvcounts, const int* rdispls) {
    assert(sendcounts[0] >= 0 && recvcounts[0] == sendcounts[0]);
    detail::copy_if_needed(sendbuf + sdispls[0], sendcounts[0], recvbuf + rdispls[0]);
}

template <typename T>
inline void allgatherv(const T* sendbuf, int sendcount, T* recvbuf, [[maybe_unused]] const int* recvcounts,
                       const int* displs) {
    assert(sendcount >= 0 && recvcounts[0] == sendcount);
    detail::copy_if_needed(sendbuf, sendcount, recvbuf + displs[0]);
}

template <typename T>
inline void allgatherv_inplace(T*, const int*, const int*) noexcept {
}

inline void gather_to_root(const double* src, int count, double* dst, [[maybe_unused]] const int* counts,
                           const int* displs) {
    assert(count >= 0 && counts[0] == count);
    detail::copy_if_needed(src, count, dst + displs[0]);
}

// Point-to-point calls have no peer here.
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
inline void exchange_neighbors(const NeighborSide<T>&, const NeighborSide<T>&) noexcept {
}

#endif   // BEREN_USE_MPI

inline bool is_root() noexcept {
    return proc_rank() == 0;
}

template <typename T>
inline void allreduce(T& value, Op op) {
    allreduce(&value, 1, op);
}

// Shared Cartesian partition of field nodes and particle cells.
struct DomainDecomp {
    DomainDecomp() = default;
    explicit DomainDecomp(const Vector3I& size);

    std::pair<Vector3I, Vector3I> box_of(int r) const noexcept {
        const Vector3I c = coords_of(r);
        Vector3I lo;
        Vector3I hi;
        for (int a = 0; a < 3; ++a) {
            const int64_t n = global_size[a];
            lo[a] = static_cast<int>(n * c[a] / procs[a]);
            hi[a] = static_cast<int>(n * (c[a] + 1) / procs[a]);
        }
        return {lo, hi};
    }

    Vector3I local_extent() const noexcept {
        return local_end - local_begin;
    }

    bool contains(int i, int j, int k) const noexcept {
        return i >= local_begin.x() && i < local_end.x() && j >= local_begin.y() && j < local_end.y() &&
               k >= local_begin.z() && k < local_end.z();
    }

    // Largest o with floor(n * o / p) <= coord, the inverse of box_of().
    static int axis_owner(int coord, int n, int p) noexcept {
        assert(coord >= 0 && coord < n);
        return static_cast<int>(((static_cast<int64_t>(coord) + 1) * p - 1) / n);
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

    Vector3I global_size{0, 0, 0};
    Vector3I procs{1, 1, 1};
    Vector3I local_begin{0, 0, 0};
    Vector3I local_end{0, 0, 0};
};

}   // namespace Mpi
