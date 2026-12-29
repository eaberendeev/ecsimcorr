#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <streambuf>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "core/vector3.h"
#include "runtime/profiler.h"

#ifdef BEREN_USE_MPI
#include <mpi.h>
#endif

// Homogeneous-cluster MPI layer: all <mpi.h> calls and BEREN_USE_MPI compile
// guards live in this single header. Plain POD structs (e.g. Particle)
// are transferred as raw bytes assuming identical ABI/endianness across ranks.
namespace Mpi {

enum class Op { Sum, Max, Min };

enum class Tag : int {
    MatrixGather = 101,
    SolverGather = 201,
    SolverHalo = 301,
    HaloPeriodicLoX = 410,
    HaloPeriodicLoY = 411,
    HaloPeriodicLoZ = 412,
    HaloPeriodicHiX = 420,
    HaloPeriodicHiY = 421,
    HaloPeriodicHiZ = 422,
    HaloInternalLoX = 430,
    HaloInternalLoY = 431,
    HaloInternalLoZ = 432,
    HaloInternalHiX = 440,
    HaloInternalHiY = 441,
    HaloInternalHiZ = 442,
    CurrentInternalLoX = 450,
    CurrentInternalLoY = 451,
    CurrentInternalLoZ = 452,
    CurrentInternalHiX = 460,
    CurrentInternalHiY = 461,
    CurrentInternalHiZ = 462,
    CurrentPeriodicLoX = 470,
    CurrentPeriodicLoY = 471,
    CurrentPeriodicLoZ = 472,
    CurrentPeriodicHiX = 480,
    CurrentPeriodicHiY = 481,
    CurrentPeriodicHiZ = 482,
    CurrentCopyLoX = 490,
    CurrentCopyLoY = 491,
    CurrentCopyLoZ = 492,
    CurrentCopyHiX = 495,
    CurrentCopyHiY = 496,
    CurrentCopyHiZ = 497,
    RecoveryChunkSize = 610,
    RecoveryChunkData = 611,
    ProfileHeader = 701,
    ProfileEvents = 702,
    ProfileNameOffsets = 703,
    ProfileStrings = 704,
};

using AxisTags = std::array<Tag, 3>;

inline constexpr AxisTags kHaloPeriodicLo = {Tag::HaloPeriodicLoX, Tag::HaloPeriodicLoY, Tag::HaloPeriodicLoZ};
inline constexpr AxisTags kHaloPeriodicHi = {Tag::HaloPeriodicHiX, Tag::HaloPeriodicHiY, Tag::HaloPeriodicHiZ};
inline constexpr AxisTags kHaloInternalLo = {Tag::HaloInternalLoX, Tag::HaloInternalLoY, Tag::HaloInternalLoZ};
inline constexpr AxisTags kHaloInternalHi = {Tag::HaloInternalHiX, Tag::HaloInternalHiY, Tag::HaloInternalHiZ};
inline constexpr AxisTags kCurrentInternalLo = {Tag::CurrentInternalLoX, Tag::CurrentInternalLoY,
                                                Tag::CurrentInternalLoZ};
inline constexpr AxisTags kCurrentInternalHi = {Tag::CurrentInternalHiX, Tag::CurrentInternalHiY,
                                                Tag::CurrentInternalHiZ};
inline constexpr AxisTags kCurrentPeriodicLo = {Tag::CurrentPeriodicLoX, Tag::CurrentPeriodicLoY,
                                                Tag::CurrentPeriodicLoZ};
inline constexpr AxisTags kCurrentPeriodicHi = {Tag::CurrentPeriodicHiX, Tag::CurrentPeriodicHiY,
                                                Tag::CurrentPeriodicHiZ};
inline constexpr AxisTags kCurrentCopyLo = {Tag::CurrentCopyLoX, Tag::CurrentCopyLoY, Tag::CurrentCopyLoZ};
inline constexpr AxisTags kCurrentCopyHi = {Tag::CurrentCopyHiX, Tag::CurrentCopyHiY, Tag::CurrentCopyHiZ};

// Output stream proxy that forwards writes to std::cout / std::cerr on rank 0
// and discards writes on non-root ranks (and before MPI Session initialization).
// Constexpr-constructible so global initialization order cannot race with Session.
class MasterStream {
   public:
    constexpr MasterStream() noexcept = default;

    constexpr explicit MasterStream(std::ostream* target) noexcept : target_(target) {
    }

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

extern MasterStream cout_master;
extern MasterStream cerr_master;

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
    Tag send_tag = Tag::HaloInternalLoX;
    Tag recv_tag = Tag::HaloInternalHiX;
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
        return MPI_UINT8_T;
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
    assert(count >= 0);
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

template <typename T>
inline void scale_to_bytes(const int* src, int* dst, int n) {
    for (int r = 0; r < n; ++r) {
        dst[r] = checked_mpi_count<T>(src[r]);
    }
}

inline int64_t sum_counts(const int* counts, int n) noexcept {
    int64_t total = 0;
    for (int r = 0; r < n; ++r) {
        assert(counts[r] >= 0);
        total += counts[r];
    }
    return total;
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
        } else {
            cout_master.detach();
            cerr_master.detach();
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

template <typename T>
inline void allreduce(T* values, int count, Op op) {
    static_assert(detail::is_builtin_datatype<T>());
    assert(count >= 0);
    if (count == 0 || num_procs() <= 1) {
        return;
    }
    timer::FlatTimer timer("Mpi::allreduce", static_cast<int64_t>(count) * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
    MPI_Allreduce(MPI_IN_PLACE, values, count, detail::datatype<T>(), detail::mpi_op(op), MPI_COMM_WORLD);
}

inline void barrier() {
    if (num_procs() <= 1) {
        return;
    }
    timer::FlatTimer timer("Mpi::barrier");
    MPI_Barrier(MPI_COMM_WORLD);
}

template <typename T>
inline void bcast(T* values, int count, int root = 0) {
    assert(count >= 0);
    if (count == 0 || num_procs() <= 1) {
        return;
    }
    timer::FlatTimer timer("Mpi::bcast", static_cast<int64_t>(count) * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
    MPI_Bcast(values, detail::checked_mpi_count<T>(count), detail::datatype<T>(), root, MPI_COMM_WORLD);
}

template <typename T>
inline void alltoall(const T* sendbuf, int count, T* recvbuf) {
    assert(count >= 0);
    const int nprocs = num_procs();
    if (nprocs <= 1) {
        if (count > 0 && sendbuf != recvbuf) {
            std::copy_n(sendbuf, count, recvbuf);
        }
        return;
    }
    timer::FlatTimer timer("Mpi::alltoall", static_cast<int64_t>(count) * nprocs * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
    const int n = detail::checked_mpi_count<T>(count);
    MPI_Alltoall(sendbuf, n, detail::datatype<T>(), recvbuf, n, detail::datatype<T>(), MPI_COMM_WORLD);
}

template <typename T>
inline void alltoallv(const T* sendbuf, const int* sendcounts, const int* sdispls, T* recvbuf, const int* recvcounts,
                      const int* rdispls) {
    const int nprocs = num_procs();
    if (nprocs <= 1) {
        assert(sendcounts[0] >= 0);
        if (sendcounts[0] > 0) {
            std::copy_n(sendbuf + sdispls[0], sendcounts[0], recvbuf + rdispls[0]);
        }
        return;
    }
    const int64_t total_elems = detail::sum_counts(sendcounts, nprocs) + detail::sum_counts(recvcounts, nprocs);
    timer::FlatTimer timer("Mpi::alltoallv", total_elems * static_cast<int64_t>(sizeof(T)), timer::MeasureUnit::byte);
    if constexpr (detail::is_builtin_datatype<T>()) {
        MPI_Alltoallv(sendbuf, sendcounts, sdispls, detail::datatype<T>(), recvbuf, recvcounts, rdispls,
                      detail::datatype<T>(), MPI_COMM_WORLD);
    } else {
        std::unique_ptr<int[]> buf = std::make_unique_for_overwrite<int[]>(static_cast<size_t>(4 * nprocs));
        int* sb = buf.get();
        int* sd = sb + nprocs;
        int* rb = sd + nprocs;
        int* rd = rb + nprocs;
        detail::scale_to_bytes<T>(sendcounts, sb, nprocs);
        detail::scale_to_bytes<T>(sdispls, sd, nprocs);
        detail::scale_to_bytes<T>(recvcounts, rb, nprocs);
        detail::scale_to_bytes<T>(rdispls, rd, nprocs);
        MPI_Alltoallv(sendbuf, sb, sd, MPI_BYTE, recvbuf, rb, rd, MPI_BYTE, MPI_COMM_WORLD);
    }
}

template <typename T>
inline void allgatherv_inplace(T* data, const int* counts, const int* displs) {
    static_assert(detail::is_builtin_datatype<T>());
    const int nprocs = num_procs();
    if (nprocs <= 1) {
        return;
    }
    timer::FlatTimer timer("Mpi::allgatherv_inplace",
                           detail::sum_counts(counts, nprocs) * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
    MPI_Allgatherv(MPI_IN_PLACE, 0, detail::datatype<T>(), data, counts, displs, detail::datatype<T>(), MPI_COMM_WORLD);
}

template <typename T>
inline void allgatherv(const T* sendbuf, int sendcount, T* recvbuf, const int* recvcounts, const int* displs) {
    static_assert(detail::is_builtin_datatype<T>());
    assert(sendcount >= 0);
    const int nprocs = num_procs();
    if (nprocs <= 1) {
        if (sendcount > 0 && sendbuf != recvbuf + displs[0]) {
            std::copy_n(sendbuf, sendcount, recvbuf + displs[0]);
        }
        return;
    }
    timer::FlatTimer timer("Mpi::allgatherv", detail::sum_counts(recvcounts, nprocs) * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
    MPI_Allgatherv(sendbuf, sendcount, detail::datatype<T>(), recvbuf, recvcounts, displs, detail::datatype<T>(),
                   MPI_COMM_WORLD);
}

template <typename T>
inline void allgather_blocks(T* data, const int* counts, const int* displs, Tag tag) {
    static_assert(detail::is_builtin_datatype<T>());
    const int nprocs = num_procs();
    if (nprocs <= 1) {
        return;
    }
    timer::FlatTimer timer("Mpi::allgather_blocks",
                           detail::sum_counts(counts, nprocs) * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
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
    assert(initialized());
    assert(count >= 0);
    if (count == 0) {
        return;
    }
    timer::FlatTimer timer("Mpi::send", static_cast<int64_t>(count) * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
    MPI_Send(data, detail::checked_mpi_count<T>(count), detail::datatype<T>(), dest, static_cast<int>(tag),
             MPI_COMM_WORLD);
}

template <typename T>
inline void recv(T* data, int count, int src, Tag tag) {
    assert(initialized());
    assert(count >= 0);
    if (count == 0) {
        return;
    }
    timer::FlatTimer timer("Mpi::recv", static_cast<int64_t>(count) * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
    MPI_Recv(data, detail::checked_mpi_count<T>(count), detail::datatype<T>(), src, static_cast<int>(tag),
             MPI_COMM_WORLD, MPI_STATUS_IGNORE);
}

template <typename T>
inline void exchange_peers(T* dst_buf, const T* src_buf, const std::vector<PeerSlice>& recv_peers,
                           const std::vector<PeerSlice>& send_peers, Tag tag) {
    static_assert(detail::is_builtin_datatype<T>());
    assert(initialized());
    const size_t total = recv_peers.size() + send_peers.size();
    if (total == 0) {
        return;
    }
    int64_t total_elems = 0;
    for (const PeerSlice& p : recv_peers) {
        assert(p.count >= 0);
        total_elems += p.count;
    }
    for (const PeerSlice& p : send_peers) {
        assert(p.count >= 0);
        total_elems += p.count;
    }
    timer::FlatTimer timer("Mpi::exchange_peers", total_elems * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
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
    assert(initialized());
    assert(sendcount >= 0 && recvcount >= 0);
    timer::FlatTimer timer("Mpi::exchange_pair",
                           static_cast<int64_t>(sendcount + recvcount) * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
    MPI_Request reqs[2];
    MPI_Irecv(recvbuf, recvcount, detail::datatype<T>(), src, static_cast<int>(recv_tag), MPI_COMM_WORLD, &reqs[0]);
    MPI_Isend(sendbuf, sendcount, detail::datatype<T>(), dest, static_cast<int>(send_tag), MPI_COMM_WORLD, &reqs[1]);
    MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
}

template <typename T>
inline void exchange_two_neighbors(const NeighborSide<T>& lo, const NeighborSide<T>& hi, int slab_n) {
    static_assert(detail::is_builtin_datatype<T>());
    assert(initialized());
    assert(slab_n >= 0);
    const int active_sides = (lo.active ? 1 : 0) + (hi.active ? 1 : 0);
    if (active_sides == 0) {
        return;
    }
    timer::FlatTimer timer("Mpi::exchange_two_neighbors",
                           static_cast<int64_t>(2 * active_sides) * slab_n * static_cast<int64_t>(sizeof(T)),
                           timer::MeasureUnit::byte);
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
    MPI_Waitall(nreq, reqs, MPI_STATUSES_IGNORE);
}

#else   // !BEREN_USE_MPI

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

class Session {
   public:
    Session(int*, char***) noexcept {
        cout_master.attach(std::cout);
        cerr_master.attach(std::cerr);
    }

    Session(const Session&) = delete;
    Session& operator=(const Session&) = delete;
};

template <typename T>
inline void allreduce(T*, int count, Op) noexcept {
    assert(count >= 0);
    (void) count;
}

inline void barrier() noexcept {
}

template <typename T>
inline void bcast(T*, int count, int = 0) noexcept {
    assert(count >= 0);
    (void) count;
}

template <typename T>
inline void alltoall(const T* sendbuf, int count, T* recvbuf) {
    assert(count >= 0);
    if (count > 0 && sendbuf != recvbuf) {
        std::copy_n(sendbuf, count, recvbuf);
    }
}

template <typename T>
inline void alltoallv(const T* sendbuf, const int* sendcounts, const int* sdispls, T* recvbuf, const int*,
                      const int* rdispls) {
    assert(sendcounts[0] >= 0);
    if (sendcounts[0] > 0) {
        std::copy_n(sendbuf + sdispls[0], sendcounts[0], recvbuf + rdispls[0]);
    }
}

template <typename T>
inline void allgatherv_inplace(T*, const int*, const int*) noexcept {
}

template <typename T>
inline void allgatherv(const T* sendbuf, int sendcount, T* recvbuf, const int*, const int* displs) {
    assert(sendcount >= 0);
    if (sendcount > 0 && sendbuf != recvbuf + displs[0]) {
        std::copy_n(sendbuf, sendcount, recvbuf + displs[0]);
    }
}

template <typename T>
inline void allgather_blocks(T*, const int*, const int*, Tag) noexcept {
}

template <typename T>
inline void send(const T*, int count, int, Tag) noexcept {
    assert(count >= 0);
    (void) count;
}

template <typename T>
inline void recv(T*, int count, int, Tag) noexcept {
    assert(count >= 0);
    (void) count;
}

template <typename T>
inline void exchange_peers(T*, const T*, const std::vector<PeerSlice>&, const std::vector<PeerSlice>&, Tag) noexcept {
}

template <typename T>
inline void exchange_pair(const T*, int sendcount, int, Tag, T*, int recvcount, int, Tag) noexcept {
    assert(sendcount >= 0 && recvcount >= 0);
    (void) sendcount;
    (void) recvcount;
}

template <typename T>
inline void exchange_two_neighbors(const NeighborSide<T>&, const NeighborSide<T>&, int slab_n) noexcept {
    assert(slab_n >= 0);
    (void) slab_n;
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

// Output collectives. Only the writer needs the assembled samples.
inline void sum_to_root(double* data, int count) {
    assert(count >= 0);
#ifdef BEREN_USE_MPI
    if (num_procs() > 1 && count > 0) {
        timer::FlatTimer timer("Mpi::sum_to_root", static_cast<int64_t>(count) * static_cast<int64_t>(sizeof(double)),
                               timer::MeasureUnit::byte);
        MPI_Reduce(is_root() ? MPI_IN_PLACE : data, data, count, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    }
#else
    (void) data;
    (void) count;
#endif
}

inline void gather_to_root(const double* src, int count, double* dst, const int* counts, const int* displs) {
    assert(count >= 0);
#ifdef BEREN_USE_MPI
    if (num_procs() > 1) {
        timer::FlatTimer timer("Mpi::gather_to_root",
                               static_cast<int64_t>(count) * static_cast<int64_t>(sizeof(double)),
                               timer::MeasureUnit::byte);
        MPI_Gatherv(src, count, MPI_DOUBLE, dst, counts, displs, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        return;
    }
#else
    (void) counts;
    (void) displs;
#endif
    if (count > 0 && src != dst) {
        std::copy_n(src, count, dst);
    }
}

// Shared Cartesian partition of field nodes and particle cells.
struct DomainDecomp {
    DomainDecomp() = default;
    explicit DomainDecomp(const Vector3I& size);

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

    Vector3I global_size{0, 0, 0};
    Vector3I procs{1, 1, 1};
    Vector3I local_begin{0, 0, 0};
    Vector3I local_end{0, 0, 0};
};

// 3D Cartesian face-halo exchanger for Field3d buffers (both local-box and global)
// aligned with DomainDecomp. Replaces global field Allgather/Allreduce with
// O(surface) 3-sweep neighbor exchanges (halo width H=3 covers Linear, Quadratic
// Esirkepov, curl, and M). Falls back to global exchange on tiny grids.
class FieldHalo {
   public:
    static constexpr int kDefaultHalo = 3;

    FieldHalo() = default;
    FieldHalo(const Vector3I& size, const std::array<bool, 3>& periodic, int ghost_cells, int halo = kDefaultHalo);
    FieldHalo(const FieldHalo&) = delete;
    FieldHalo(FieldHalo&&) noexcept = default;
    FieldHalo& operator=(const FieldHalo&) = delete;
    FieldHalo& operator=(FieldHalo&&) noexcept = default;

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
                          int nd = 3, bool root_only = false) const;

    void gather_all_global(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd = 3) const;

   private:
    enum class SlabOp { Pack, PackAndZero, Unpack, UnpackAdd };

    // Non-initializing 64-byte-aligned reusable scratch buffer for halo slabs.
    class SlabBuffer {
       public:
        SlabBuffer() = default;
        ~SlabBuffer();
        SlabBuffer(const SlabBuffer&) = delete;
        SlabBuffer(SlabBuffer&& o) noexcept;
        SlabBuffer& operator=(const SlabBuffer&) = delete;
        SlabBuffer& operator=(SlabBuffer&& o) noexcept;

        void ensure(size_t n);

        double* data() noexcept {
            return ptr_;
        }

       private:
        double* ptr_ = nullptr;
        size_t cap_ = 0;
    };

    // Extra 1-cell wrap margin on split periodic axes when ghost_ == 1 so the
    // 4-node Esirkepov envelope at a periodic seam never writes past local storage.
    int periodic_wrap_extra() const noexcept {
        return (ghost_ < 2) ? 1 : 0;
    }

    template <SlabOp PackOp, SlabOp UnpackOp>
    void exchange_internal_axis(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                                const Vector3I& t_lo, const Vector3I& t_hi, int axis, const Vector3I& coords,
                                int send_lo_a0, int recv_lo_a0, int send_hi_a0, int recv_hi_a0, const AxisTags& tags_lo,
                                const AxisTags& tags_hi);

    template <SlabOp PackOp, SlabOp UnpackOp>
    void exchange_periodic_ends(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                                const Vector3I& t_lo, const Vector3I& t_hi, int axis, const Vector3I& coords,
                                int lo_send_a0, int lo_send_w, int lo_recv_a0, int lo_recv_w, int hi_send_a0,
                                int hi_recv_a0, const AxisTags& tags_lo, const AxisTags& tags_hi);

    void copy_periodic_faces(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                             const Vector3I& t_lo, const Vector3I& t_hi, int axis, const Vector3I& coords,
                             const AxisTags& tags_lo, const AxisTags& tags_hi);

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
