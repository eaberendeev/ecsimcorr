#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <limits>
#include <new>
#include <vector>

#include "runtime/mpi_comm.h"

namespace Mpi {

void allreduce_sparse_sum(double* values, int count) {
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

void DomainDecomp::init(const Vector3I& size) {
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

namespace {

enum class SlabOp { Pack, PackAndZero, Unpack, UnpackAdd };

size_t slab_size(const Vector3I& t_lo, const Vector3I& t_hi, int axis, int width, int nd) noexcept {
    Vector3I ext = t_hi - t_lo;
    ext[axis] = width;
    return static_cast<size_t>(ext.x()) * ext.y() * ext.z() * nd;
}

size_t line_offset(const Vector3I& origin, const Vector3I& alloc_size, int nd, int i, int j, int k) noexcept {
    return static_cast<size_t>(nd) *
           (((static_cast<size_t>(i - origin.x()) * alloc_size.y()) + (j - origin.y())) * alloc_size.z() +
            (k - origin.z()));
}

template <SlabOp Op, typename DataPtr, typename BufPtr>
void transfer_box(DataPtr data, const Vector3I& origin, const Vector3I& alloc_size, int nd, const Vector3I& b,
                  const Vector3I& e, BufPtr buf) noexcept {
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
void transfer_slab(DataPtr data, const Vector3I& origin, const Vector3I& alloc_size, int nd, const Vector3I& t_lo,
                   const Vector3I& t_hi, int axis, int a0, int a1, BufPtr buf) noexcept {
    Vector3I b = t_lo;
    Vector3I e = t_hi;
    b[axis] = a0;
    e[axis] = a1;
    transfer_box<Op>(data, origin, alloc_size, nd, b, e, buf);
}

void copy_local_periodic(double* data, const Vector3I& origin, const Vector3I& alloc_size, const Vector3I& size, int nd,
                         const Vector3I& lo, const Vector3I& hi, int axis, int ghost) {
    const int period = size[axis] - (2 * ghost + 1);
    if (period <= 0) {
        return;
    }
    const int a1 = (axis + 1) % 3;
    const int a2 = (axis + 2) % 3;
    for (int u = lo[a1]; u < hi[a1]; ++u) {
        for (int v = lo[a2]; v < hi[a2]; ++v) {
            Vector3I src, dst;
            src[a1] = dst[a1] = u;
            src[a2] = dst[a2] = v;
            auto copy_node = [&](int k) {
                int mod = (k - ghost) % period;
                if (mod < 0) {
                    mod += period;
                }
                src[axis] = ghost + mod;
                dst[axis] = k;
                std::copy_n(data + line_offset(origin, alloc_size, nd, src.x(), src.y(), src.z()), nd,
                            data + line_offset(origin, alloc_size, nd, dst.x(), dst.y(), dst.z()));
            };
            for (int k = 0; k < ghost; ++k) {
                copy_node(k);
            }
            for (int k = ghost + period; k < size[axis]; ++k) {
                copy_node(k);
            }
        }
    }
}

void fold_local_periodic(double* data, const Vector3I& origin, const Vector3I& alloc_size, const Vector3I& size, int nd,
                         const Vector3I& lo, const Vector3I& hi, int axis, int overlap) {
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

    if (axis < 2) {
        // Both axis 0 and axis 1 fold along contiguous Z lines.
        const int i_lo = (axis == 0) ? 0 : lo.x();
        const int i_hi = (axis == 0) ? overlap : hi.x();
        const int j_lo = (axis == 1) ? 0 : lo.y();
        const int j_hi = (axis == 1) ? overlap : hi.y();
        const int di = (axis == 0) ? period : 0;
        const int dj = (axis == 1) ? period : 0;
        const int len = (hi.z() - lo.z()) * nd;
        const int work = (i_hi - i_lo) * (j_hi - j_lo) * (hi.z() - lo.z());
#pragma omp parallel for collapse(2) schedule(static) if (work >= 4096)
        for (int i = i_lo; i < i_hi; ++i) {
            for (int j = j_lo; j < j_hi; ++j) {
                double* a_ptr = data + idx(i, j, lo.z(), 0);
                double* b_ptr = data + idx(i + di, j + dj, lo.z(), 0);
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

}   // namespace

FieldHalo::SlabBuffer::~SlabBuffer() {
    std::free(ptr_);
}

FieldHalo::SlabBuffer::SlabBuffer(SlabBuffer&& o) noexcept : ptr_(o.ptr_), cap_(o.cap_) {
    o.ptr_ = nullptr;
    o.cap_ = 0;
}

FieldHalo::SlabBuffer& FieldHalo::SlabBuffer::operator=(SlabBuffer&& o) noexcept {
    if (this != &o) {
        std::free(ptr_);
        ptr_ = o.ptr_;
        cap_ = o.cap_;
        o.ptr_ = nullptr;
        o.cap_ = 0;
    }
    return *this;
}

void FieldHalo::SlabBuffer::ensure(size_t n) {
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

void FieldHalo::init(const Vector3I& size, const std::array<bool, 3>& periodic, int ghost_cells, int halo) {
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
            pad_lo_[a] = (coords[a] > 0) ? (lo[a] - halo_) : (periodic_[a] ? -periodic_extra : 0);
            pad_hi_[a] =
                (coords[a] + 1 < procs[a]) ? (hi[a] + halo_) : (periodic_[a] ? size[a] + periodic_extra : size[a]);
        }
    }
}

void FieldHalo::copy_periodic_faces(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                                    const Vector3I& t_lo, const Vector3I& t_hi, int axis, const Vector3I& coords,
                                    Tag tag_lo, Tag tag_hi) {
    const Vector3I size = decomp_.global_size;
    const Vector3I procs = decomp_.procs;
    const int period = size[axis] - 2 * ghost_ - 1;

    if (coords[axis] == 0) {
        Vector3I peer = coords;
        peer[axis] = procs[axis] - 1;
        const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
        const size_t send_n = slab_size(t_lo, t_hi, axis, ghost_ + 1, nd);
        const size_t recv_n = slab_size(t_lo, t_hi, axis, ghost_, nd);
        send_lo_.ensure(send_n);
        recv_lo_.ensure(recv_n);
        transfer_slab<SlabOp::Pack>(data, origin, alloc_size, nd, t_lo, t_hi, axis, ghost_, 2 * ghost_ + 1,
                                    send_lo_.data());
        exchange_pair(send_lo_.data(), static_cast<int>(send_n), peer_rank, axis_tag(tag_hi, axis), recv_lo_.data(),
                      static_cast<int>(recv_n), peer_rank, axis_tag(tag_lo, axis));
        transfer_slab<SlabOp::Unpack>(data, origin, alloc_size, nd, t_lo, t_hi, axis, 0, ghost_, recv_lo_.data());
    } else if (coords[axis] == procs[axis] - 1) {
        Vector3I peer = coords;
        peer[axis] = 0;
        const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
        const size_t send_n = slab_size(t_lo, t_hi, axis, ghost_, nd);
        const size_t recv_n = slab_size(t_lo, t_hi, axis, ghost_ + 1, nd);
        send_hi_.ensure(send_n);
        recv_hi_.ensure(recv_n);
        transfer_slab<SlabOp::Pack>(data, origin, alloc_size, nd, t_lo, t_hi, axis, period, period + ghost_,
                                    send_hi_.data());
        exchange_pair(send_hi_.data(), static_cast<int>(send_n), peer_rank, axis_tag(tag_lo, axis), recv_hi_.data(),
                      static_cast<int>(recv_n), peer_rank, axis_tag(tag_hi, axis));
        transfer_slab<SlabOp::Unpack>(data, origin, alloc_size, nd, t_lo, t_hi, axis, period + ghost_, size[axis],
                                      recv_hi_.data());
    }
}

void FieldHalo::exchange_halo(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd) {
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
            copy_periodic_faces(data, origin, alloc_size, nd, t_lo, t_hi, a, coords, Tag::HaloPeriodicLo,
                                Tag::HaloPeriodicHi);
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
                               axis_tag(Tag::HaloInternalLo, a), axis_tag(Tag::HaloInternalHi, a), has_next, next_rank,
                               send_hi_.data(), recv_hi_.data(), axis_tag(Tag::HaloInternalHi, a),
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

void FieldHalo::exchange_add_current(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd) {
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
                transfer_slab<SlabOp::PackAndZero>(data, origin, alloc_size, nd, t_lo, t_hi, a, lo[a] - halo_, lo[a],
                                                   send_lo_.data());
            }
            if (has_next) {
                Vector3I peer = coords;
                peer[a] = coords[a] + 1;
                next_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
                send_hi_.ensure(slab_n);
                recv_hi_.ensure(slab_n);
                transfer_slab<SlabOp::PackAndZero>(data, origin, alloc_size, nd, t_lo, t_hi, a, hi[a], hi[a] + halo_,
                                                   send_hi_.data());
            }
            exchange_two_neighbors(has_prev, prev_rank, send_lo_.data(), recv_lo_.data(), static_cast<int>(slab_n),
                                   axis_tag(Tag::CurrentInternalLo, a), axis_tag(Tag::CurrentInternalHi, a), has_next,
                                   next_rank, send_hi_.data(), recv_hi_.data(), axis_tag(Tag::CurrentInternalHi, a),
                                   axis_tag(Tag::CurrentInternalLo, a));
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
                transfer_slab<SlabOp::PackAndZero>(data, origin, alloc_size, nd, t_lo, t_hi, a, -periodic_extra, ghost_,
                                                   send_lo_.data());
                exchange_pair(send_lo_.data(), static_cast<int>(send_n), peer_rank, axis_tag(Tag::CurrentPeriodicHi, a),
                              recv_lo_.data(), static_cast<int>(recv_n), peer_rank,
                              axis_tag(Tag::CurrentPeriodicLo, a));
                transfer_slab<SlabOp::UnpackAdd>(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_, ghost_ + w_hi,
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
                exchange_pair(send_hi_.data(), static_cast<int>(send_n), peer_rank, axis_tag(Tag::CurrentPeriodicLo, a),
                              recv_hi_.data(), static_cast<int>(recv_n), peer_rank,
                              axis_tag(Tag::CurrentPeriodicHi, a));
                transfer_slab<SlabOp::UnpackAdd>(data, origin, alloc_size, nd, t_lo, t_hi, a, ghost_ + period - w_lo,
                                                 ghost_ + period, recv_hi_.data());
            }
            // Copy finalized owner faces back to periodic ghost bands so J matches serial everywhere.
            copy_periodic_faces(data, origin, alloc_size, nd, t_lo, t_hi, a, coords, Tag::CurrentCopyLo,
                                Tag::CurrentCopyHi);
        }
    }
}

void FieldHalo::gather_to_global(const double* src, const Vector3I& src_origin, const Vector3I& src_alloc, double* dst,
                                 int nd) const {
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
    transfer_box<SlabOp::Pack>(src, src_origin, src_alloc, nd, decomp_.local_begin, decomp_.local_end, send_buf.data());
    allgatherv(send_buf.data(), counts[rank], recv_buf.data(), counts.data(), displs.data());
    for (int r = 0; r < nprocs; ++r) {
        const std::pair<Vector3I, Vector3I> box = decomp_.box_of(r);
        transfer_box<SlabOp::Unpack>(dst, Vector3I(0, 0, 0), size, nd, box.first, box.second,
                                     recv_buf.data() + displs[r]);
    }
}

void FieldHalo::gather_all_global(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd) const {
    assert(origin == Vector3I(0, 0, 0) && alloc_size == decomp_.global_size &&
           "gather_all_global requires a globally allocated Field3d");
    gather_to_global(data, origin, alloc_size, data, nd);
}

}   // namespace Mpi
