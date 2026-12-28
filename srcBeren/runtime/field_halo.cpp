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
    const int n1 = size.x(), n2 = size.y(), n3 = size.z();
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
            if (score < best_score || (score == best_score && sq_score < best_sq_score) ||
                (score == best_score && sq_score == best_sq_score && tz > best_procs.z())) {
                best_score = score;
                best_sq_score = sq_score;
                best_procs = Vector3I(tx, ty, tz);
            }
        }
    }
    procs = best_procs;
    const std::pair<Vector3I, Vector3I> box = box_of(proc_rank());
    local_begin = box.first;
    local_end = box.second;
}

namespace {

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

template <auto Op, typename DataPtr, typename BufPtr>
void transfer_box(DataPtr data, const Vector3I& origin, const Vector3I& alloc_size, int nd, const Vector3I& b,
                  const Vector3I& e, BufPtr buf) noexcept {
    using SlabOp = decltype(Op);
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

template <auto Op, typename DataPtr, typename BufPtr>
void transfer_slab(DataPtr data, const Vector3I& origin, const Vector3I& alloc_size, int nd, const Vector3I& t_lo,
                   const Vector3I& t_hi, int axis, int a0, int a1, BufPtr buf) noexcept {
    Vector3I b = t_lo, e = t_hi;
    b[axis] = a0;
    e[axis] = a1;
    transfer_box<Op>(data, origin, alloc_size, nd, b, e, buf);
}

int wrap_periodic_index(int k, int ghost, int period) noexcept {
    int mod = (k - ghost) % period;
    return mod < 0 ? mod + period : mod;
}

void copy_local_periodic(double* data, const Vector3I& origin, const Vector3I& alloc_size, const Vector3I& size, int nd,
                         const Vector3I& lo, const Vector3I& hi, int axis, int ghost) {
    const int period = size[axis] - (2 * ghost + 1);
    if (period <= 0) {
        return;
    }
    const int a1 = (axis + 1) % 3, a2 = (axis + 2) % 3;
    for (int u = lo[a1]; u < hi[a1]; ++u) {
        for (int v = lo[a2]; v < hi[a2]; ++v) {
            Vector3I src, dst;
            src[a1] = dst[a1] = u;
            src[a2] = dst[a2] = v;
            auto copy_node = [&](int k) {
                src[axis] = ghost + wrap_periodic_index(k, ghost, period);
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
                        sums[wrap_periodic_index(k, ghost, period)] += data[idx(node.x(), node.y(), node.z(), d)];
                    }
                    for (int k = 0; k < size[axis]; ++k) {
                        node[axis] = k;
                        data[idx(node.x(), node.y(), node.z(), d)] = sums[wrap_periodic_index(k, ghost, period)];
                    }
                }
            }
        }
        return;
    }

    if (axis < 2) {
        const int i_lo = (axis == 0) ? 0 : lo.x(), i_hi = (axis == 0) ? overlap : hi.x();
        const int j_lo = (axis == 1) ? 0 : lo.y(), j_hi = (axis == 1) ? overlap : hi.y();
        const int di = (axis == 0) ? period : 0, dj = (axis == 1) ? period : 0;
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
                        const size_t p1 = idx(i, j, k, d), p2 = idx(i, j, k + period, d);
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
            if (min_width < halo_ ||
                (periodic_[a] && (size[a] - 2 * ghost_ - 1 < periodic_min_width || min_width < periodic_min_width))) {
                can_halo_ = false;
            }
        }
    }

    if (!can_halo_ || num_procs() <= 1) {
        pad_lo_ = Vector3I(0, 0, 0);
        pad_hi_ = size;
        return;
    }

    const int periodic_extra = periodic_wrap_extra();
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

template <FieldHalo::SlabOp PackOp, FieldHalo::SlabOp UnpackOp>
void FieldHalo::exchange_internal_axis(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                                       const Vector3I& t_lo, const Vector3I& t_hi, int axis, const Vector3I& coords,
                                       int send_lo_a0, int recv_lo_a0, int send_hi_a0, int recv_hi_a0, Tag tag_lo,
                                       Tag tag_hi) {
    const Vector3I procs = decomp_.procs;
    const bool has_prev = coords[axis] > 0;
    const bool has_next = coords[axis] + 1 < procs[axis];
    const size_t slab_n = slab_size(t_lo, t_hi, axis, halo_, nd);
    NeighborSide<double> lo_side;
    NeighborSide<double> hi_side;
    if (has_prev) {
        Vector3I peer = coords;
        peer[axis] = coords[axis] - 1;
        send_lo_.ensure(slab_n);
        recv_lo_.ensure(slab_n);
        transfer_slab<PackOp>(data, origin, alloc_size, nd, t_lo, t_hi, axis, send_lo_a0, send_lo_a0 + halo_,
                              send_lo_.data());
        lo_side = {.active = true,
                   .rank = decomp_.rank_of(peer.x(), peer.y(), peer.z()),
                   .send = send_lo_.data(),
                   .recv = recv_lo_.data(),
                   .send_tag = axis_tag(tag_hi, axis),
                   .recv_tag = axis_tag(tag_lo, axis)};
    }
    if (has_next) {
        Vector3I peer = coords;
        peer[axis] = coords[axis] + 1;
        send_hi_.ensure(slab_n);
        recv_hi_.ensure(slab_n);
        transfer_slab<PackOp>(data, origin, alloc_size, nd, t_lo, t_hi, axis, send_hi_a0, send_hi_a0 + halo_,
                              send_hi_.data());
        hi_side = {.active = true,
                   .rank = decomp_.rank_of(peer.x(), peer.y(), peer.z()),
                   .send = send_hi_.data(),
                   .recv = recv_hi_.data(),
                   .send_tag = axis_tag(tag_lo, axis),
                   .recv_tag = axis_tag(tag_hi, axis)};
    }
    exchange_two_neighbors(lo_side, hi_side, static_cast<int>(slab_n));
    if (has_prev) {
        transfer_slab<UnpackOp>(data, origin, alloc_size, nd, t_lo, t_hi, axis, recv_lo_a0, recv_lo_a0 + halo_,
                                recv_lo_.data());
    }
    if (has_next) {
        transfer_slab<UnpackOp>(data, origin, alloc_size, nd, t_lo, t_hi, axis, recv_hi_a0, recv_hi_a0 + halo_,
                                recv_hi_.data());
    }
}

template <FieldHalo::SlabOp PackOp, FieldHalo::SlabOp UnpackOp>
void FieldHalo::exchange_periodic_ends(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                                       const Vector3I& t_lo, const Vector3I& t_hi, int axis, const Vector3I& coords,
                                       int lo_send_a0, int lo_send_w, int lo_recv_a0, int lo_recv_w, int hi_send_a0,
                                       int hi_recv_a0, Tag tag_lo, Tag tag_hi) {
    const Vector3I procs = decomp_.procs;
    if (coords[axis] != 0 && coords[axis] != procs[axis] - 1) {
        return;
    }
    const bool at_lo = (coords[axis] == 0);
    Vector3I peer = coords;
    peer[axis] = at_lo ? (procs[axis] - 1) : 0;
    const int peer_rank = decomp_.rank_of(peer.x(), peer.y(), peer.z());
    const int send_a0 = at_lo ? lo_send_a0 : hi_send_a0;
    const int send_w = at_lo ? lo_send_w : lo_recv_w;
    const int recv_a0 = at_lo ? lo_recv_a0 : hi_recv_a0;
    const int recv_w = at_lo ? lo_recv_w : lo_send_w;
    SlabBuffer& sbuf = at_lo ? send_lo_ : send_hi_;
    SlabBuffer& rbuf = at_lo ? recv_lo_ : recv_hi_;
    const size_t send_n = slab_size(t_lo, t_hi, axis, send_w, nd);
    const size_t recv_n = slab_size(t_lo, t_hi, axis, recv_w, nd);
    sbuf.ensure(send_n);
    rbuf.ensure(recv_n);
    transfer_slab<PackOp>(data, origin, alloc_size, nd, t_lo, t_hi, axis, send_a0, send_a0 + send_w, sbuf.data());
    exchange_pair(sbuf.data(), static_cast<int>(send_n), peer_rank, axis_tag(at_lo ? tag_hi : tag_lo, axis),
                  rbuf.data(), static_cast<int>(recv_n), peer_rank, axis_tag(at_lo ? tag_lo : tag_hi, axis));
    transfer_slab<UnpackOp>(data, origin, alloc_size, nd, t_lo, t_hi, axis, recv_a0, recv_a0 + recv_w, rbuf.data());
}

void FieldHalo::copy_periodic_faces(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd,
                                    const Vector3I& t_lo, const Vector3I& t_hi, int axis, const Vector3I& coords,
                                    Tag tag_lo, Tag tag_hi) {
    const int period = decomp_.global_size[axis] - 2 * ghost_ - 1;
    exchange_periodic_ends<SlabOp::Pack, SlabOp::Unpack>(data, origin, alloc_size, nd, t_lo, t_hi, axis, coords, ghost_,
                                                         ghost_ + 1, 0, ghost_, period, period + ghost_, tag_lo,
                                                         tag_hi);
}

void FieldHalo::exchange_halo(double* data, const Vector3I& origin, const Vector3I& alloc_size, int nd) {
    const Vector3I size = decomp_.global_size;
    if (num_procs() <= 1 || !can_halo_) {
        if (num_procs() > 1) {
            assert(origin == Vector3I(0, 0, 0) && alloc_size == size);
            gather_all_global(data, origin, alloc_size, nd);
        }
        for (int a = 0; a < 3; ++a) {
            if (periodic_[a]) {
                copy_local_periodic(data, origin, alloc_size, size, nd, Vector3I(0, 0, 0), size, a, ghost_);
            }
        }
        return;
    }

    const Vector3I procs = decomp_.procs;
    const Vector3I coords = decomp_.coords_of(proc_rank());
    const Vector3I lo = decomp_.local_begin, hi = decomp_.local_end;
    const Vector3I s_pad_lo = storage_pad_lo(), s_pad_hi = storage_pad_hi();

    for (int a = 0; a < 3; ++a) {
        Vector3I t_lo = lo, t_hi = hi;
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
        if (periodic_[a]) {
            copy_periodic_faces(data, origin, alloc_size, nd, t_lo, t_hi, a, coords, Tag::HaloPeriodicLo,
                                Tag::HaloPeriodicHi);
        }
        exchange_internal_axis<SlabOp::Pack, SlabOp::Unpack>(data, origin, alloc_size, nd, t_lo, t_hi, a, coords, lo[a],
                                                             lo[a] - halo_, hi[a] - halo_, hi[a], Tag::HaloInternalLo,
                                                             Tag::HaloInternalHi);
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
    const Vector3I lo = decomp_.local_begin, hi = decomp_.local_end;

    // 1) Reverse 3-sweep (Z -> Y -> X): add internal halo deposits into owners and zero sent halos.
    if (nprocs > 1) {
        for (int a = 2; a >= 0; --a) {
            if (procs[a] <= 1) {
                continue;
            }
            Vector3I t_lo = lo, t_hi = hi;
            for (int prev = 0; prev < a; ++prev) {
                t_lo[prev] = pad_lo_[prev];
                t_hi[prev] = pad_hi_[prev];
            }
            exchange_internal_axis<SlabOp::PackAndZero, SlabOp::UnpackAdd>(
                data, origin, alloc_size, nd, t_lo, t_hi, a, coords, lo[a] - halo_, lo[a], hi[a], hi[a] - halo_,
                Tag::CurrentInternalLo, Tag::CurrentInternalHi);
        }
    }

    // 2) Fold periodic ghost + wrap bands along each periodic axis (X -> Y -> Z).
    for (int a = 0; a < 3; ++a) {
        if (!periodic_[a]) {
            continue;
        }
        Vector3I t_lo = lo, t_hi = hi;
        for (int next = a + 1; next < 3; ++next) {
            if (periodic_[next] && procs[next] > 1) {
                t_lo[next] = pad_lo_[next];
                t_hi[next] = pad_hi_[next];
            }
        }
        if (procs[a] == 1) {
            fold_local_periodic(data, origin, alloc_size, size, nd, t_lo, t_hi, a, overlap);
        } else {
            const int period = size[a] - overlap;
            const int periodic_extra = periodic_wrap_extra();
            const int w_lo = ghost_ + periodic_extra;
            const int w_hi = (ghost_ + 1) + periodic_extra;
            exchange_periodic_ends<SlabOp::PackAndZero, SlabOp::UnpackAdd>(
                data, origin, alloc_size, nd, t_lo, t_hi, a, coords, -periodic_extra, w_lo, ghost_, w_hi,
                ghost_ + period, ghost_ + period - w_lo, Tag::CurrentPeriodicLo, Tag::CurrentPeriodicHi);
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
    std::vector<int> counts(nprocs), displs(nprocs);
    int total = 0;
    for (int r = 0; r < nprocs; ++r) {
        const std::pair<Vector3I, Vector3I> box = decomp_.box_of(r);
        counts[r] = (box.second - box.first).prod() * nd;
        displs[r] = total;
        total += counts[r];
    }
    SlabBuffer send_buf, recv_buf;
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
