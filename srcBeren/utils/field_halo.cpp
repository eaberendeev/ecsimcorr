#include "utils/field_halo.h"

#include <algorithm>
#include <cassert>

#include "runtime/profiler.h"

namespace {

int box_values(const Vector3I& lo, const Vector3I& hi, int nd) noexcept {
    return (hi - lo).prod() * nd;
}

// Visit the z-lines of [lo, hi) together with their place in a packed buffer.
template <typename Visit>
void for_each_line(const Vector3I& lo, const Vector3I& hi, int nd, const Visit& visit) {
    const int length = (hi.z() - lo.z()) * nd;
    const int lines_y = hi.y() - lo.y();
#pragma omp parallel for collapse(2) schedule(static) if (box_values(lo, hi, nd) >= 16384)
    for (int i = lo.x(); i < hi.x(); ++i) {
        for (int j = lo.y(); j < hi.y(); ++j) {
            visit(i, j, ((i - lo.x()) * lines_y + (j - lo.y())) * length, length);
        }
    }
}

void pack(const Field3d& field, const Vector3I& lo, const Vector3I& hi, double* buffer) {
    for_each_line(lo, hi, field.nd(), [&](int i, int j, int offset, int length) {
        std::copy_n(&field(i, j, lo.z(), 0), length, buffer + offset);
    });
}

void unpack(const double* buffer, const Vector3I& lo, const Vector3I& hi, Field3d& field) {
    for_each_line(lo, hi, field.nd(), [&](int i, int j, int offset, int length) {
        std::copy_n(buffer + offset, length, &field(i, j, lo.z(), 0));
    });
}

void clear(const Vector3I& lo, const Vector3I& hi, Field3d& field) {
    for_each_line(lo, hi, field.nd(),
                  [&](int i, int j, int /*offset*/, int length) { std::fill_n(&field(i, j, lo.z(), 0), length, 0.0); });
}

void unpack_add(const double* buffer, const Vector3I& lo, const Vector3I& hi, Field3d& field) {
    for_each_line(lo, hi, field.nd(), [&](int i, int j, int offset, int length) {
        double* __restrict__ line = &field(i, j, lo.z(), 0);
        const double* __restrict__ source = buffer + offset;
#pragma omp simd
        for (int k = 0; k < length; ++k) {
            line[k] += source[k];
        }
    });
}

int periodic_owner(int k, int ghost, int period) noexcept {
    return ghost + ((k - ghost) % period + period) % period;
}

// Copy the nodes owned along `axis` to their periodic images within [lo, hi).
void copy_periodic_axis(Field3d& field, Vector3I lo, Vector3I hi, int axis, int ghost) {
    const int size = field.sizes()[axis];
    const int period = size - (2 * ghost + 1);
    assert(period > 0);
    for (int k = 0; k < size; ++k) {
        const int owner = periodic_owner(k, ghost, period);
        if (owner == k) {
            continue;
        }
        Vector3I shift(0, 0, 0);
        shift[axis] = owner - k;
        lo[axis] = k;
        hi[axis] = k + 1;
        for_each_line(lo, hi, field.nd(), [&](int i, int j, int /*offset*/, int length) {
            std::copy_n(&field(i + shift.x(), j + shift.y(), lo.z() + shift.z(), 0), length, &field(i, j, lo.z(), 0));
        });
    }
}

}   // namespace

void fold_periodic_axis(Field3d& field, Vector3I lo, Vector3I hi, int axis, int ghost) {
    RECORD_TIMER;
    const int size = field.sizes()[axis];
    const int overlap = 2 * ghost + 1;
    const int period = size - overlap;
    assert(period > 0);
    if (period < overlap) {
        // The two bands of images overlap: a node can have more than two images.
        SmartPtr<double> sums(period);
        lo[axis] = 0;
        hi[axis] = 1;
        for (int i = lo.x(); i < hi.x(); ++i) {
            for (int j = lo.y(); j < hi.y(); ++j) {
                for (int k = lo.z(); k < hi.z(); ++k) {
                    for (int d = 0; d < field.nd(); ++d) {
                        Vector3I node(i, j, k);
                        std::fill_n(sums.get(), period, 0.0);
                        for (node[axis] = 0; node[axis] < size; ++node[axis]) {
                            sums[periodic_owner(node[axis], ghost, period) - ghost] +=
                                field(node.x(), node.y(), node.z(), d);
                        }
                        for (node[axis] = 0; node[axis] < size; ++node[axis]) {
                            field(node.x(), node.y(), node.z(), d) =
                                sums[periodic_owner(node[axis], ghost, period) - ghost];
                        }
                    }
                }
            }
        }
        return;
    }

    lo[axis] = 0;
    hi[axis] = overlap;
    Vector3I shift(0, 0, 0);
    shift[axis] = period;
    for_each_line(lo, hi, field.nd(), [&](int i, int j, int /*offset*/, int length) {
        double* __restrict__ low = &field(i, j, lo.z(), 0);
        double* __restrict__ high = &field(i + shift.x(), j + shift.y(), lo.z() + shift.z(), 0);
#pragma omp simd
        for (int k = 0; k < length; ++k) {
            const double sum = low[k] + high[k];
            low[k] = sum;
            high[k] = sum;
        }
    });
}

FieldHalo::FieldHalo(const Vector3I& size, const std::array<bool, 3>& periodic, int ghost_cells, Vector3I widths)
    : decomp_(size),
      coords_(decomp_.coords_of(Mpi::proc_rank())),
      periodic_(periodic),
      ghost_(ghost_cells),
      widths_(widths),
      wrap_margin_(ghost_cells < 2 ? 1 : 0),
      pad_hi_(size),
      use_local_storage_(Mpi::num_procs() > 1) {
    const Vector3I procs = decomp_.procs;

    for (int a = 0; a < 3; ++a) {
        const int halo = widths_[a];
        const int periodic_width = std::max(halo, 2 * ghost_ + 2);
        const int width = size[a] / procs[a];
        const bool wide = periodic_[a] ? std::min(width, size[a] - 2 * ghost_ - 1) >= periodic_width : width >= halo;
        use_local_storage_ = use_local_storage_ && (procs[a] == 1 || wide);
    }
    if (!use_local_storage_) {
        return;
    }
    for (int a = 0; a < 3; ++a) {
        if (procs[a] > 1) {
            const int halo = widths_[a];
            const int margin = periodic_[a] ? wrap_margin_ : 0;
            pad_lo_[a] = coords_[a] > 0 ? lo()[a] - halo : -margin;
            pad_hi_[a] = coords_[a] + 1 < procs[a] ? hi()[a] + halo : size[a] + margin;
        }
    }
}

void FieldHalo::allocate(Field3d& field, int nd) const {
    field.resize_local(decomp_.global_size, pad_lo_, pad_hi_, nd);
}

int FieldHalo::neighbor(int axis, int coordinate) const noexcept {
    if (coordinate < 0 || coordinate >= decomp_.procs[axis]) {
        return -1;
    }
    Vector3I peer = coords_;
    peer[axis] = coordinate;
    return decomp_.rank_of(peer.x(), peer.y(), peer.z());
}

void FieldHalo::exchange_axis(Field3d& field, const Vector3I& lo, const Vector3I& hi, int axis,
                              const std::array<Side, 2>& sides, bool add) {
    const auto layers = [&](int begin, int width) {
        IndexRange box{lo, hi};
        box.start[axis] = begin;
        box.end[axis] = begin + width;
        return box;
    };
    std::array<Mpi::NeighborSide<double>, 2> messages;
    for (int s = 0; s < 2; ++s) {
        const Side& side = sides[s];
        if (side.rank < 0) {
            continue;
        }
        const IndexRange sent = layers(side.send_begin, side.send_width);
        const IndexRange received = layers(side.recv_begin, side.recv_width);
        const int send_count = box_values(sent.start, sent.end, field.nd());
        const int recv_count = box_values(received.start, received.end, field.nd());
        if (send_[s].size < send_count) {
            send_[s] = SmartPtr<double>(send_count);
        }
        if (recv_[s].size < recv_count) {
            recv_[s] = SmartPtr<double>(recv_count);
        }
        pack(field, sent.start, sent.end, send_[s].get());
        if (add) {
            clear(sent.start, sent.end, field);
        }
        messages[s] = {side.rank, send_[s].get(), send_count, recv_[s].get(), recv_count};
    }
    Mpi::exchange_neighbors(messages[0], messages[1]);
    for (int s = 0; s < 2; ++s) {
        if (sides[s].rank < 0) {
            continue;
        }
        const IndexRange received = layers(sides[s].recv_begin, sides[s].recv_width);
        if (add) {
            unpack_add(recv_[s].get(), received.start, received.end, field);
        } else {
            unpack(recv_[s].get(), received.start, received.end, field);
        }
    }
}

// The first and the last rank of a split periodic axis are neighbors across the seam.
void FieldHalo::exchange_periodic_ends(Field3d& field, const Vector3I& lo, const Vector3I& hi, int axis, Side low,
                                       Side high, bool add) {
    const int last = decomp_.procs[axis] - 1;
    low.rank = coords_[axis] == 0 ? neighbor(axis, last) : -1;
    high.rank = coords_[axis] == last ? neighbor(axis, 0) : -1;
    exchange_axis(field, lo, hi, axis, {low, high}, add);
}

void FieldHalo::copy_periodic_images(Field3d& field, const Vector3I& lo, const Vector3I& hi, int axis) {
    const int period = decomp_.global_size[axis] - 2 * ghost_ - 1;
    const Side low{.send_begin = ghost_, .send_width = ghost_ + 1, .recv_begin = 0, .recv_width = ghost_};
    const Side high{
        .send_begin = period, .send_width = ghost_, .recv_begin = ghost_ + period, .recv_width = ghost_ + 1};
    exchange_periodic_ends(field, lo, hi, axis, low, high, false);
}

void FieldHalo::exchange_halo(Field3d& field) {
    RECORD_TIMER;
    if (!use_local_storage_) {
        if (Mpi::num_procs() > 1) {
            gather_to_global(field, field);
        }
        for (int a = 0; a < 3; ++a) {
            if (periodic_[a]) {
                copy_periodic_axis(field, Vector3I(0, 0, 0), field.sizes(), a, ghost_);
            }
        }
        return;
    }

    assert(field.origin() == pad_lo_ && field.alloc_end() == pad_hi_);

    // Each sweep includes the layers received by the previous ones, which fills edges and corners.
    Vector3I box_lo = lo();
    Vector3I box_hi = hi();
    for (int a = 0; a < 3; ++a) {
        if (decomp_.procs[a] == 1) {
            if (periodic_[a]) {
                copy_periodic_axis(field, box_lo, box_hi, a, ghost_);
            }
        } else {
            if (periodic_[a]) {
                copy_periodic_images(field, box_lo, box_hi, a);
            }
            const int halo = widths_[a];
            const Side low{neighbor(a, coords_[a] - 1), lo()[a], halo, lo()[a] - halo, halo};
            const Side high{neighbor(a, coords_[a] + 1), hi()[a] - halo, halo, hi()[a], halo};
            exchange_axis(field, box_lo, box_hi, a, {low, high}, false);
        }
        box_lo[a] = field.storage_begin()[a];
        box_hi[a] = field.storage_end()[a];
    }
}

void FieldHalo::exchange_add_current(Field3d& field) {
    RECORD_TIMER;
    const Vector3I size = decomp_.global_size;
    const int overlap = 2 * ghost_ + 1;
    if (!use_local_storage_) {
        allreduce_fields(field);
        for (int a = 0; a < 3; ++a) {
            if (periodic_[a]) {
                fold_periodic_axis(field, Vector3I(0, 0, 0), size, a, ghost_);
            }
        }
        return;
    }

    assert(field.origin() == pad_lo_ && field.alloc_end() == pad_hi_);

    // Internal halos, z to x. A finished axis keeps its owned layers and the
    // deposits past a periodic seam, which still travel along the other axes.
    Vector3I box_lo = pad_lo_;
    Vector3I box_hi = pad_hi_;
    for (int a = 2; a >= 0; --a) {
        if (decomp_.procs[a] == 1) {
            continue;
        }
        const int halo = widths_[a];
        const Side low{neighbor(a, coords_[a] - 1), lo()[a] - halo, halo, lo()[a], halo};
        const Side high{neighbor(a, coords_[a] + 1), hi()[a], halo, hi()[a] - halo, halo};
        exchange_axis(field, box_lo, box_hi, a, {low, high}, true);
        box_lo[a] = lo()[a] > 0 ? lo()[a] : pad_lo_[a];
        box_hi[a] = hi()[a] < size[a] ? hi()[a] : pad_hi_[a];
    }

    // Periodic images, x to z. Axes not folded yet keep their seam margins.
    for (int a = 0; a < 3; ++a) {
        if (!periodic_[a]) {
            continue;
        }
        Vector3I seam_lo = lo();
        Vector3I seam_hi = hi();
        for (int next = a + 1; next < 3; ++next) {
            if (periodic_[next] && decomp_.procs[next] > 1) {
                seam_lo[next] = lo()[next] > 0 ? lo()[next] : pad_lo_[next];
                seam_hi[next] = hi()[next] < size[next] ? hi()[next] : pad_hi_[next];
            }
        }
        if (decomp_.procs[a] == 1) {
            fold_periodic_axis(field, seam_lo, seam_hi, a, ghost_);
            continue;
        }
        const int period = size[a] - overlap;
        const int below = ghost_ + wrap_margin_;
        const int above = ghost_ + 1 + wrap_margin_;
        const Side low{.send_begin = -wrap_margin_, .send_width = below, .recv_begin = ghost_, .recv_width = above};
        const Side high{.send_begin = ghost_ + period,
                        .send_width = above,
                        .recv_begin = ghost_ + period - below,
                        .recv_width = below};
        exchange_periodic_ends(field, seam_lo, seam_hi, a, low, high, true);
        copy_periodic_images(field, seam_lo, seam_hi, a);
    }
}

void FieldHalo::gather_to_global(const Field3d& field, Field3d& global, bool root_only) const {
    RECORD_TIMER;
    const int nprocs = Mpi::num_procs();
    if (nprocs == 1) {
        if (&field != &global) {
            global = field;
        }
        return;
    }
    const bool receives = !root_only || Mpi::is_root();
    SmartPtr<int> counts(nprocs);
    SmartPtr<int> offsets(nprocs + 1);
    offsets[0] = 0;
    for (int r = 0; r < nprocs; ++r) {
        const std::pair<Vector3I, Vector3I> box = decomp_.box_of(r);
        counts[r] = box_values(box.first, box.second, field.nd());
        offsets[r + 1] = offsets[r] + counts[r];
    }
    const int count = counts[Mpi::proc_rank()];
    SmartPtr<double> owned(count);
    SmartPtr<double> all(receives ? offsets[nprocs] : 0);
    pack(field, lo(), hi(), owned.get());
    if (root_only) {
        Mpi::gather_to_root(owned.get(), count, all.get(), counts.get(), offsets.get());
    } else {
        Mpi::allgatherv(owned.get(), count, all.get(), counts.get(), offsets.get());
    }
    if (!receives) {
        return;
    }
    for (int r = 0; r < nprocs; ++r) {
        const std::pair<Vector3I, Vector3I> box = decomp_.box_of(r);
        unpack(all.get() + offsets[r], box.first, box.second, global);
    }
}
