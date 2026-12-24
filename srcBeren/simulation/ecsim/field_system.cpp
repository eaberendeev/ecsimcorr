#include "field_system.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "include/config.h"
#include "runtime/profiler.h"
#include "simulation/ecsim/response/response.h"
#include "utils/memory.h"
#include "utils/mpi.h"

namespace {
Vector3I owner_node(const Grid& grid, const FieldBoundaryConditions& boundaries, Vector3I node) {
    for (int axis = 0; axis < 3; ++axis) {
        node[axis] = grid.node_owner(node[axis], axis, boundaries.is_periodic(axis));
    }
    return node;
}

bool is_identity_row(const Operator& matrix, int row) {
    for (Operator::InnerIterator it(matrix, row); it; ++it) {
        if (it.value() != (it.col() == row ? 1.0 : 0.0)) {
            return false;
        }
    }
    return true;
}
}   // namespace

void EcsimFieldSystem::init(const MaxwellStencils& stencils, const Domain& domain, double dt,
                            const FieldBoundaryConditions& boundaries) {
    RECORD_TIMER;
    const Grid& grid = domain.grid;
    const int n = 3 * domain.total_size();

    Operator identity(n, n);
    identity.setIdentity();
    M = -0.25 * dt * dt * stencils.curlB * stencils.curlE;
    Operator storage_IM = identity - M;
    storage_IM.makeCompressed();
    // Row-only pinning: response rows are zeroed separately before A=IM+L.
    // Both predictor and endpoint RHS use the same prescribed electric values.
    const std::vector<ElectricDirichletEntry>& dirichlet = boundaries.electric_dirichlet(domain);
    impose_dirichlet_rows(storage_IM, dirichlet);
    std::vector<char> prescribed(n, 0);
    for (const ElectricDirichletEntry& entry : dirichlet) {
        prescribed[entry.row] = 1;
    }

    // Owners are enumerated in storage order, so the unknowns keep the node layout.
    std::vector<int> owner(n);
    unknown_index.assign(n, -1);
    storage_index.clear();

    for (int i = 0; i < grid.size(0); ++i) {
        for (int j = 0; j < grid.size(1); ++j) {
            for (int k = 0; k < grid.size(2); ++k) {
                const Vector3I node = owner_node(grid, boundaries, Vector3I(i, j, k));
                for (int d = 0; d < 3; ++d) {
                    const int s = domain.vind(i, j, k, d);
                    owner[s] = domain.vind(node.x(), node.y(), node.z(), d);
                    if (owner[s] == s && (prescribed[s] || !is_identity_row(storage_IM, s))) {
                        unknown_index[s] = std::ssize(storage_index);
                        storage_index.push_back(s);
                    }
                }
            }
        }
    }
    // A separate pass: an image in the lower ghost layer precedes its owner in storage.
    for (int s = 0; s < n; ++s) {
        unknown_index[s] = unknown_index[owner[s]];
    }

    // Owner rows; the columns of all images of a node act on its one unknown.
    std::vector<Trip> trips, fixed;
    trips.reserve(storage_IM.nonZeros());
    for (int row = 0; row < unknowns(); ++row) {
        for (Operator::InnerIterator it(storage_IM, storage_index[row]); it; ++it) {
            if (unknown_index[it.col()] >= 0) {
                trips.emplace_back(row, unknown_index[it.col()], it.value());
            } else {
                fixed.emplace_back(row, it.col(), it.value());
            }
        }
    }

    IM.resize(unknowns(), unknowns());
    IM.setFromTriplets(trips.begin(), trips.end());
    IM.makeCompressed();

    fixed_columns_.resize(unknowns(), n);
    fixed_columns_.setFromTriplets(fixed.begin(), fixed.end());
    fixed_columns_.makeCompressed();

    domain_ = domain;
    periodic_ = {boundaries.is_periodic(0), boundaries.is_periodic(1), boundaries.is_periodic(2)};
    covered_cells_.resize(domain.size());
    node_cells_.resize(domain.size());
    widen_buffer_.resize(domain.size());

    cover_margin_ = min_cover_margin;
    // The first cover is not a frequent rebuild and keeps the minimal margin.
    covers_since_rebuild_ = frequent_rebuild_covers;
    // No cell is covered: L gets the pattern of I-M. It is needed before the first
    // cover: without charged particles cover_cells() never rebuilds, and the
    // predictor is I-M.
    build_response(std::vector<int8_t>(unknowns(), 0));
}

namespace {
// result = flags widened by `radius` cells to both sides along one axis: a cell
// is flagged when a flagged cell lies within `radius` of it. Clamped to the storage.
void widen_flags_along_axis(const Array3D<int8_t>& flags, int axis, int radius, Array3D<int8_t>& result) {
    const Vector3I size = flags.size();
    const int stride = axis == 0 ? size.y() * size.z() : axis == 1 ? size.z() : 1;
    const int cells = flags.capacity();

#pragma omp parallel for schedule(static)
    for (int cell = 0; cell < cells; ++cell) {
        const int coordinate = (cell / stride) % size[axis];
        const int lo = std::max(0, coordinate - radius) - coordinate;
        const int hi = std::min(size[axis] - 1, coordinate + radius) - coordinate;
        int8_t flagged = 0;
        for (int d = lo; d <= hi && !flagged; ++d) {
            flagged = flags(cell + d * stride);
        }
        result(cell) = flagged;
    }
}

// result = cells within `radius` of a flagged cell along every axis, that is
// in the (2 radius + 1)^3 box around it, clamped to the storage. One pass per axis.
void widen_flags(const Array3D<int8_t>& flags, int radius, Array3D<int8_t>& buffer, Array3D<int8_t>& result) {
    RECORD_TIMER;
    widen_flags_along_axis(flags, 0, radius, result);
    widen_flags_along_axis(result, 1, radius, buffer);
    widen_flags_along_axis(buffer, 2, radius, result);
}
}   // namespace

bool EcsimFieldSystem::cover_cells(const Array3D<int8_t>& occupied) {
    RECORD_TIMER;
    assert(occupied.size() == covered_cells_.size() && "one flag per storage cell");
    ++covers_since_rebuild_;
    const int cells = occupied.capacity();
    bool uncovered = false;
#pragma omp parallel for schedule(static) reduction(|| : uncovered)
    for (int cell = 0; cell < cells; ++cell) {
        uncovered = uncovered || (occupied(cell) && !covered_cells_(cell));
    }
    if (!uncovered) {
        return false;
    }

    timer::commonTimer timerCover("cover uncovered cells");
    // Margin: doubled after a rebuild that follows the previous one within
    // frequent_rebuild_covers steps (the plasma grows), halved otherwise.
    if (covers_since_rebuild_ <= frequent_rebuild_covers) {
        cover_margin_ = std::min(2 * cover_margin_, max_cover_margin);
    } else {
        cover_margin_ = std::max(min_cover_margin, cover_margin_ / 2);
    }
    covers_since_rebuild_ = 0;

    widen_flags(occupied, cover_margin_, widen_buffer_, covered_cells_);
    int64_t covered = 0;
#pragma omp parallel for schedule(static) reduction(+ : covered)
    for (int cell = 0; cell < cells; ++cell) {
        covered += covered_cells_(cell);
    }

    if (covered > full_cover_fraction * cells) {
#pragma omp parallel for schedule(static)
        for (int cell = 0; cell < cells; ++cell) {
            covered_cells_(cell) = 1;
        }
    }

    // A cell writes the rows of nodes from one below to one above it on each
    // axis; the images of a node give rows to its owner, so images of different
    // storage nodes may flag the same row.
    widen_flags(covered_cells_, 1, widen_buffer_, node_cells_);
    const Vector3I size = domain_.size();
    std::vector<int8_t> active_rows(unknowns(), 0);

#pragma omp parallel for collapse(3) schedule(static)
    for (int i = 0; i < size.x(); ++i) {
        for (int j = 0; j < size.y(); ++j) {
            for (int k = 0; k < size.z(); ++k) {
                if (!node_cells_(i, j, k)) {
                    continue;
                }

                for (int d = 0; d < 3; ++d) {
                    const int unknown = unknown_index[domain_.vind(i, j, k, d)];
                    if (unknown >= 0) {
#pragma omp atomic write
                        active_rows[unknown] = 1;
                    }
                }
            }
        }
    }
    timerCover.finish();

    build_response(active_rows);
    return true;
}

void EcsimFieldSystem::build_response(const std::vector<int8_t>& active_rows) {
    RECORD_TIMER;
    L = ecsim_response::response_pattern(domain_, periodic_, unknown_index, storage_index, active_rows, &IM);
    response_layout = ecsim_response::response_layout(L, domain_, unknown_index, storage_index);

    // Nonzero I-M entries by their positions in L: both rows are sorted, and the
    // columns of an I-M row are a subset of the columns of the L row.
    const int n = unknowns();
    cuts.clear();
    touched_.clear();  // response_pattern initializes all values to zero
    im_start_ = SmartPtr<int>(n + 1);
    im_start_[0] = 0;

#pragma omp parallel for schedule(dynamic, 1024)
    for (int row = 0; row < n; ++row) {
        int nonzero = 0;
        for (Operator::InnerIterator it(IM, row); it; ++it) {
            nonzero += it.value() != 0.0;
        }
        im_start_[row + 1] = nonzero;
    }

    timer::commonTimer timerOffsets("I-M row offsets");
    for (int row = 0; row < n; ++row) {
        im_start_[row + 1] += im_start_[row];
    }
    timerOffsets.finish();

    im_position_ = SmartPtr<int>(im_start_[n]);
    im_value_ = SmartPtr<double>(im_start_[n]);
    const VectorView<const int> columns(L.innerIndexPtr(), L.nonZeros());

#pragma omp parallel for schedule(dynamic, 1024)
    for (int row = 0; row < n; ++row) {
        int p = L.outerIndexPtr()[row];
        int k = im_start_[row];
        for (Operator::InnerIterator it(IM, row); it; ++it) {
            while (columns[p] != it.col()) {
                ++p;
                assert(p < L.outerIndexPtr()[row + 1] && "the pattern of L contains I-M");
            }
            if (it.value() != 0.0) {
                im_position_[k] = p;
                im_value_[k] = it.value();
                ++k;
            }
        }
    }
}

void EcsimFieldSystem::reduce_response() {
    RECORD_TIMER;
    const int ranks = Mpi::num_procs();
    const int rank = Mpi::proc_rank();
    if (ranks == 1) {
        return;
    }
    const int* outer = L.outerIndexPtr();
    if (cuts.empty()) {
        cuts.resize(ranks + 1);
        cuts.back() = unknowns();
        for (int r = 1; r < ranks; ++r) {
            const int target = int64_t(L.nonZeros()) * r / ranks;
            cuts[r] = std::lower_bound(outer, outer + unknowns(), target) - outer;
        }
    }

    // CSR columns are identical on every rank. Exchange row numbers first,
    // then only the corresponding values. Keep self contributions in place.
    std::vector<int> rows, send_start(ranks + 1), recv_start(ranks + 1);
    std::vector<int> send_count(ranks), recv_count(ranks);
    for (int r = 0; r < ranks; ++r) {
        if (r != rank) {
            for (int i = cuts[r]; i < cuts[r + 1]; ++i) {
                if (touched_[i]) {
                    rows.push_back(i);
                }
            }
        }
        send_start[r + 1] = rows.size();
        send_count[r] = send_start[r + 1] - send_start[r];
    }
    MPI_Alltoall(send_count.data(), 1, MPI_INT, recv_count.data(), 1, MPI_INT, MPI_COMM_WORLD);
    for (int r = 0; r < ranks; ++r) {
        recv_start[r + 1] = recv_start[r] + recv_count[r];
    }
    std::vector<int> incoming(recv_start.back());
    MPI_Alltoallv(rows.data(), send_count.data(), send_start.data(), MPI_INT,
                  incoming.data(), recv_count.data(), recv_start.data(), MPI_INT, MPI_COMM_WORLD);

    auto offsets = [outer](const std::vector<int>& ids, const std::vector<int>& starts,
                           std::vector<int>& counts, std::vector<int>& displs) {
        std::vector<int> pos(ids.size() + 1);
        for (int i = 0; i < std::ssize(ids); ++i) {
            const int row = ids[i];
            const int len = outer[row + 1] - outer[row];
            if (pos[i] > std::numeric_limits<int>::max() - len) {
                throw std::overflow_error("MPI response exceeds Alltoallv count range");
            }
            pos[i + 1] = pos[i] + len;
        }
        for (int r = 0; r < std::ssize(counts); ++r) {
            displs[r] = pos[starts[r]];
            counts[r] = pos[starts[r + 1]] - displs[r];
        }
        return pos;
    };
    std::vector<int> send_disp(ranks), recv_disp(ranks);
    const auto src = offsets(rows, send_start, send_count, send_disp);
    const auto dst = offsets(incoming, recv_start, recv_count, recv_disp);
    packed_.resize(src.back());
    received_.resize(dst.back());
    double* values = L.valuePtr();
#pragma omp parallel for schedule(static)
    for (int i = 0; i < std::ssize(rows); ++i) {
        std::copy_n(values + outer[rows[i]], src[i + 1] - src[i], packed_.data() + src[i]);
    }
    MPI_Alltoallv(packed_.data(), send_count.data(), send_disp.data(), MPI_DOUBLE,
                  received_.data(), recv_count.data(), recv_disp.data(), MPI_DOUBLE, MPI_COMM_WORLD);

    // Within a sender rows are unique. Different senders may share a row,
    // so finish each sender before accumulating the next.
#pragma omp parallel
    {
        for (int r = 0; r < ranks; ++r) {
            if (recv_count[r] == 0) {
                continue;
            }
#pragma omp for schedule(static)
            for (int i = recv_start[r]; i < recv_start[r + 1]; ++i) {
                const int row = incoming[i];
                assert(cuts[rank] <= row && row < cuts[rank + 1]);
                touched_[row] = 1;
                double* target = values + outer[row];
                for (int j = dst[i]; j < dst[i + 1]; ++j) {
                    target[j - dst[i]] += received_[j];
                }
            }
        }
    }
}

Field3d EcsimFieldSystem::apply_response(const Field3d& external) const {
    if (cuts.empty()) {
        return L * restrict(external);
    }
    const Field3d x = restrict(external);
    Field3d y(unknowns());
    const int rank = Mpi::proc_rank();
    std::vector<int> counts(cuts.size() - 1);
    for (int r = 0; r < std::ssize(counts); ++r) {
        counts[r] = cuts[r + 1] - cuts[r];
    }
#pragma omp parallel for schedule(static)
    for (int row = cuts[rank]; row < cuts[rank + 1]; ++row) {
        double sum = 0;
        for (Operator::InnerIterator it(L, row); it; ++it) {
            sum += it.value() * x[it.col()];
        }
        y[row] = sum;
    }
    MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DOUBLE, y.data().data(), counts.data(), cuts.data(), MPI_DOUBLE, MPI_COMM_WORLD);
    return y;
}

unsigned char* EcsimFieldSystem::zero_response(bool distribute) {
    if (distribute && Mpi::num_procs() > 1) {
        RECORD_TIMER;
        // Includes received rows and local deposits sent to other ranks.
        // On a rebuild the new pattern is already zero.
        if (touched_.empty()) {
            touched_.resize(unknowns());
        } else {
            const int* outer = L.outerIndexPtr();
#pragma omp parallel for schedule(dynamic, 4096)
            for (int i = 0; i < unknowns(); ++i) {
                if (touched_[i]) {
                    std::fill(L.valuePtr() + outer[i], L.valuePtr() + outer[i + 1], 0.0);
                    touched_[i] = 0;
                }
            }
        }
        return touched_.data();
    }
    const int entries = L.nonZeros();
    RECORD_TIMER_PARAMS(int64_t(entries) * int64_t(sizeof(double)), timer::MeasureUnit::byte);
    const VectorView<double> values(L.valuePtr(), entries);

#pragma omp parallel for schedule(static)
    for (int i = 0; i < entries; ++i) {
        values[i] = 0.0;
    }
    return nullptr;
}

// An entry of I-M+L is kept when I-M has it or its response exceeds
// LMAT_VALUE_TOLERANCE, as the per-step assembly kept before the fixed pattern.
// Rows are counted and filled in chunks taken dynamically: a row with plasma
// response keeps up to 123 entries, a vacuum row only its compact I-M row, so
// equal row ranges per thread are unbalanced when the plasma occupies part of
// the box.
const Operator& EcsimFieldSystem::predictor_matrix() {
    RECORD_TIMER;
    constexpr int chunk_rows = 2048;
    const int n = unknowns();
    assert(L.rows() == n && im_start_[n] <= L.nonZeros() && "L must keep its fixed pattern");

    const VectorView<const int> outer(L.outerIndexPtr(), n + 1);
    const VectorView<const int> columns(L.innerIndexPtr(), L.nonZeros());
    const VectorView<const double> response(L.valuePtr(), L.nonZeros());
    const VectorView<const int> im_start(im_start_.get(), n + 1);
    const VectorView<const int> im_position(im_position_.get(), im_start[n]);
    const VectorView<const double> im_value(im_value_.get(), im_start[n]);

    if (predictor_.rows() != n) {
        predictor_.resize(n, n);
    }

    const VectorView<int> starts(predictor_.outerIndexPtr(), n + 1);
    const int first = cuts.empty() ? 0 : cuts[Mpi::proc_rank()];
    const int last = cuts.empty() ? n : cuts[Mpi::proc_rank() + 1];
    const int chunks = (last - first + chunk_rows - 1) / chunk_rows;
    if (chunk_offsets_.size != chunks + 1) {
        chunk_offsets_ = SmartPtr<int>(chunks + 1);
    }
    const VectorView<int> chunk_offsets(chunk_offsets_.get(), chunks + 1);

    // Kept entries: the response entries above the tolerance and the I-M
    // entries whose response is below it. starts[row + 1] holds the count up to
    // the end of the row within its chunk; the chunk offset is added on filling.
    timer::commonTimer timerCount("count kept entries");
#pragma omp parallel for schedule(dynamic, 1)
    for (int chunk = 0; chunk < chunks; ++chunk) {
        const int begin = first + chunk * chunk_rows;
        const int end = std::min(last, begin + chunk_rows);
        int kept = 0;

        for (int row = begin; row < end; ++row) {
            for (int p = outer[row]; p < outer[row + 1]; ++p) {
                kept += std::abs(response[p]) > LMAT_VALUE_TOLERANCE;
            }
            for (int k = im_start[row]; k < im_start[row + 1]; ++k) {
                kept += std::abs(response[im_position[k]]) <= LMAT_VALUE_TOLERANCE;
            }
            starts[row + 1] = kept;
        }
        chunk_offsets[chunk + 1] = kept;
    }
    timerCount.finish();

    chunk_offsets[0] = 0;
    for (int chunk = 0; chunk < chunks; ++chunk) {
        chunk_offsets[chunk + 1] += chunk_offsets[chunk];
    }
    // Keep global row numbering for the halo map, with empty remote rows.
    std::fill_n(predictor_.outerIndexPtr(), first + 1, 0);
    std::fill_n(predictor_.outerIndexPtr() + last + 1, n - last, chunk_offsets[chunks]);

    timer::commonTimer timerResize("predictor_.resizeNonZeros(...)");
    predictor_.resizeNonZeros(chunk_offsets[chunks]);
    timerResize.finish();

    // The I-M entries of a row come in the order of its L entries.
    const VectorView<int> kept_columns(predictor_.innerIndexPtr(), chunk_offsets[chunks]);
    const VectorView<double> values(predictor_.valuePtr(), chunk_offsets[chunks]);

    timer::commonTimer timerFill("fill kept entries");
#pragma omp parallel for schedule(dynamic, 1)
    for (int chunk = 0; chunk < chunks; ++chunk) {
        const int begin = first + chunk * chunk_rows;
        const int end = std::min(last, begin + chunk_rows);
        const int offset = chunk_offsets[chunk];
        int q = offset;
        int k = im_start[begin];

        for (int row = begin; row < end; ++row) {
            starts[row + 1] += offset;
            for (int p = outer[row]; p < outer[row + 1]; ++p) {
                const bool in_im = k < im_start[row + 1] && im_position[k] == p;
                if (in_im || std::abs(response[p]) > LMAT_VALUE_TOLERANCE) {
                    kept_columns[q] = columns[p];
                    values[q] = in_im ? im_value[k] + response[p] : response[p];
                    ++q;
                }
                k += in_im;
            }
            assert(q == starts[row + 1] && "fill matches count");
        }
    }
    timerFill.finish();
    return predictor_;
}

Field3d EcsimFieldSystem::restrict(const Field3d& field) const {
    RECORD_TIMER;
    Field3d result(unknowns());

#pragma omp parallel for schedule(static)
    for (int u = 0; u < unknowns(); ++u) {
        result[u] = field[storage_index[u]];
    }
    return result;
}

Field3d EcsimFieldSystem::restrict_rhs(const Field3d& rhs) const {
    RECORD_TIMER;
    Field3d result = restrict(rhs);
    if (fixed_columns_.nonZeros() > 0) {
        result -= fixed_columns_ * rhs;
    }
    return result;
}

void EcsimFieldSystem::prolong(const Field3d& unknowns, const Field3d& fixed, Field3d& field) const {
    RECORD_TIMER;
#pragma omp parallel for schedule(static)
    for (int s = 0; s < std::ssize(unknown_index); ++s) {
        field[s] = unknown_index[s] >= 0 ? unknowns[unknown_index[s]] : fixed[s];
    }
}

void EcsimFieldSystem::prolong(const Field3d& unknowns, Field3d& field) const {
    RECORD_TIMER;
#pragma omp parallel for schedule(static)
    for (int s = 0; s < std::ssize(unknown_index); ++s) {
        field[s] = unknown_index[s] >= 0 ? unknowns[unknown_index[s]] : 0.0;
    }
}
