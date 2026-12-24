#include "field_system.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "include/config.h"
#include "runtime/profiler.h"
#include "simulation/ecsim/response/response.h"
#include "utils/memory.h"
#include "utils/mpi_comm.h"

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

void widen_flags(const Array3D<int8_t>& flags, int radius, Array3D<int8_t>& buffer, Array3D<int8_t>& result) {
    RECORD_TIMER;
    widen_flags_along_axis(flags, 0, radius, result);
    widen_flags_along_axis(result, 1, radius, buffer);
    widen_flags_along_axis(buffer, 2, radius, result);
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
    M.makeCompressed();
    Operator storage_IM = identity - M;
    storage_IM.makeCompressed();

    const std::vector<ElectricDirichletEntry>& dirichlet = boundaries.electric_dirichlet(domain);
    impose_dirichlet_rows(storage_IM, dirichlet);
    std::vector<char> prescribed(n, 0);
    for (const ElectricDirichletEntry& entry : dirichlet) {
        prescribed[entry.row] = 1;
    }

    // Enumerate owner unknowns grouped by 3D rank box (same DomainDecomp as
    // Array3DMpi), so every rank owns a contiguous row slice aligned with its
    // particles. On 1 rank this produces the exact standard (i, j, k, d) order.
    const Mpi::DomainDecomp decomp(domain.size());
    std::vector<int> owner(n);
    unknown_index.assign(n, -1);
    storage_index.clear();
    cuts.resize(decomp.nprocs + 1);
    cuts[0] = 0;

    for (int r = 0; r < decomp.nprocs; ++r) {
        const auto [lo, hi] = decomp.box_of(r);
        for (int i = lo.x(); i < hi.x(); ++i) {
            for (int j = lo.y(); j < hi.y(); ++j) {
                for (int k = lo.z(); k < hi.z(); ++k) {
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
        cuts[r + 1] = std::ssize(storage_index);
    }

    // A separate pass: periodic images inherit the unknown of their owner.
    for (int s = 0; s < n; ++s) {
        unknown_index[s] = unknown_index[owner[s]];
    }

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

    im_layout_.reset();
    predictor_layout_.reset();
    bound_predictor_ = nullptr;
    predictor_version_ = 0;
    bound_predictor_version_ = 0;

    domain_ = domain;
    periodic_ = {boundaries.is_periodic(0), boundaries.is_periodic(1), boundaries.is_periodic(2)};
    covered_cells_.resize(domain.size());
    node_cells_.resize(domain.size());
    widen_buffer_.resize(domain.size());

    cover_margin_ = min_cover_margin;
    covers_since_rebuild_ = frequent_rebuild_covers;
    build_response(std::vector<int8_t>(unknowns(), 0));
}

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

void EcsimFieldSystem::build_skin_exchange_plan(const std::vector<int8_t>& active_rows) {
    skin_ = ResponseSkinPlan{};
    const int ranks = Mpi::num_procs();
    const int rank = Mpi::proc_rank();
    if (ranks <= 1) {
        return;
    }

    const Mpi::DomainDecomp decomp(domain_.size());
    const Vector3I size = domain_.size();
    const Vector3I lo = decomp.local_begin;
    const Vector3I hi = decomp.local_end;

    // A particle in this rank's 3D box [lo, hi) can only deposit into nodes in
    // [lo - 1, hi] (inclusive). Collect all active rows in that box whose owner
    // is another rank (covers both 1-cell rank halo faces and periodic ghost images).
    const int i0 = std::max(0, lo.x() - 1), i1 = std::min(size.x() - 1, hi.x());
    const int j0 = std::max(0, lo.y() - 1), j1 = std::min(size.y() - 1, hi.y());
    const int k0 = std::max(0, lo.z() - 1), k1 = std::min(size.z() - 1, hi.z());

    const int my_begin = cuts[rank];
    const int my_end = cuts[rank + 1];
    std::vector<int> remote_rows;
    for (int i = i0; i <= i1; ++i) {
        for (int j = j0; j <= j1; ++j) {
            for (int k = k0; k <= k1; ++k) {
                for (int d = 0; d < 3; ++d) {
                    const int row = unknown_index[domain_.vind(i, j, k, d)];
                    if (row >= 0 && active_rows[row] && (row < my_begin || row >= my_end)) {
                        remote_rows.push_back(row);
                    }
                }
            }
        }
    }
    std::sort(remote_rows.begin(), remote_rows.end());
    remote_rows.erase(std::unique(remote_rows.begin(), remote_rows.end()), remote_rows.end());

    // Group remote skin rows by destination owner rank (already sorted by row == by rank!).
    std::vector<int> send_row_start(ranks + 1, 0);
    std::vector<int> send_row_count(ranks, 0);
    std::vector<int> recv_row_count(ranks, 0);
    int r_cursor = 0;
    for (int row : remote_rows) {
        while (r_cursor + 1 < ranks && row >= cuts[r_cursor + 1]) {
            ++r_cursor;
        }
        assert(r_cursor != rank && cuts[r_cursor] <= row && row < cuts[r_cursor + 1]);
        ++send_row_count[r_cursor];
    }
    for (int r = 0; r < ranks; ++r) {
        send_row_start[r + 1] = send_row_start[r] + send_row_count[r];
    }

    MPI_Alltoall(send_row_count.data(), 1, MPI_INT, recv_row_count.data(), 1, MPI_INT, MPI_COMM_WORLD);
    skin_.recv_start.assign(ranks + 1, 0);
    for (int r = 0; r < ranks; ++r) {
        skin_.recv_start[r + 1] = skin_.recv_start[r] + recv_row_count[r];
    }
    skin_.recv_rows.resize(static_cast<size_t>(skin_.recv_start.back()));
    MPI_Alltoallv(remote_rows.data(), send_row_count.data(), send_row_start.data(), MPI_INT, skin_.recv_rows.data(),
                  recv_row_count.data(), skin_.recv_start.data(), MPI_INT, MPI_COMM_WORLD);

    skin_.send_rows = std::move(remote_rows);
    const int* outer = L.outerIndexPtr();

    auto build_value_offsets = [outer, ranks](const std::vector<int>& ids, const std::vector<int>& starts,
                                              std::vector<int>& row_pos, std::vector<int>& counts,
                                              std::vector<int>& displs) {
        row_pos.resize(ids.size() + 1);
        row_pos[0] = 0;
        for (int i = 0; i < std::ssize(ids); ++i) {
            const int row = ids[i];
            const int len = outer[row + 1] - outer[row];
            if (row_pos[i] > std::numeric_limits<int>::max() - len) {
                throw std::overflow_error("MPI response skin exceeds Alltoallv count range");
            }
            row_pos[i + 1] = row_pos[i] + len;
        }
        counts.resize(ranks);
        displs.resize(ranks);
        for (int r = 0; r < ranks; ++r) {
            displs[r] = row_pos[starts[r]];
            counts[r] = row_pos[starts[r + 1]] - displs[r];
        }
    };

    build_value_offsets(skin_.send_rows, send_row_start, skin_.send_row_pos, skin_.send_counts, skin_.send_displs);
    build_value_offsets(skin_.recv_rows, skin_.recv_start, skin_.recv_row_pos, skin_.recv_counts, skin_.recv_displs);
    skin_.send_buf.resize(static_cast<size_t>(skin_.send_row_pos.back()));
    skin_.recv_buf.resize(static_cast<size_t>(skin_.recv_row_pos.back()));
}

void EcsimFieldSystem::build_response(const std::vector<int8_t>& active_rows) {
    RECORD_TIMER;
    L = ecsim_response::response_pattern(domain_, periodic_, unknown_index, storage_index, active_rows, &IM);
    response_layout = ecsim_response::response_layout(L, domain_, unknown_index, storage_index);

    // Precompute the 1-cell skin exchange plan and invalidate cached predictor halo layout.
    build_skin_exchange_plan(active_rows);
    predictor_layout_.reset();
    bound_predictor_ = nullptr;

    const int n = unknowns();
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

void EcsimFieldSystem::zero_response() {
    RECORD_TIMER;
    const int rank = Mpi::proc_rank();
    const int* outer = L.outerIndexPtr();
    double* values = L.valuePtr();
    const int begin = outer[cuts[rank]];
    const int end = outer[cuts[rank + 1]];

#pragma omp parallel for schedule(static) if (end - begin >= 16384)
    for (int i = begin; i < end; ++i) {
        values[i] = 0.0;
    }

    // Clear the thin remote skin rows written by this rank's boundary particles.
    const int nskin = static_cast<int>(skin_.send_rows.size());
#pragma omp parallel for schedule(static) if (nskin >= 256)
    for (int i = 0; i < nskin; ++i) {
        const int row = skin_.send_rows[i];
        std::fill(values + outer[row], values + outer[row + 1], 0.0);
    }
}

void EcsimFieldSystem::reduce_response() {
    RECORD_TIMER;
    const int ranks = Mpi::num_procs();
    if (ranks <= 1) {
        return;
    }
    const int* outer = L.outerIndexPtr();
    double* values = L.valuePtr();

    const int nsend = static_cast<int>(skin_.send_rows.size());
#pragma omp parallel for schedule(static) if (nsend >= 256)
    for (int i = 0; i < nsend; ++i) {
        const int row = skin_.send_rows[i];
        std::copy_n(values + outer[row], skin_.send_row_pos[i + 1] - skin_.send_row_pos[i],
                    skin_.send_buf.data() + skin_.send_row_pos[i]);
    }

    MPI_Alltoallv(skin_.send_buf.data(), skin_.send_counts.data(), skin_.send_displs.data(), MPI_DOUBLE,
                  skin_.recv_buf.data(), skin_.recv_counts.data(), skin_.recv_displs.data(), MPI_DOUBLE,
                  MPI_COMM_WORLD);

    // Within one sender rows are unique; finish each sender before the next.
#pragma omp parallel if (skin_.recv_rows.size() >= 256)
    {
        for (int r = 0; r < ranks; ++r) {
            const int r_begin = skin_.recv_start[r];
            const int r_end = skin_.recv_start[r + 1];
            if (r_begin == r_end) {
                continue;
            }
#pragma omp for schedule(static)
            for (int i = r_begin; i < r_end; ++i) {
                const int row = skin_.recv_rows[i];
                double* __restrict__ target = values + outer[row];
                const int p0 = skin_.recv_row_pos[i];
                const int len = skin_.recv_row_pos[i + 1] - p0;
                const double* __restrict__ src = skin_.recv_buf.data() + p0;
#pragma omp simd
                for (int j = 0; j < len; ++j) {
                    target[j] += src[j];
                }
            }
        }
    }
}

Field3d EcsimFieldSystem::apply_response(const Field3d& external) const {
    const Field3d x = restrict(external);
    const int ranks = Mpi::num_procs();
    const int rank = Mpi::proc_rank();
    Field3d y(unknowns());
    const int first = cuts[rank];
    const int last = cuts[rank + 1];
#pragma omp parallel for schedule(static)
    for (int row = first; row < last; ++row) {
        double sum = 0.0;
        for (Operator::InnerIterator it(L, row); it; ++it) {
            sum += it.value() * x[it.col()];
        }
        y[row] = sum;
    }
    if (ranks > 1) {
        std::vector<int> counts(ranks);
        for (int r = 0; r < ranks; ++r) {
            counts[r] = cuts[r + 1] - cuts[r];
        }
        MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DOUBLE, y.data().data(), counts.data(), cuts.data(), MPI_DOUBLE,
                       MPI_COMM_WORLD);
    }
    return y;
}

Field3d EcsimFieldSystem::apply_M(const Field3d& field) const {
    RECORD_TIMER;
    const int rows = M.rows();
    Field3d result(field.sizes(), field.nd());
    const int* outer = M.outerIndexPtr();
    const int* inner = M.innerIndexPtr();
    const double* vals = M.valuePtr();
    const double* x = field.data().data();
    double* y = result.data().data();
#pragma omp parallel for schedule(static)
    for (int row = 0; row < rows; ++row) {
        double sum = 0.0;
        const int b = outer[row];
        const int e = outer[row + 1];
        for (int j = b; j < e; ++j) {
            sum += vals[j] * x[inner[j]];
        }
        y[row] = sum;
    }
    return result;
}

Field3d EcsimFieldSystem::fused_endpoint_rhs(const Field3d& E, const Field3d& curlB, const Field3d& J,
                                             double dt) const {
    RECORD_TIMER;
    const int rows = M.rows();
    Field3d result(E.sizes(), E.nd());
    const int* __restrict__ outer = M.outerIndexPtr();
    const int* __restrict__ inner = M.innerIndexPtr();
    const double* __restrict__ vals = M.valuePtr();
    const double* __restrict__ e_ptr = E.data().data();
    const double* __restrict__ cb_ptr = curlB.data().data();
    const double* __restrict__ j_ptr = J.data().data();
    double* __restrict__ y = result.data().data();
#pragma omp parallel for schedule(static)
    for (int row = 0; row < rows; ++row) {
        double me = 0.0;
        const int b = outer[row];
        const int e = outer[row + 1];
        for (int k = b; k < e; ++k) {
            me += vals[k] * e_ptr[inner[k]];
        }
        y[row] = e_ptr[row] + dt * (cb_ptr[row] - j_ptr[row]) + me;
    }
    return result;
}

double EcsimFieldSystem::solve_maxwell(const Field3d& rhs, Field3d& solution) {
    return solve_field_system(IM, rhs, solution, cuts, &im_layout_, false);
}

double EcsimFieldSystem::solve_predictor(const Operator& A, const Field3d& rhs, Field3d& solution) {
    if (!predictor_layout_) {
        predictor_layout_ = make_matrix_layout(L, cuts);
        bound_predictor_ = nullptr;
    }
    // Rebind local inner/float_values only when predictor_ was newly assembled.
    const bool need_rebind = (&A != bound_predictor_) || (predictor_version_ != bound_predictor_version_);
    bound_predictor_ = &A;
    bound_predictor_version_ = predictor_version_;
    return solve_field_system(A, rhs, solution, cuts, &predictor_layout_, need_rebind);
}

const Operator& EcsimFieldSystem::predictor_matrix() {
    RECORD_TIMER;
    const int n = unknowns();
    constexpr int chunk_rows = 2048;

    const VectorView<const int> l_starts(L.outerIndexPtr(), n + 1);
    const VectorView<const int> l_columns(L.innerIndexPtr(), L.nonZeros());
    const VectorView<const double> l_values(L.valuePtr(), L.nonZeros());
    const VectorView<const int> im_start(im_start_.get(), n + 1);
    const VectorView<const int> im_position(im_position_.get(), im_start[n]);
    const VectorView<const double> im_value(im_value_.get(), im_start[n]);

    if (predictor_.rows() != n || predictor_.cols() != n) {
        predictor_.resize(n, n);
    }

    const VectorView<int> starts(predictor_.outerIndexPtr(), n + 1);
    const int rank = Mpi::proc_rank();
    const int first = cuts[rank];
    const int last = cuts[rank + 1];
    const int chunks = (last - first + chunk_rows - 1) / chunk_rows;
    if (chunk_offsets_.size != chunks + 1) {
        chunk_offsets_ = SmartPtr<int>(chunks + 1);
    }
    const VectorView<int> chunk_offsets(chunk_offsets_.get(), chunks + 1);
    chunk_offsets[0] = 0;

    timer::commonTimer timerCount("count kept entries");
#pragma omp parallel for schedule(dynamic, 1)
    for (int chunk = 0; chunk < chunks; ++chunk) {
        const int begin = first + chunk * chunk_rows;
        const int end = std::min(last, begin + chunk_rows);
        int kept = 0;

        for (int row = begin; row < end; ++row) {
            int k = im_start[row];
            const int k_end = im_start[row + 1];
            for (int p = l_starts[row]; p < l_starts[row + 1]; ++p) {
                const bool in_im = k < k_end && im_position[k] == p;
                if (in_im) {
                    ++k;
                }
                if (in_im || std::abs(l_values[p]) > LMAT_VALUE_TOLERANCE) {
                    ++kept;
                }
            }
            starts[row + 1] = kept;
        }
        chunk_offsets[chunk + 1] = kept;
    }
    timerCount.finish();

    for (int chunk = 0; chunk < chunks; ++chunk) {
        chunk_offsets[chunk + 1] += chunk_offsets[chunk];
    }
    std::fill_n(predictor_.outerIndexPtr(), first + 1, 0);
    std::fill_n(predictor_.outerIndexPtr() + last + 1, n - last, chunk_offsets[chunks]);

    timer::commonTimer timerResize("predictor_.resizeNonZeros(...)");
    predictor_.resizeNonZeros(chunk_offsets[chunks]);
    timerResize.finish();

    const VectorView<int> columns(predictor_.innerIndexPtr(), predictor_.nonZeros());
    const VectorView<double> values(predictor_.valuePtr(), predictor_.nonZeros());

    timer::commonTimer timerFill("fill kept entries");
#pragma omp parallel for schedule(dynamic, 1)
    for (int chunk = 0; chunk < chunks; ++chunk) {
        const int begin = first + chunk * chunk_rows;
        const int end = std::min(last, begin + chunk_rows);
        const int offset = chunk_offsets[chunk];
        int q = offset;
        int k = im_start[begin];

        for (int row = begin; row < end; ++row) {
            const int k_end = im_start[row + 1];
            for (int p = l_starts[row]; p < l_starts[row + 1]; ++p) {
                if (k < k_end && im_position[k] == p) {
                    columns[q] = l_columns[p];
                    values[q] = im_value[k] + l_values[p];
                    ++k;
                    ++q;
                } else if (std::abs(l_values[p]) > LMAT_VALUE_TOLERANCE) {
                    columns[q] = l_columns[p];
                    values[q] = l_values[p];
                    ++q;
                }
            }
            starts[row + 1] += offset;
        }
    }
    timerFill.finish();

    ++predictor_version_;
    return predictor_;
}

Field3d EcsimFieldSystem::restrict(const Field3d& field) const {
    RECORD_TIMER;
    Field3d result(unknowns());
    const int count = unknowns();
#pragma omp parallel for schedule(static)
    for (int row = 0; row < count; ++row) {
        result[row] = field[storage_index[row]];
    }
    return result;
}

Field3d EcsimFieldSystem::restrict_rhs(const Field3d& rhs) const {
    RECORD_TIMER;
    Field3d result = restrict(rhs);
    if (fixed_columns_.nonZeros() != 0) {
        result -= fixed_columns_ * rhs;
    }
    return result;
}

void EcsimFieldSystem::prolong(const Field3d& values, const Field3d& fixed, Field3d& field) const {
    RECORD_TIMER;
    const int total = 3 * domain_.total_size();
#pragma omp parallel for schedule(static)
    for (int s = 0; s < total; ++s) {
        const int row = unknown_index[s];
        field[s] = row >= 0 ? values[row] : fixed[s];
    }
}

void EcsimFieldSystem::prolong(const Field3d& values, Field3d& field) const {
    RECORD_TIMER;
    const int total = 3 * domain_.total_size();
#pragma omp parallel for schedule(static)
    for (int s = 0; s < total; ++s) {
        const int row = unknown_index[s];
        field[s] = row >= 0 ? values[row] : 0.0;
    }
}
