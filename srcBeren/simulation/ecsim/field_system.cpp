#include "field_system.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>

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

int EcsimFieldSystem::to_local_flat(int global_s) const noexcept {
    if (!halo_.use_local_storage()) {
        return global_s;
    }
    const std::array<int, 4> c = domain_.grid.pos_vind_range(global_s);
    const int li = c[0] - local_origin_.x();
    const int lj = c[1] - local_origin_.y();
    const int lk = c[2] - local_origin_.z();
    assert(li >= 0 && li < local_alloc_size_.x());
    assert(lj >= 0 && lj < local_alloc_size_.y());
    assert(lk >= 0 && lk < local_alloc_size_.z());
    return c[3] + 3 * ((li * local_alloc_size_.y() + lj) * local_alloc_size_.z() + lk);
}

void EcsimFieldSystem::allocate_field(Field3d& field, int nd) const {
    if (halo_.use_local_storage()) {
        field.resize_local(domain_.size(), halo_.pad_lo(), halo_.pad_hi(), nd);
    } else {
        field.resize(domain_.size(), nd);
    }
}

void EcsimFieldSystem::exchange_halo(Field3d& field) const {
    halo_.exchange_halo(field.data().data(), field.origin(), field.alloc_size(), field.nd());
}

void EcsimFieldSystem::exchange_add_current(Field3d& field) const {
    halo_.exchange_add_current(field.data().data(), field.origin(), field.alloc_size(), field.nd());
}

void EcsimFieldSystem::gather_field(const Field3d& local, Field3d& global) const {
    if (global.sizes() != domain_.size() || global.nd() != local.nd() || global.is_local()) {
        global.resize(domain_.size(), local.nd());
    }
    halo_.gather_to_global(local.data().data(), local.origin(), local.alloc_size(), global.data().data(), local.nd());
}

void EcsimFieldSystem::init(const MaxwellStencils& stencils, const Domain& domain, double dt,
                            const FieldBoundaryConditions& boundaries) {
    RECORD_TIMER;
    const Grid& grid = domain.grid;
    const int n = 3 * domain.total_size();
    const int nprocs = Mpi::num_procs();
    const int rank = Mpi::proc_rank();

    domain_ = domain;
    periodic_ = {boundaries.is_periodic(0), boundaries.is_periodic(1), boundaries.is_periodic(2)};
    halo_.init(domain.size(), periodic_, GHOST_CELLS);
    local_origin_ = halo_.use_local_storage() ? halo_.pad_lo() : Vector3I(0, 0, 0);
    local_alloc_size_ = halo_.use_local_storage() ? (halo_.pad_hi() - halo_.pad_lo()) : domain.size();
    const int local_field_dofs = 3 * local_alloc_size_.prod();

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
    const Mpi::DomainDecomp& decomp = halo_.decomp();
    std::vector<int> owner(n);
    unknown_index.assign(n, -1);
    storage_index.clear();
    cuts.resize(nprocs + 1);
    cuts[0] = 0;

    for (int r = 0; r < nprocs; ++r) {
        const std::pair<Vector3I, Vector3I> box = decomp.box_of(r);
        const Vector3I lo = box.first;
        const Vector3I hi = box.second;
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

    local_begin_ = cuts[rank];
    local_n_ = cuts[rank + 1] - local_begin_;

    local_storage_of_owned_unknown_.resize(static_cast<size_t>(local_n_));
    for (int lr = 0; lr < local_n_; ++lr) {
        local_storage_of_owned_unknown_[lr] = to_local_flat(storage_index[local_begin_ + lr]);
    }

    // Build IM and fixed_columns_ ONLY for this rank's owned rows [local_begin_, local_begin_ + local_n_).
    // fixed_columns_ column indices are stored in local flat Field3d layout.
    std::vector<Trip> trips;
    std::vector<Trip> fixed;
    trips.reserve(static_cast<size_t>(storage_IM.nonZeros()) / static_cast<size_t>(nprocs) + 1024);
    for (int lr = 0; lr < local_n_; ++lr) {
        const int global_row = local_begin_ + lr;
        for (Operator::InnerIterator it(storage_IM, storage_index[global_row]); it; ++it) {
            if (unknown_index[it.col()] >= 0) {
                trips.emplace_back(lr, unknown_index[it.col()], it.value());
            } else {
                fixed.emplace_back(lr, to_local_flat(it.col()), it.value());
            }
        }
    }

    IM.resize(local_n_, unknowns());
    IM.setFromTriplets(trips.begin(), trips.end());
    IM.makeCompressed();

    fixed_columns_.resize(local_n_, local_field_dofs);
    fixed_columns_.setFromTriplets(fixed.begin(), fixed.end());
    fixed_columns_.makeCompressed();

    im_layout_.reset();
    predictor_layout_.reset();
    bound_predictor_ = nullptr;
    predictor_version_ = 0;
    bound_predictor_version_ = 0;

    // Extract owned physical storage DOF rows of curlB, curlE, and M with local
    // flat column indices. On split periodic axes we exclude periodic ghost bands
    // (their values are copied from their periodic owners by halo_.exchange_halo)
    // so every stencil column lies strictly inside [local_origin_, local_origin_ + local_alloc_size_).
    Vector3I row_lo = halo_.lo();
    Vector3I row_hi = halo_.hi();
    if (halo_.use_local_storage()) {
        const Vector3I size = domain.size();
        for (int a = 0; a < 3; ++a) {
            if (periodic_[a] && decomp.procs[a] > 1) {
                row_lo[a] = std::max(row_lo[a], GHOST_CELLS);
                row_hi[a] = std::min(row_hi[a], size[a] - GHOST_CELLS - 1);
            }
        }
    }

    std::vector<int> global_rows;
    const int box_cells = std::max(0, row_hi.x() - row_lo.x()) * std::max(0, row_hi.y() - row_lo.y()) *
                          std::max(0, row_hi.z() - row_lo.z());
    global_rows.reserve(static_cast<size_t>(box_cells) * 3);
    local_storage_rows_.clear();
    local_storage_rows_.reserve(static_cast<size_t>(box_cells) * 3);
    local_row_unknown_.clear();
    local_row_unknown_.reserve(static_cast<size_t>(box_cells) * 3);
    for (int i = row_lo.x(); i < row_hi.x(); ++i) {
        for (int j = row_lo.y(); j < row_hi.y(); ++j) {
            for (int k = row_lo.z(); k < row_hi.z(); ++k) {
                for (int d = 0; d < 3; ++d) {
                    const int gs = domain.vind(i, j, k, d);
                    global_rows.push_back(gs);
                    local_storage_rows_.push_back(to_local_flat(gs));
                    local_row_unknown_.push_back(unknown_index[gs]);
                }
            }
        }
    }

    auto slice_local_rows = [this, &global_rows, local_field_dofs](const Operator& global_op) {
        const int lr_n = static_cast<int>(global_rows.size());
        Operator loc(lr_n, local_field_dofs);
        int* out_outer = loc.outerIndexPtr();
        out_outer[0] = 0;
        const int* g_outer = global_op.outerIndexPtr();
        const int* g_inner = global_op.innerIndexPtr();
        const double* g_vals = global_op.valuePtr();
        for (int lr = 0; lr < lr_n; ++lr) {
            const int s = global_rows[lr];
            out_outer[lr + 1] = out_outer[lr] + (g_outer[s + 1] - g_outer[s]);
        }
        loc.resizeNonZeros(out_outer[lr_n]);
        int* out_inner = loc.innerIndexPtr();
        double* out_vals = loc.valuePtr();
#pragma omp parallel for schedule(static)
        for (int lr = 0; lr < lr_n; ++lr) {
            const int s = global_rows[lr];
            const int begin = g_outer[s];
            const int len = g_outer[s + 1] - begin;
            const int dst = out_outer[lr];
            for (int q = 0; q < len; ++q) {
                out_inner[dst + q] = to_local_flat(g_inner[begin + q]);
                out_vals[dst + q] = g_vals[begin + q];
            }
        }
        return loc;
    };
    curlB_local_ = slice_local_rows(stencils.curlB);
    curlE_local_ = slice_local_rows(stencils.curlE);
    M_local_ = slice_local_rows(M);

    covered_cells_.resize(domain.size());
    node_cells_.resize(domain.size());
    widen_buffer_.resize(domain.size());

    cover_margin_ = min_cover_margin;
    covers_since_rebuild_ = frequent_rebuild_covers;
    build_response(std::vector<int8_t>(unknowns(), 0));
}

bool EcsimFieldSystem::update_coverage(const Species& species, Array3D<int8_t>& occupied_scratch) {
    RECORD_TIMER;
    // Fast local check: avoid scanning the global grid and calling full-grid
    // MPI_Allreduce when all local particles already lie inside covered_cells_.
    int uncovered = 0;
    for (const Species::value_type& entry : species) {
        const ParticlesArray& sp = *entry.second;
        if (sp.is_neutral()) {
            continue;
        }
        const Array3DMpi<ParticleBin>& cells = sp.cells();
        const int local_n = cells.local_size();
#pragma omp parallel for schedule(static) reduction(| : uncovered)
        for (int lc = 0; lc < local_n; ++lc) {
            if (!cells.data()[lc].empty() && !covered_cells_(cells.global_index(lc))) {
                uncovered = 1;
            }
        }
    }
    Mpi::allreduce_max(uncovered);
    if (uncovered == 0) {
        ++covers_since_rebuild_;
        return false;
    }

    if (occupied_scratch.size() != domain_.size()) {
        occupied_scratch.resize(domain_.size());
    }
    const int total_cells = occupied_scratch.capacity();
#pragma omp parallel for schedule(static)
    for (int cell = 0; cell < total_cells; ++cell) {
        occupied_scratch(cell) = 0;
    }
    for (const Species::value_type& entry : species) {
        const ParticlesArray& sp = *entry.second;
        if (sp.is_neutral()) {
            continue;
        }
        const Array3DMpi<ParticleBin>& cells = sp.cells();
        const int local_n = cells.local_size();
#pragma omp parallel for schedule(static)
        for (int lc = 0; lc < local_n; ++lc) {
            if (!cells.data()[lc].empty()) {
                occupied_scratch(cells.global_index(lc)) = 1;
            }
        }
    }
    Mpi::allreduce_max(occupied_scratch.data().data(), static_cast<int>(std::ssize(occupied_scratch.data())));
    return cover_cells(occupied_scratch);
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

void EcsimFieldSystem::build_skin_row_map(const std::vector<int8_t>& active_rows) {
    skin_ = ResponseSkinPlan{};
    const int ranks = Mpi::num_procs();

    if (ranks > 1) {
        [[maybe_unused]] const int rank = Mpi::proc_rank();
        const Mpi::DomainDecomp& decomp = halo_.decomp();
        const Vector3I size = domain_.size();
        const Vector3I lo = decomp.local_begin;
        const Vector3I hi = decomp.local_end;

        // A particle in this rank's 3D box [lo, hi) can only deposit into nodes in
        // [lo - 1, hi] (inclusive). Collect all active rows in that box whose owner
        // is another rank (covers both 1-cell rank halo faces and periodic ghost images).
        const int i0 = std::max(0, lo.x() - 1);
        const int i1 = std::min(size.x() - 1, hi.x());
        const int j0 = std::max(0, lo.y() - 1);
        const int j1 = std::min(size.y() - 1, hi.y());
        const int k0 = std::max(0, lo.z() - 1);
        const int k1 = std::min(size.z() - 1, hi.z());

        const int my_begin = local_begin_;
        const int my_end = local_begin_ + local_n_;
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

        // Group remote skin rows by destination owner rank (already sorted by row == by rank).
        skin_.send_start.assign(ranks + 1, 0);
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
            skin_.send_start[r + 1] = skin_.send_start[r] + send_row_count[r];
        }

        Mpi::alltoall(send_row_count.data(), 1, recv_row_count.data());
        skin_.recv_start.assign(ranks + 1, 0);
        for (int r = 0; r < ranks; ++r) {
            skin_.recv_start[r + 1] = skin_.recv_start[r] + recv_row_count[r];
        }
        skin_.recv_rows.resize(static_cast<size_t>(skin_.recv_start.back()));
        Mpi::alltoallv(remote_rows.data(), send_row_count.data(), skin_.send_start.data(), skin_.recv_rows.data(),
                       recv_row_count.data(), skin_.recv_start.data());
        skin_.send_rows = std::move(remote_rows);
    }

    // Build local row table for L: [0..local_n_) are owned rows, [local_n_..local_n_+skin_n_) are skin rows.
    const int skin_n = static_cast<int>(skin_.send_rows.size());
    local_rows_global_.resize(static_cast<size_t>(local_n_ + skin_n));
    for (int lr = 0; lr < local_n_; ++lr) {
        local_rows_global_[lr] = local_begin_ + lr;
    }
    for (int s = 0; s < skin_n; ++s) {
        local_rows_global_[local_n_ + s] = skin_.send_rows[s];
    }

    local_row_of_unknown_.assign(static_cast<size_t>(unknowns()), -1);
    for (int lr = 0; lr < local_n_; ++lr) {
        local_row_of_unknown_[local_begin_ + lr] = lr;
    }
    for (int s = 0; s < skin_n; ++s) {
        local_row_of_unknown_[skin_.send_rows[s]] = local_n_ + s;
    }
}

void EcsimFieldSystem::finalize_skin_exchange_offsets() {
    const int ranks = Mpi::num_procs();
    if (ranks <= 1) {
        return;
    }
    const int* outer = L.outerIndexPtr();
    auto build_value_offsets = [outer, ranks, this](const std::vector<int>& ids, const std::vector<int>& starts,
                                                    std::vector<int>& row_pos, std::vector<int>& counts,
                                                    std::vector<int>& displs) {
        row_pos.resize(ids.size() + 1);
        row_pos[0] = 0;
        for (int i = 0; i < std::ssize(ids); ++i) {
            const int lrow = local_row_of_unknown_[ids[i]];
            assert(lrow >= 0 && lrow < L.rows());
            const int len = outer[lrow + 1] - outer[lrow];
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

    build_value_offsets(skin_.send_rows, skin_.send_start, skin_.send_row_pos, skin_.send_counts, skin_.send_displs);
    build_value_offsets(skin_.recv_rows, skin_.recv_start, skin_.recv_row_pos, skin_.recv_counts, skin_.recv_displs);

    // Verify skin row lengths agree across sender and owner ranks.
    std::vector<int> expected_recv(ranks, 0);
    Mpi::alltoall(skin_.send_counts.data(), 1, expected_recv.data());
    for (int r = 0; r < ranks; ++r) {
        if (expected_recv[r] != skin_.recv_counts[r]) {
            throw std::logic_error("MPI response skin sparsity mismatch between sender and owner ranks");
        }
    }

    skin_.send_buf.resize(static_cast<size_t>(skin_.send_row_pos.back()));
    skin_.recv_buf.resize(static_cast<size_t>(skin_.recv_row_pos.back()));
}

void EcsimFieldSystem::build_response(const std::vector<int8_t>& active_rows) {
    RECORD_TIMER;
    build_skin_row_map(active_rows);
    L = ecsim_response::response_pattern(domain_, periodic_, unknown_index, storage_index, active_rows, &IM,
                                         local_rows_global_, local_begin_);
    response_layout = ecsim_response::response_layout(L, domain_, unknown_index, storage_index, local_rows_global_);

    // Finalize skin exchange offsets from local L row lengths and invalidate cached predictor halo layout.
    finalize_skin_exchange_offsets();
    predictor_layout_.reset();
    bound_predictor_ = nullptr;

    im_start_ = SmartPtr<int>(local_n_ + 1);
    im_start_[0] = 0;

#pragma omp parallel for schedule(dynamic, 1024)
    for (int lr = 0; lr < local_n_; ++lr) {
        int nonzero = 0;
        for (Operator::InnerIterator it(IM, lr); it; ++it) {
            nonzero += it.value() != 0.0;
        }
        im_start_[lr + 1] = nonzero;
    }

    timer::commonTimer timerOffsets("I-M row offsets");
    for (int lr = 0; lr < local_n_; ++lr) {
        im_start_[lr + 1] += im_start_[lr];
    }
    timerOffsets.finish();

    im_position_ = SmartPtr<int>(im_start_[local_n_]);
    im_value_ = SmartPtr<double>(im_start_[local_n_]);
    const VectorView<const int> columns(L.innerIndexPtr(), L.nonZeros());

#pragma omp parallel for schedule(dynamic, 1024)
    for (int lr = 0; lr < local_n_; ++lr) {
        int p = L.outerIndexPtr()[lr];
        int k = im_start_[lr];
        for (Operator::InnerIterator it(IM, lr); it; ++it) {
            while (columns[p] != it.col()) {
                ++p;
                assert(p < L.outerIndexPtr()[lr + 1] && "the pattern of L contains I-M");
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
    const int nnz = static_cast<int>(L.nonZeros());
    double* __restrict__ values = L.valuePtr();
#pragma omp parallel for schedule(static) if (nnz >= 16384)
    for (int i = 0; i < nnz; ++i) {
        values[i] = 0.0;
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

    // Skin rows sit contiguously at the tail of L: [local_n_, local_n_ + nsend).
    const int nsend = static_cast<int>(skin_.send_rows.size());
#pragma omp parallel for schedule(static) if (nsend >= 256)
    for (int i = 0; i < nsend; ++i) {
        const int lrow = local_n_ + i;
        std::copy_n(values + outer[lrow], skin_.send_row_pos[i + 1] - skin_.send_row_pos[i],
                    skin_.send_buf.data() + skin_.send_row_pos[i]);
    }

    Mpi::alltoallv(skin_.send_buf.data(), skin_.send_counts.data(), skin_.send_displs.data(), skin_.recv_buf.data(),
                   skin_.recv_counts.data(), skin_.recv_displs.data());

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
                const int lrow = skin_.recv_rows[i] - local_begin_;
                assert(lrow >= 0 && lrow < local_n_);
                double* __restrict__ target = values + outer[lrow];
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

Field3d EcsimFieldSystem::restrict_all(const Field3d& field) const {
    RECORD_TIMER;
    const int ranks = Mpi::num_procs();
    if (!field.is_local() && ranks == 1) {
        return restrict(field);
    }
    Field3d y(unknowns());
    const int* __restrict__ lidx = local_storage_of_owned_unknown_.data();
    const double* __restrict__ fp = field.data().data();
    double* __restrict__ dst = y.data().data() + local_begin_;
#pragma omp parallel for schedule(static) if (local_n_ >= 16384)
    for (int lr = 0; lr < local_n_; ++lr) {
        dst[lr] = fp[lidx[lr]];
    }
    if (ranks > 1) {
        std::vector<int> counts(ranks);
        for (int r = 0; r < ranks; ++r) {
            counts[r] = cuts[r + 1] - cuts[r];
        }
        Mpi::allgatherv_inplace(y.data().data(), counts.data(), cuts.data());
    }
    return y;
}

Field3d EcsimFieldSystem::apply_response_local(const Field3d& external) const {
    const Field3d x = restrict_all(external);
    Field3d y(local_n_);
#pragma omp parallel for schedule(static)
    for (int lr = 0; lr < local_n_; ++lr) {
        double sum = 0.0;
        for (Operator::InnerIterator it(L, lr); it; ++it) {
            sum += it.value() * x[it.col()];
        }
        y[lr] = sum;
    }
    return y;
}

Field3d EcsimFieldSystem::apply_response(const Field3d& external) const {
    const Field3d local_y = apply_response_local(external);
    const int ranks = Mpi::num_procs();
    Field3d y(unknowns());
    std::copy_n(local_y.data().data(), local_n_, y.data().data() + local_begin_);
    if (ranks > 1) {
        std::vector<int> counts(ranks);
        for (int r = 0; r < ranks; ++r) {
            counts[r] = cuts[r + 1] - cuts[r];
        }
        Mpi::allgatherv_inplace(y.data().data(), counts.data(), cuts.data());
    }
    return y;
}

Field3d EcsimFieldSystem::apply_IM_local(const Field3d& x_global) const {
    Field3d y(local_n_);
#pragma omp parallel for schedule(static)
    for (int lr = 0; lr < local_n_; ++lr) {
        double sum = 0.0;
        for (Operator::InnerIterator it(IM, lr); it; ++it) {
            sum += it.value() * x_global[it.col()];
        }
        y[lr] = sum;
    }
    return y;
}

Field3d EcsimFieldSystem::apply_IM(const Field3d& x) const {
    const Field3d local_y = apply_IM_local(x);
    const int ranks = Mpi::num_procs();
    Field3d y(unknowns());
    std::copy_n(local_y.data().data(), local_n_, y.data().data() + local_begin_);
    if (ranks > 1) {
        std::vector<int> counts(ranks);
        for (int r = 0; r < ranks; ++r) {
            counts[r] = cuts[r + 1] - cuts[r];
        }
        Mpi::allgatherv_inplace(y.data().data(), counts.data(), cuts.data());
    }
    return y;
}

void EcsimFieldSystem::apply_boundaries_to_L(const FieldBoundaryConditions& boundaries) {
    boundaries.apply_to_operator(L, domain_, storage_index, local_begin_, local_n_);
}

void EcsimFieldSystem::fused_predictor_rhs(const Field3d& E, const Field3d& B, const Field3d& J, double dt,
                                           Field3d& curlB_out, Field3d& rhs_out) const {
    RECORD_TIMER;
    const int lr_n = static_cast<int>(local_storage_rows_.size());
    const int* __restrict__ srows = local_storage_rows_.data();
    const int* __restrict__ outer = curlB_local_.outerIndexPtr();
    const int* __restrict__ inner = curlB_local_.innerIndexPtr();
    const double* __restrict__ vals = curlB_local_.valuePtr();
    const double* __restrict__ e_ptr = E.data().data();
    const double* __restrict__ b_ptr = B.data().data();
    const double* __restrict__ j_ptr = J.data().data();
    double* __restrict__ cb_out = curlB_out.data().data();
    double* __restrict__ y = rhs_out.data().data();
    const double half_dt = 0.5 * dt;
#pragma omp parallel for schedule(static)
    for (int lr = 0; lr < lr_n; ++lr) {
        const int s = srows[lr];
        double cb = 0.0;
        const int b = outer[lr];
        const int e = outer[lr + 1];
        for (int k = b; k < e; ++k) {
            cb += vals[k] * b_ptr[inner[k]];
        }
        cb_out[s] = cb;
        y[s] = e_ptr[s] + half_dt * (cb - j_ptr[s]);
    }
}

void EcsimFieldSystem::fused_endpoint_rhs_into(const Field3d& E, const Field3d& curlB, const Field3d& J, double dt,
                                               Field3d& rhs_out) const {
    RECORD_TIMER;
    const int lr_n = static_cast<int>(local_storage_rows_.size());
    const int* __restrict__ srows = local_storage_rows_.data();
    const int* __restrict__ outer = M_local_.outerIndexPtr();
    const int* __restrict__ inner = M_local_.innerIndexPtr();
    const double* __restrict__ vals = M_local_.valuePtr();
    const double* __restrict__ e_ptr = E.data().data();
    const double* __restrict__ cb_ptr = curlB.data().data();
    const double* __restrict__ j_ptr = J.data().data();
    double* __restrict__ y = rhs_out.data().data();
#pragma omp parallel for schedule(static)
    for (int lr = 0; lr < lr_n; ++lr) {
        const int s = srows[lr];
        double me = 0.0;
        const int b = outer[lr];
        const int e = outer[lr + 1];
        for (int k = b; k < e; ++k) {
            me += vals[k] * e_ptr[inner[k]];
        }
        y[s] = e_ptr[s] + dt * (cb_ptr[s] - j_ptr[s]) + me;
    }
}

Field3d EcsimFieldSystem::fused_endpoint_rhs(const Field3d& E, const Field3d& curlB, const Field3d& J,
                                             double dt) const {
    Field3d result;
    allocate_field(result, E.nd());
    result.setZero();
    fused_endpoint_rhs_into(E, curlB, J, dt, result);
    return result;
}

void EcsimFieldSystem::advance_magnetic_field_local(Field3d& Bn, const Field3d& B, const Field3d& E, const Field3d& En,
                                                    double dt) const {
    RECORD_TIMER;
    const int lr_n = static_cast<int>(local_storage_rows_.size());
    const int* __restrict__ srows = local_storage_rows_.data();
    const int* __restrict__ outer = curlE_local_.outerIndexPtr();
    const int* __restrict__ inner = curlE_local_.innerIndexPtr();
    const double* __restrict__ vals = curlE_local_.valuePtr();
    const double* __restrict__ b_ptr = B.data().data();
    const double* __restrict__ e0_ptr = E.data().data();
    const double* __restrict__ e1_ptr = En.data().data();
    double* __restrict__ bn_ptr = Bn.data().data();
    const double half_dt = 0.5 * dt;
#pragma omp parallel for schedule(static)
    for (int lr = 0; lr < lr_n; ++lr) {
        const int s = srows[lr];
        double ce = 0.0;
        const int b = outer[lr];
        const int e = outer[lr + 1];
        for (int k = b; k < e; ++k) {
            const int col = inner[k];
            ce += vals[k] * (e0_ptr[col] + e1_ptr[col]);
        }
        bn_ptr[s] = b_ptr[s] - half_dt * ce;
    }
    exchange_halo(Bn);
}

void EcsimFieldSystem::zero_padded(Field3d& field) const {
    if (field.is_local()) {
        field.setZero();
        return;
    }
    const Vector3I b = halo_.storage_pad_lo();
    const Vector3I e = halo_.storage_pad_hi();
    const int zlen = field.nd() * (e.z() - b.z());
    double* __restrict__ dst = field.data().data();
#pragma omp parallel for collapse(2) schedule(static)
    for (int i = b.x(); i < e.x(); ++i) {
        for (int j = b.y(); j < e.y(); ++j) {
            std::fill_n(dst + field.local_flat_index(i, j, b.z(), 0), zlen, 0.0);
        }
    }
}

void EcsimFieldSystem::copy_padded(const Field3d& src, Field3d& dst) const {
    if (src.is_local() && dst.is_local() && src.origin() == dst.origin() && src.alloc_size() == dst.alloc_size()) {
        blas::copy(src, dst);
        return;
    }
    const Vector3I b = halo_.storage_pad_lo();
    const Vector3I e = halo_.storage_pad_hi();
    const int zlen = src.nd() * (e.z() - b.z());
    const double* __restrict__ sp = src.data().data();
    double* __restrict__ dp = dst.data().data();
#pragma omp parallel for collapse(2) schedule(static)
    for (int i = b.x(); i < e.x(); ++i) {
        for (int j = b.y(); j < e.y(); ++j) {
            std::copy_n(sp + src.local_flat_index(i, j, b.z(), 0), zlen, dp + dst.local_flat_index(i, j, b.z(), 0));
        }
    }
}

void EcsimFieldSystem::sum_padded(const Field3d& a, const Field3d& b_field, Field3d& dst) const {
    if (a.is_local() && b_field.is_local() && dst.is_local() && a.origin() == b_field.origin() &&
        a.origin() == dst.origin() && a.alloc_size() == b_field.alloc_size() && a.alloc_size() == dst.alloc_size()) {
        blas::sum(1.0, a.data(), 1.0, b_field.data(), dst.data());
        return;
    }
    const Vector3I b = halo_.storage_pad_lo();
    const Vector3I e = halo_.storage_pad_hi();
    const int zlen = a.nd() * (e.z() - b.z());
    const double* __restrict__ ap = a.data().data();
    const double* __restrict__ bp = b_field.data().data();
    double* __restrict__ dp = dst.data().data();
#pragma omp parallel for collapse(2) schedule(static)
    for (int i = b.x(); i < e.x(); ++i) {
        for (int j = b.y(); j < e.y(); ++j) {
            const int ao = a.local_flat_index(i, j, b.z(), 0);
            const int bo = b_field.local_flat_index(i, j, b.z(), 0);
            const int doff = dst.local_flat_index(i, j, b.z(), 0);
#pragma omp simd
            for (int k = 0; k < zlen; ++k) {
                dp[doff + k] = ap[ao + k] + bp[bo + k];
            }
        }
    }
}

void EcsimFieldSystem::scale_owned(Field3d& field, double alpha) const {
    const Vector3I b = halo_.lo();
    const Vector3I e = halo_.hi();
    const int zlen = field.nd() * (e.z() - b.z());
    double* __restrict__ dp = field.data().data();
#pragma omp parallel for collapse(2) schedule(static)
    for (int i = b.x(); i < e.x(); ++i) {
        for (int j = b.y(); j < e.y(); ++j) {
            const int base = field.local_flat_index(i, j, b.z(), 0);
#pragma omp simd
            for (int k = 0; k < zlen; ++k) {
                dp[base + k] *= alpha;
            }
        }
    }
}

void EcsimFieldSystem::add_owned(const Field3d& src, Field3d& dst) const {
    const Vector3I b = halo_.lo();
    const Vector3I e = halo_.hi();
    const int zlen = src.nd() * (e.z() - b.z());
    const double* __restrict__ sp = src.data().data();
    double* __restrict__ dp = dst.data().data();
#pragma omp parallel for collapse(2) schedule(static)
    for (int i = b.x(); i < e.x(); ++i) {
        for (int j = b.y(); j < e.y(); ++j) {
            const int so = src.local_flat_index(i, j, b.z(), 0);
            const int doff = dst.local_flat_index(i, j, b.z(), 0);
#pragma omp simd
            for (int k = 0; k < zlen; ++k) {
                dp[doff + k] += sp[so + k];
            }
        }
    }
}

double EcsimFieldSystem::solve_maxwell(const Field3d& rhs, Field3d& solution, bool local_vectors) {
    return solve_field_system(IM, rhs, solution, cuts, &im_layout_, false, /*local_rows=*/true, local_vectors);
}

double EcsimFieldSystem::solve_predictor(const Operator& A, const Field3d& rhs, Field3d& solution, bool local_vectors) {
    if (!predictor_layout_) {
        predictor_layout_ = make_matrix_layout(L, cuts, /*local_rows=*/true);
        bound_predictor_ = nullptr;
    }
    // Rebind local inner/float_values only when predictor_ was newly assembled.
    const bool need_rebind = (&A != bound_predictor_) || (predictor_version_ != bound_predictor_version_);
    bound_predictor_ = &A;
    bound_predictor_version_ = predictor_version_;
    return solve_field_system(A, rhs, solution, cuts, &predictor_layout_, need_rebind, /*local_rows=*/true,
                              local_vectors);
}

const Operator& EcsimFieldSystem::predictor_matrix() {
    RECORD_TIMER;
    const int total_cols = unknowns();
    constexpr int chunk_rows = 2048;

    const VectorView<const int> l_starts(L.outerIndexPtr(), L.rows() + 1);
    const VectorView<const int> l_columns(L.innerIndexPtr(), L.nonZeros());
    const VectorView<const double> l_values(L.valuePtr(), L.nonZeros());
    const VectorView<const int> im_start(im_start_.get(), local_n_ + 1);
    const VectorView<const int> im_position(im_position_.get(), im_start[local_n_]);
    const VectorView<const double> im_value(im_value_.get(), im_start[local_n_]);

    if (predictor_.rows() != local_n_ || predictor_.cols() != total_cols) {
        predictor_.resize(local_n_, total_cols);
    }

    const VectorView<int> starts(predictor_.outerIndexPtr(), local_n_ + 1);
    const int chunks = (local_n_ + chunk_rows - 1) / chunk_rows;
    if (chunk_offsets_.size != chunks + 1) {
        chunk_offsets_ = SmartPtr<int>(chunks + 1);
    }
    const VectorView<int> chunk_offsets(chunk_offsets_.get(), chunks + 1);
    chunk_offsets[0] = 0;

    timer::commonTimer timerCount("count kept entries");
#pragma omp parallel for schedule(dynamic, 1)
    for (int chunk = 0; chunk < chunks; ++chunk) {
        const int begin = chunk * chunk_rows;
        const int end = std::min(local_n_, begin + chunk_rows);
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
    starts[0] = 0;

    timer::commonTimer timerResize("predictor_.resizeNonZeros(...)");
    predictor_.resizeNonZeros(chunk_offsets[chunks]);
    timerResize.finish();

    const VectorView<int> columns(predictor_.innerIndexPtr(), predictor_.nonZeros());
    const VectorView<double> values(predictor_.valuePtr(), predictor_.nonZeros());

    timer::commonTimer timerFill("fill kept entries");
#pragma omp parallel for schedule(dynamic, 1)
    for (int chunk = 0; chunk < chunks; ++chunk) {
        const int begin = chunk * chunk_rows;
        const int end = std::min(local_n_, begin + chunk_rows);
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
    if (field.is_local()) {
        return restrict_all(field);
    }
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
        const int* outer = fixed_columns_.outerIndexPtr();
        const int* inner = fixed_columns_.innerIndexPtr();
        const double* vals = fixed_columns_.valuePtr();
        const double* rptr = rhs.data().data();
        double* dst = result.data().data() + local_begin_;
#pragma omp parallel for schedule(static)
        for (int lr = 0; lr < local_n_; ++lr) {
            double sub = 0.0;
            for (int j = outer[lr]; j < outer[lr + 1]; ++j) {
                sub += vals[j] * rptr[inner[j]];
            }
            dst[lr] -= sub;
        }
        const int ranks = Mpi::num_procs();
        if (ranks > 1) {
            std::vector<int> counts(ranks);
            for (int r = 0; r < ranks; ++r) {
                counts[r] = cuts[r + 1] - cuts[r];
            }
            Mpi::allgatherv_inplace(result.data().data(), counts.data(), cuts.data());
        }
    }
    return result;
}

Field3d EcsimFieldSystem::restrict_local(const Field3d& field) const {
    RECORD_TIMER;
    Field3d result(local_n_);
    const int* __restrict__ lidx = local_storage_of_owned_unknown_.data();
    const double* __restrict__ fp = field.data().data();
    double* __restrict__ rp = result.data().data();
#pragma omp parallel for schedule(static)
    for (int lr = 0; lr < local_n_; ++lr) {
        rp[lr] = fp[lidx[lr]];
    }
    return result;
}

Field3d EcsimFieldSystem::restrict_rhs_local(const Field3d& rhs) const {
    RECORD_TIMER;
    Field3d result = restrict_local(rhs);
    if (fixed_columns_.nonZeros() != 0) {
        const int* outer = fixed_columns_.outerIndexPtr();
        const int* inner = fixed_columns_.innerIndexPtr();
        const double* vals = fixed_columns_.valuePtr();
        const double* rptr = rhs.data().data();
        double* dst = result.data().data();
#pragma omp parallel for schedule(static)
        for (int lr = 0; lr < local_n_; ++lr) {
            double sub = 0.0;
            for (int j = outer[lr]; j < outer[lr + 1]; ++j) {
                sub += vals[j] * rptr[inner[j]];
            }
            dst[lr] -= sub;
        }
    }
    return result;
}

void EcsimFieldSystem::prolong_local(const Field3d& local_values, const Field3d& fixed, Field3d& field) const {
    RECORD_TIMER;
    const int lr_n = static_cast<int>(local_storage_rows_.size());
    const int* __restrict__ srows = local_storage_rows_.data();
    const int* __restrict__ r_unk = local_row_unknown_.data();
    const double* __restrict__ lvals = local_values.data().data();
    const double* __restrict__ fvals = fixed.data().data();
    double* __restrict__ dst = field.data().data();
    const int lb = local_begin_;
    const int le = local_begin_ + local_n_;
#pragma omp parallel for schedule(static)
    for (int lr = 0; lr < lr_n; ++lr) {
        const int s = srows[lr];
        const int row = r_unk[lr];
        if (row < 0) {
            dst[s] = fvals[s];
        } else if (row >= lb && row < le) {
            dst[s] = lvals[row - lb];
        }
    }
    exchange_halo(field);
}

void EcsimFieldSystem::prolong_local(const Field3d& local_values, Field3d& field) const {
    RECORD_TIMER;
    const int lr_n = static_cast<int>(local_storage_rows_.size());
    const int* __restrict__ srows = local_storage_rows_.data();
    const int* __restrict__ r_unk = local_row_unknown_.data();
    const double* __restrict__ lvals = local_values.data().data();
    double* __restrict__ dst = field.data().data();
    const int lb = local_begin_;
    const int le = local_begin_ + local_n_;
#pragma omp parallel for schedule(static)
    for (int lr = 0; lr < lr_n; ++lr) {
        const int s = srows[lr];
        const int row = r_unk[lr];
        if (row < 0) {
            dst[s] = 0.0;
        } else if (row >= lb && row < le) {
            dst[s] = lvals[row - lb];
        }
    }
    exchange_halo(field);
}

void EcsimFieldSystem::prolong(const Field3d& values, const Field3d& fixed, Field3d& field) const {
    RECORD_TIMER;
    if (field.is_local()) {
        Field3d local_vals(local_n_);
        std::copy_n(values.data().data() + local_begin_, local_n_, local_vals.data().data());
        prolong_local(local_vals, fixed, field);
        return;
    }
    const int n = std::ssize(unknown_index);
    assert(field.capacity() == n && fixed.capacity() == n);
#pragma omp parallel for schedule(static)
    for (int s = 0; s < n; ++s) {
        const int row = unknown_index[s];
        field[s] = row >= 0 ? values[row] : fixed[s];
    }
}

void EcsimFieldSystem::prolong(const Field3d& values, Field3d& field) const {
    RECORD_TIMER;
    if (field.is_local()) {
        Field3d local_vals(local_n_);
        std::copy_n(values.data().data() + local_begin_, local_n_, local_vals.data().data());
        prolong_local(local_vals, field);
        return;
    }
    const int n = std::ssize(unknown_index);
    assert(field.capacity() == n);
#pragma omp parallel for schedule(static)
    for (int s = 0; s < n; ++s) {
        const int row = unknown_index[s];
        field[s] = row >= 0 ? values[row] : 0.0;
    }
}
