#include "field_system.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "include/config.h"
#include "runtime/profiler.h"
#include "simulation/ecsim/response/response.h"
#include "utils/memory.h"

namespace {
Vector3I owner_node(const Grid& grid, const FieldBoundaryConditions& boundaries, Vector3I node) {
    for (int axis = 0; axis < 3; ++axis)
        if (boundaries.is_periodic(axis))
            node[axis] = grid.periodic_node_owner(node[axis], axis);
    return node;
}

bool is_identity_row(const Operator& matrix, int row) {
    for (Operator::InnerIterator it(matrix, row); it; ++it)
        if (it.value() != (it.col() == row ? 1.0 : 0.0))
            return false;
    return true;
}
}   // namespace

std::vector<int> EcsimFieldSystem::periodic_storage_owners(const Domain& domain,
                                                         const FieldBoundaryConditions& boundaries) {
    const Grid& grid = domain.grid;
    std::vector<int> owners(3 * domain.total_size());
    for (int i = 0; i < grid.size(0); ++i)
        for (int j = 0; j < grid.size(1); ++j)
            for (int k = 0; k < grid.size(2); ++k) {
                const Vector3I node = owner_node(grid, boundaries, Vector3I(i, j, k));
                for (int d = 0; d < 3; ++d)
                    owners[domain.vind(i, j, k, d)] = domain.vind(node.x(), node.y(), node.z(), d);
            }
    return owners;
}

void EcsimFieldSystem::init(const MaxwellStencils& stencils, const Domain& domain, double dt,
                            const FieldBoundaryConditions& boundaries) {
    RECORD_TIMER;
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
    for (const ElectricDirichletEntry& entry : dirichlet) prescribed[entry.row] = 1;

    // Owners are enumerated in storage order, so the unknowns keep the node layout.
    const std::vector<int> owner = periodic_storage_owners(domain, boundaries);
    unknown_index.assign(n, -1);
    storage_index.clear();
    for (int s = 0; s < n; ++s)
        if (owner[s] == s && (prescribed[s] || !is_identity_row(storage_IM, s))) {
            unknown_index[s] = std::ssize(storage_index);
            storage_index.push_back(s);
        }
    // A separate pass: an image in the lower ghost layer precedes its owner in storage.
    for (int s = 0; s < n; ++s) unknown_index[s] = unknown_index[owner[s]];

    // Owner rows; the columns of all images of a node act on its one unknown.
    std::vector<Trip> trips, fixed;
    trips.reserve(storage_IM.nonZeros());
    for (int row = 0; row < unknowns(); ++row)
        for (Operator::InnerIterator it(storage_IM, storage_index[row]); it; ++it) {
            if (unknown_index[it.col()] >= 0)
                trips.emplace_back(row, unknown_index[it.col()], it.value());
            else
                fixed.emplace_back(row, it.col(), it.value());
        }
    IM.resize(unknowns(), unknowns());
    IM.setFromTriplets(trips.begin(), trips.end());
    IM.makeCompressed();
    fixed_columns_.resize(unknowns(), n);
    fixed_columns_.setFromTriplets(fixed.begin(), fixed.end());
    fixed_columns_.makeCompressed();

    domain_ = domain;
    periodic_ = {boundaries.is_periodic(0), boundaries.is_periodic(1), boundaries.is_periodic(2)};
    // No cell is covered: L starts on the pattern of I-M.
    covered_cells_.assign(domain.total_size(), 0);
    cover_margin_ = min_cover_margin;
    covers_since_rebuild_ = std::numeric_limits<int>::max() / 2;
    build_response(std::vector<char>(unknowns(), 0));
}

namespace {
// Cells within `radius` of a flagged cell along every axis (a box dilation),
// clamped to the storage.
std::vector<char> dilate(const std::vector<char>& flags, const Vector3I& size, int radius) {
    std::vector<char> result = flags;
    for (int axis = 0; axis < 3; ++axis) {
        const std::vector<char> source = result;
        const int stride = axis == 0 ? size.y() * size.z() : axis == 1 ? size.z() : 1;
#pragma omp parallel for schedule(static)
        for (int cell = 0; cell < std::ssize(source); ++cell) {
            const int coordinate = cell / stride % size[axis];
            const int lo = std::max(0, coordinate - radius) - coordinate;
            const int hi = std::min(size[axis] - 1, coordinate + radius) - coordinate;
            char flagged = 0;
            for (int d = lo; d <= hi && !flagged; ++d) flagged = source[cell + d * stride];
            result[cell] = flagged;
        }
    }
    return result;
}
}   // namespace

bool EcsimFieldSystem::cover_cells(const std::vector<char>& occupied) {
    RECORD_TIMER;
    assert(occupied.size() == covered_cells_.size() && "one flag per storage cell");
    ++covers_since_rebuild_;
    bool uncovered = false;
#pragma omp parallel for schedule(static) reduction(|| : uncovered)
    for (int cell = 0; cell < std::ssize(occupied); ++cell)
        uncovered = uncovered || (occupied[cell] && !covered_cells_[cell]);
    if (!uncovered)
        return false;
    cover_margin_ = covers_since_rebuild_ <= frequent_rebuild_covers ? std::min(2 * cover_margin_, max_cover_margin)
                                                                     : std::max(min_cover_margin, cover_margin_ / 2);
    covers_since_rebuild_ = 0;
    const Vector3I size = domain_.size();
    covered_cells_ = dilate(occupied, size, cover_margin_);
    const std::ptrdiff_t covered = std::count(covered_cells_.begin(), covered_cells_.end(), 1);
    if (covered > full_cover_fraction * std::ssize(covered_cells_))
        std::fill(covered_cells_.begin(), covered_cells_.end(), 1);
    // A cell writes the rows of nodes from one below to one above it on each axis;
    // the images of a node give rows to its owner.
    const std::vector<char> nodes = dilate(covered_cells_, size, 1);
    std::vector<char> active_rows(unknowns(), 0);
    for (int node = 0; node < std::ssize(nodes); ++node)
        if (nodes[node])
            for (int d = 0; d < 3; ++d) {
                const int unknown = unknown_index[3 * node + d];
                if (unknown >= 0)
                    active_rows[unknown] = 1;
            }
    build_response(active_rows);
    return true;
}

void EcsimFieldSystem::build_response(const std::vector<char>& active_rows) {
    RECORD_TIMER;
    L = ecsim_response::response_pattern(domain_, periodic_, unknown_index, storage_index, active_rows, &IM);
    response_layout = ecsim_response::response_layout(L, domain_, unknown_index, storage_index);
    // Nonzero I-M entries by their positions in L: both rows are sorted, and the
    // columns of an I-M row are a subset of the columns of the L row.
    const int n = unknowns();
    im_start_.assign(n + 1, 0);
#pragma omp parallel for schedule(dynamic, 1024)
    for (int row = 0; row < n; ++row) {
        int nonzero = 0;
        for (Operator::InnerIterator it(IM, row); it; ++it) nonzero += it.value() != 0.0;
        im_start_[row + 1] = nonzero;
    }
    for (int row = 0; row < n; ++row) im_start_[row + 1] += im_start_[row];
    im_position_.resize(im_start_[n]);
    im_value_.resize(im_start_[n]);
#pragma omp parallel for schedule(dynamic, 1024)
    for (int row = 0; row < n; ++row) {
        int p = L.outerIndexPtr()[row];
        int k = im_start_[row];
        for (Operator::InnerIterator it(IM, row); it; ++it) {
            while (L.innerIndexPtr()[p] != it.col()) ++p;
            if (it.value() != 0.0) {
                im_position_[k] = p;
                im_value_[k] = it.value();
                ++k;
            }
        }
    }
    clear_response();
}

void EcsimFieldSystem::clear_response() {
    const VectorView<double> values(L.valuePtr(), L.nonZeros());
#pragma omp parallel for schedule(static)
    for (int i = 0; i < L.nonZeros(); ++i) values[i] = 0.0;
}

// I-M+L without the pattern entries that no particle reached: an entry stays when
// I-M has it or its response exceeds LMAT_VALUE_TOLERANCE, as the per-step
// assembly kept before the fixed pattern. Rows are counted and filled in chunks
// taken dynamically: a row with plasma response keeps up to 123 entries, a vacuum
// row only its compact I-M row, so equal row ranges per thread are unbalanced
// when the plasma occupies part of the box. The count reads only the response;
// the I-M entries it misses come from their positions in L.
const Operator& EcsimFieldSystem::predictor_matrix() {
    RECORD_TIMER;
    constexpr int chunk_rows = 2048;
    const int n = unknowns();
    assert(L.rows() == n && im_start_[n] <= L.nonZeros() && "L must keep its fixed pattern");
    const VectorView<const int> outer(L.outerIndexPtr(), n + 1);
    const VectorView<const int> columns(L.innerIndexPtr(), L.nonZeros());
    const VectorView<const double> response(L.valuePtr(), L.nonZeros());
    const VectorView<const int> im_start(im_start_.data(), n + 1);
    const VectorView<const int> im_position(im_position_.data(), std::ssize(im_position_));
    const VectorView<const double> im_value(im_value_.data(), std::ssize(im_value_));
    predictor_.resize(n, n);
    const VectorView<int> starts(predictor_.outerIndexPtr(), n + 1);
    const int chunks = (n + chunk_rows - 1) / chunk_rows;
    chunk_offsets_.resize(chunks + 1);
    const VectorView<int> chunk_offsets(chunk_offsets_.data(), chunks + 1);

    timer::commonTimer timerCount("count kept entries");
#pragma omp parallel for schedule(dynamic, 1)
    for (int chunk = 0; chunk < chunks; ++chunk) {
        const int begin = chunk * chunk_rows;
        const int end = std::min(n, begin + chunk_rows);
        int kept = 0;
        for (int row = begin; row < end; ++row) {
            for (int p = outer[row]; p < outer[row + 1]; ++p) kept += std::abs(response[p]) > LMAT_VALUE_TOLERANCE;
            for (int k = im_start[row]; k < im_start[row + 1]; ++k)
                kept += !(std::abs(response[im_position[k]]) > LMAT_VALUE_TOLERANCE);
            starts[row + 1] = kept;
        }
        chunk_offsets[chunk + 1] = kept;
    }
    timerCount.finish();
    chunk_offsets[0] = 0;
    for (int chunk = 0; chunk < chunks; ++chunk) chunk_offsets[chunk + 1] += chunk_offsets[chunk];
    timer::commonTimer timerResize("predictor_.resizeNonZeros(...)");
    predictor_.resizeNonZeros(chunk_offsets[chunks]);
    timerResize.finish();

    const VectorView<int> kept_columns(predictor_.innerIndexPtr(), chunk_offsets[chunks]);
    const VectorView<double> values(predictor_.valuePtr(), chunk_offsets[chunks]);
    timer::commonTimer timerFill("fill kept entries");
#pragma omp parallel for schedule(dynamic, 1)
    for (int chunk = 0; chunk < chunks; ++chunk) {
        const int begin = chunk * chunk_rows;
        const int end = std::min(n, begin + chunk_rows);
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
        }
    }
    timerFill.finish();
    return predictor_;
}

Field3d EcsimFieldSystem::restrict(const Field3d& field) const {
    RECORD_TIMER;
    Field3d result(unknowns());
#pragma omp parallel for schedule(static)
    for (int u = 0; u < unknowns(); ++u) result[u] = field[storage_index[u]];
    return result;
}

Field3d EcsimFieldSystem::restrict_rhs(const Field3d& rhs) const {
    RECORD_TIMER;
    Field3d result = restrict(rhs);
    if (fixed_columns_.nonZeros() > 0)
        result.data() -= fixed_columns_ * rhs.data();
    return result;
}

void EcsimFieldSystem::prolong(const Field3d& unknowns, const Field3d& fixed, Field3d& field) const {
    RECORD_TIMER;
#pragma omp parallel for schedule(static)
    for (int s = 0; s < std::ssize(unknown_index); ++s)
        field[s] = unknown_index[s] >= 0 ? unknowns[unknown_index[s]] : fixed[s];
}

void EcsimFieldSystem::prolong(const Field3d& unknowns, Field3d& field) const {
    RECORD_TIMER;
#pragma omp parallel for schedule(static)
    for (int s = 0; s < std::ssize(unknown_index); ++s)
        field[s] = unknown_index[s] >= 0 ? unknowns[unknown_index[s]] : 0.0;
}
