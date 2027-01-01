#include "maxwell_operators.h"

#include <utility>

#include "runtime/profiler.h"

namespace {

// Cyclic components of curl: (curl F)_x = D_y F_z - D_z F_y.
// E uses forward Yee differences, B uses backward differences.
template <class Add>
void curl_row(const Domain& domain, const FieldBoundaryConditions& bc, int row, FieldType field, Add add) {
    const std::array<int, 4> coord = domain.grid.pos_vind_range(row);
    const int i = coord[0];
    const int j = coord[1];
    const int k = coord[2];
    const int d = coord[3];
    const bool forward = field == FieldType::ELECTRIC;
    const FieldType target = forward ? FieldType::MAGNETIC : FieldType::ELECTRIC;
    bool periodic[] = {bc.is_periodic(0), bc.is_periodic(1), bc.is_periodic(2)};
    if (!domain.is_inside_node_periodic(i, j, k, target, d, periodic)) {
        return;
    }

    const int shift = forward ? 1 : -1;
    auto derivative = [&](int axis, int component, double sign) {
        Vector3I next(i, j, k);
        next[axis] = bc.wrap_index(next[axis] + shift, axis, domain);
        const double weight = sign * shift / domain.cell_size()[axis];
        add(domain.vind(next.x(), next.y(), next.z(), component), weight);
        add(domain.vind(i, j, k, component), -weight);
    };
    const int a = (d + 1) % 3, b = (d + 2) % 3;
    derivative(a, b, 1.0);
    derivative(b, a, -1.0);
}

Operator full_curl(const Domain& domain, const FieldBoundaryConditions& bc, FieldType field) {
    const int n = 3 * domain.total_size();
    std::vector<Trip> entries;
    entries.reserve(4 * n);
    for (int r = 0; r < n; ++r) {
        curl_row(domain, bc, r, field, [&](int col, double value) { entries.emplace_back(r, col, value); });
    }
    Operator result(n, n);
    result.setFromTriplets(entries.begin(), entries.end());
    return result;
}

void assemble_divE(Operator& mat, const Domain& domain, const FieldBoundaryConditions& bc_handler) {
    RECORD_TIMER;

    std::vector<Trip> trips;
    const Vector3I size = domain.size();
    int totalSize = size.x() * size.y() * size.z() * 6;
    trips.reserve(totalSize);

    const double dx = domain.cell_size().x();
    const double dy = domain.cell_size().y();
    const double dz = domain.cell_size().z();

    bool is_periodic[3] = {bc_handler.is_periodic(0), bc_handler.is_periodic(1), bc_handler.is_periodic(2)};

    for (int i = 0; i < size.x(); i++) {
        for (int j = 0; j < size.y(); j++) {
            for (int k = 0; k < size.z(); k++) {
                if (!domain.is_inside_node_periodic(i, j, k, FieldType::DENSITY, 0, is_periodic)) {
                    continue;
                }

                const int im = bc_handler.wrap_index(i - 1, 0, domain);
                const int jm = bc_handler.wrap_index(j - 1, 1, domain);
                const int km = bc_handler.wrap_index(k - 1, 2, domain);

                const int sindx = domain.sind(i, j, k);

                // [i,j,k]
                // ( Ex[i+1/2,j,k] - Ex[i-1/2,j,k] ) / dx
                double val = 1.0 / dx;
                trips.push_back(Trip(sindx, domain.vind(i, j, k, 0), val));
                trips.push_back(Trip(sindx, domain.vind(im, j, k, 0), -val));
                // ( Ey[i,j+1/2,k] - Ey[i,j-1/2,k] ) / dy
                val = 1.0 / dy;
                trips.push_back(Trip(sindx, domain.vind(i, j, k, 1), val));
                trips.push_back(Trip(sindx, domain.vind(i, jm, k, 1), -val));
                // ( Ez[i,j,k+1/2] - Ez[i,j,k-1/2] ) / dz
                val = 1.0 / dz;
                trips.push_back(Trip(sindx, domain.vind(i, j, k, 2), val));
                trips.push_back(Trip(sindx, domain.vind(i, j, km, 2), -val));
                // TODO: add bc_handler modify stencil
            }
        }
    }
    mat.setFromTriplets(trips.begin(), trips.end());
}

}   // namespace

MaxwellStencils assemble_maxwell_stencils(const Domain& domain, const FieldBoundaryConditions& boundaries) {
    RECORD_TIMER;
    const int n = 3 * domain.total_size();
    MaxwellStencils stencils{full_curl(domain, boundaries, FieldType::ELECTRIC),
                             full_curl(domain, boundaries, FieldType::MAGNETIC), Operator(domain.total_size(), n)};
    assemble_divE(stencils.divE, domain, boundaries);
    return stencils;
}

LocalCurls assemble_local_curls(const local_fields::LocalFieldGrid& grid, const FieldBoundaryConditions& bc) {
    const std::vector<int>& rows = grid.global_storage_rows();
    const int n = grid.local_field_dofs();
    auto assemble = [&](FieldType field) {
        std::vector<Trip> entries;
        entries.reserve(4 * rows.size());
        for (int r = 0; r < std::ssize(rows); ++r) {
            curl_row(grid.domain(), bc, rows[r], field,
                     [&](int col, double value) { entries.emplace_back(r, grid.to_local_flat(col), value); });
        }
        Operator result(rows.size(), n);
        result.setFromTriplets(entries.begin(), entries.end());
        return result;
    };
    return {assemble(FieldType::ELECTRIC), assemble(FieldType::MAGNETIC)};
}

Operator assemble_curl_product(const local_fields::LocalFieldGrid& grid, const FieldBoundaryConditions& bc,
                               const LocalCurls& curls) {
    const int n = grid.local_field_dofs();
    // The second curl needs E differences on adjacent magnetic faces, including
    // faces owned by a neighbor. Only rows touched by curlB are required.
    if (curls.curlE.rows() == n) {
        return curls.curlB * curls.curlE;
    }
    std::vector<char> needed(n, 0);
    for (int j = 0; j < curls.curlB.nonZeros(); ++j) {
        needed[curls.curlB.innerIndexPtr()[j]] = 1;
    }
    std::vector<Trip> entries;
    for (int r = 0; r < n; ++r) {
        if (needed[r]) {
            curl_row(grid.domain(), bc, grid.to_global_flat(r), FieldType::ELECTRIC,
                     [&](int col, double value) { entries.emplace_back(r, grid.to_local_flat(col), value); });
        }
    }
    Operator faces(n, n);
    faces.setFromTriplets(entries.begin(), entries.end());
    return curls.curlB * faces;
}

// Diagnostic fields have already been gathered. Evaluate div directly without
// keeping a global sparse matrix for the lifetime of the simulation.
Field3d yee_divergence(const Field3d& field, const Domain& domain, const FieldBoundaryConditions& bc) {
    assert(!field.is_local());
    bool periodic[] = {bc.is_periodic(0), bc.is_periodic(1), bc.is_periodic(2)};
    Field3d result = Field3d::Zero(domain.size(), 1);
    const Vector3I size = domain.size();
#pragma omp parallel for collapse(3) schedule(static)
    for (int i = 0; i < size.x(); ++i) {
        for (int j = 0; j < size.y(); ++j) {
            for (int k = 0; k < size.z(); ++k) {
                if (!domain.is_inside_node_periodic(i, j, k, FieldType::DENSITY, 0, periodic)) {
                    continue;
                }
                double div = 0;
                for (int d = 0; d < 3; ++d) {
                    Vector3I prev(i, j, k);
                    prev[d] = bc.wrap_index(prev[d] - 1, d, domain);
                    div += (field(i, j, k, d) - field(prev.x(), prev.y(), prev.z(), d)) / domain.cell_size()[d];
                }
                result(i, j, k, 0) = div;
            }
        }
    }
    return result;
}
