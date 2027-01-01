#pragma once

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <mutex>
#include <optional>
#include <vector>

#include "coupling/esirkepov.h"
#include "coupling/gather.h"
#include "coupling/stencil.h"
#include "fields/field_boundaries.h"
#include "particles/boris_pusher.h"
#include "particles/particle_array.h"
#include "particles/particle_path.h"
#include "runtime/profiler.h"

// Split local energy correction for ECSIM-Corr.
//
// Every particle's exact energy defect over the step decomposes identically into
// two physically distinct parts using the predictor field E' and the corrected
// midpoint field E_bar = (E^n + E^{n+1})/2 + E_ext:
//
//   dW_p = dW_p^(path) + dW_p^(field)
//   dW_p^(path)  = dt <E', J_{p,path}> - q dt v_mid . E'_p
//   dW_p^(field) = dt <E_bar - E', J_{p,path}>
//
// Only scaling about the block mean preserves block momentum. Radial
// corrections and the species remainder can change it. See docs/methods/split-local.md.
namespace ecsimCorrSplitLocal {

struct Result {
    double path_local = 0.0;
    double block_local = 0.0;
    double kinetic_before = 0.0;
    double kinetic_after = 0.0;
    int64_t pooled = 0;
};

// Symmetric part of J tensor E. Store the sum of each off-diagonal
// pair in cyclic order (xy, yz, zx), so b^T W b needs no extra factor of two.
struct WorkTensor {
    Vector3R diagonal = Vector3R::Zero();
    Vector3R mixed = Vector3R::Zero();

    double trace() const {
        return diagonal.x() + diagonal.y() + diagonal.z();
    }

    double parallel(const Vector3R& b) const {
        double value = 0.0;
        for (int d = 0; d < 3; ++d) {
            value += b[d] * (b[d] * diagonal[d] + b[(d + 1) % 3] * mixed[d]);
        }
        return value;
    }

    void add(const WorkTensor& other, double weight = 1.0) {
        diagonal += weight * other.diagonal;
        mixed += weight * other.mixed;
    }
};

// Component d lives on the d-edge. Interpolate each transverse component
// to this edge from the four surrounding Yee edges, leaving the trace exact.
struct CellWorkField {
    alignas(64) double planes[3][3][3][4][4];

    CellWorkField(const Field3d& field, const Vector3I& origin, const Grid& grid, const std::array<bool, 3>& periodic,
                  bool tensor = true) {
        const Vector3I base = to_storage_index(origin);
        const Vector3I sizes = field.sizes();
        auto sample = [&](Vector3I node, int component) -> double {
            for (int a = 0; a < 3; ++a) {
                if (node[a] < 0 || node[a] >= sizes[a]) {
                    if (!periodic[a]) {
                        return 0.0;
                    }
                    node[a] = grid.periodic_node_owner(node[a], a);
                }
            }
            return field(node.x(), node.y(), node.z(), component);
        };
        // Reuse the two-edge sums at nodes for all transverse interpolations.
        double centered[4][4][4][3];
        for (int x = 0; x < 4; ++x) {
            for (int y = 0; y < 4; ++y) {
                for (int z = 0; z < 4; ++z) {
                    const Vector3I node = base + Vector3I(x, y, z);
                    for (int d = 0; d < 3; ++d) {
                        const double value = sample(node, d);
                        if (tensor) {
                            Vector3I low = node;
                            --low[d];
                            centered[x][y][z][d] = 0.5 * (value + sample(low, d));
                        }
                        const int pos[3] = {x, y, z};
                        if (pos[d] < 3) {
                            planes[d][d][pos[d]][pos[(d + 1) % 3]][pos[(d + 2) % 3]] = value;
                        }
                    }
                }
            }
        }
        if (!tensor) {
            return;
        }
        for (int e = 0; e < 3; ++e) {
            for (int p = 0; p < 3; ++p) {
                for (int u = 0; u < 4; ++u) {
                    for (int v = 0; v < 4; ++v) {
                        if (e != 0) {
                            planes[0][e][p][u][v] = 0.5 * (centered[p][u][v][e] + centered[p + 1][u][v][e]);
                        }
                        if (e != 1) {
                            planes[1][e][p][u][v] = 0.5 * (centered[v][p][u][e] + centered[v][p + 1][u][e]);
                        }
                        if (e != 2) {
                            planes[2][e][p][u][v] = 0.5 * (centered[u][v][p][e] + centered[u][v][p + 1][e]);
                        }
                    }
                }
            }
        }
    }

    void accumulate_work(const Stencil3D<4>& start, const Stencil3D<4>& end, const Vector3R& charge_factors,
                         WorkTensor& work, bool tensor = true) const {
        for (int d = 0; d < 3; ++d) {
            const Axis along = static_cast<Axis>(d);
            const Axis across_u = static_cast<Axis>((d + 1) % 3);
            const Axis across_v = static_cast<Axis>((d + 2) % 3);
            const double p0 = start(0, along) - end(0, along);
            const double p1 = p0 + (start(1, along) - end(1, along));
            const double p2 = p1 + (start(2, along) - end(2, along));
            double weights[4][4];
            for (int u = 0; u < 4; ++u) {
                const double start_weight = 2.0 * start(u, across_u) + end(u, across_u);
                const double end_weight = 2.0 * end(u, across_u) + start(u, across_u);
                for (int v = 0; v < 4; ++v) {
                    weights[u][v] = start_weight * start(v, across_v) + end_weight * end(v, across_v);
                }
            }
            for (int e = 0; e < 3; ++e) {
                if (!tensor && d != e) {
                    continue;
                }
                const double (&field)[3][4][4] = planes[d][e];
                double sums[4] = {};
                for (int u = 0; u < 4; ++u) {
#pragma omp simd
                    for (int v = 0; v < 4; ++v) {
                        sums[v] += weights[u][v] * (p0 * field[0][u][v] + p1 * field[1][u][v] + p2 * field[2][u][v]);
                    }
                }
                const double value = charge_factors[d] * (sums[0] + sums[1] + sums[2] + sums[3]);
                if (d == e) {
                    work.diagonal[d] += value;
                } else {
                    work.mixed[(d + 1) % 3 == e ? d : e] += value;
                }
            }
        }
    }
};

struct DualCellWorkField {
    Vector3I origin;
    CellWorkField pred;
    CellWorkField diff;

    DualCellWorkField(const Field3d& predictor, const Field3d& field_diff, const Vector3I& stencil_origin,
                      const Grid& grid, const std::array<bool, 3>& periodic)
        : origin(stencil_origin), pred(predictor, origin, grid, periodic), diff(field_diff, origin, grid, periodic) {
    }

    void accumulate_work(const Stencil3D<4>& start, const Stencil3D<4>& end, const Vector3R& factors,
                         WorkTensor& pred_work, WorkTensor& diff_work) const {
        pred.accumulate_work(start, end, factors, pred_work);
        diff.accumulate_work(start, end, factors, diff_work);
    }
};

template <ShapeFunction ShapeFn>
inline double single_path_work(const Field3d& field, const Vector3R& start, const Particle& trial, const Domain& domain,
                               const PathPolicy& policy, const Vector3R& charge_factors) {
    constexpr int SMAX = 4;
    const Stencil3D<SMAX> start_shape = make_deposition_stencil<ShapeFn, SMAX>(domain.to_cell_coordinates(start));
    WorkTensor work;
    visit_current_path<ShapeFn>(
        start_shape, start, trial, domain, policy, [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool) {
            const CellWorkField cell_field(field, a.origin, domain.grid, policy.periodic, false);
            cell_field.accumulate_work(a, b, charge_factors, work, false);
        });
    return work.trace();
}

template <ShapeFunction ShapeFn>
inline void dual_path_work(const Field3d& predictor, const Field3d& field_diff, const DualCellWorkField& cell_field,
                           std::optional<DualCellWorkField>& fallback, const Vector3R& start, const Particle& trial,
                           const Domain& domain, const PathPolicy& policy, const Vector3R& charge_factors,
                           WorkTensor& pred_work, WorkTensor& diff_work) {
    constexpr int SMAX = 4;
    const Stencil3D<SMAX> start_shape = make_deposition_stencil<ShapeFn, SMAX>(domain.to_cell_coordinates(start));
    visit_current_path<ShapeFn>(start_shape, start, trial, domain, policy,
                                [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool) {
                                    if (cell_field.origin == a.origin) {
                                        cell_field.accumulate_work(a, b, charge_factors, pred_work, diff_work);
                                        return;
                                    }
                                    if (!fallback || fallback->origin != a.origin) {
                                        fallback.emplace(predictor, field_diff, a.origin, domain.grid, policy.periodic);
                                    }
                                    fallback->accumulate_work(a, b, charge_factors, pred_work, diff_work);
                                });
}

template <ShapeFunction ShapeFn>
inline Stencil3D<4> fitted_shape(const Vector3R& coord, const Vector3I& origin) {
    if constexpr (ShapeFn != Shape2) {
        return make_stencil_at<ShapeFn, 4>(coord, origin);
    }
    Stencil3D<4> shape;
    shape.origin = origin;
    for (Axis axis : {Axis::X, Axis::Y, Axis::Z}) {
        const int lower = origin[axis] + 1;
        const bool upper = coord[axis] > lower + 0.5;
        const double delta = coord[axis] - (upper ? lower + 1 : lower);
        const double left = 0.5 * (0.5 - delta) * (0.5 - delta);
        const double center = 0.75 - delta * delta;
        const double right = 0.5 * (0.5 + delta) * (0.5 + delta);
        shape(0, axis) = upper ? 0.0 : left;
        shape(1, axis) = upper ? left : center;
        shape(2, axis) = upper ? center : right;
        shape(3, axis) = upper ? right : 0.0;
    }
    return shape;
}

template <ShapeFunction ShapeFn>
inline void two_path_dual_work(const Field3d& predictor, const Field3d& field_diff, const DualCellWorkField& cell,
                               std::optional<DualCellWorkField>& fallback, const Domain& domain,
                               const PathPolicy& policy, const Vector3R& charge_factors, const Vector3R& start,
                               const Particle& first, const Vector3R& middle, const Vector3R& mid_coord,
                               const Stencil3D<4>& mid_shape, const Particle& last, WorkTensor& pred_work,
                               WorkTensor& diff_work) {
    const Vector3R begin = domain.to_cell_coordinates(start);
    const Vector3R end = domain.to_cell_coordinates(last.coord);
    if (first.coord == middle && mid_shape.origin == cell.origin && (mid_coord - begin).abs_max() <= 1.0 &&
        stencil_support_fits<ShapeFn>(mid_shape, begin) && stencil_support_fits<ShapeFn>(mid_shape, end)) {
        Vector3R clipped;
        if (!policy.active() || (!shape_particle_path(start, middle, domain, policy, clipped).clipped &&
                                 !shape_particle_path(middle, last.coord, domain, policy, clipped).clipped)) {
            const Stencil3D<4> a = fitted_shape<ShapeFn>(begin, cell.origin);
            const Stencil3D<4> b = fitted_shape<ShapeFn>(end, cell.origin);
            cell.accumulate_work(a, mid_shape, charge_factors, pred_work, diff_work);
            cell.accumulate_work(mid_shape, b, charge_factors, pred_work, diff_work);
            return;
        }
    }
    dual_path_work<ShapeFn>(predictor, field_diff, cell, fallback, start, first, domain, policy, charge_factors,
                            pred_work, diff_work);
    dual_path_work<ShapeFn>(predictor, field_diff, cell, fallback, middle, last, domain, policy, charge_factors,
                            pred_work, diff_work);
}

inline void unwrap_into_box(const Domain& domain, const std::array<bool, 3>& periodic, Vector3R& start, Vector3R& end) {
    const Vector3R lower = domain.geom.box_min;
    const Vector3R upper = domain.geom.box_max;
    for (int a = 0; a < 3; ++a) {
        if (!periodic[a]) {
            continue;
        }
        const double length = upper[a] - lower[a];
        while (start[a] < lower[a]) {
            start[a] += length;
            end[a] += length;
        }
        while (start[a] >= upper[a]) {
            start[a] -= length;
            end[a] -= length;
        }
    }
}

// Wall-born secondaries start on box_min or nextafter(box_max) (or inside
// cyl_radius by 1e-12). Clamp 1-2 ULP inverse-Boris roundoff back into the
// domain so only genuine first-half reflections are pooled.
inline bool reconstruct_start_in_domain(const Domain& domain, const std::array<bool, 3>& periodic, Vector3R& start) {
    const Vector3R& lower = domain.geom.box_min;
    const Vector3R& upper = domain.geom.box_max;
    const Vector3R cell_size = domain.cell_size();
    for (int a = 0; a < 3; ++a) {
        if (periodic[a]) {
            continue;
        }
        const double tol = 1e-11 * cell_size[a];
        if (start[a] < lower[a]) {
            if (start[a] < lower[a] - tol) {
                return false;
            }
            start[a] = lower[a];
        } else if (start[a] >= upper[a]) {
            if (start[a] > upper[a] + tol) {
                return false;
            }
            start[a] = std::nextafter(upper[a], lower[a]);
        }
    }
    if (domain.geom.use_cylinder && !domain.geom.in_cylinder(start)) {
        const Vector3R& center = domain.geom.cyl_center;
        const double dx = start.x() - center.x();
        const double dy = start.y() - center.y();
        const double r = std::hypot(dx, dy);
        const double tol = 1e-11 * std::min(cell_size.x(), cell_size.y());
        if (r > domain.geom.cyl_radius + tol) {
            return false;
        }
        if (r > 0.0) {
            const double scale = (domain.geom.cyl_radius * (1.0 - 1e-12)) / r;
            start.x() = center.x() + dx * scale;
            start.y() = center.y() + dy * scale;
        }
    }
    return true;
}

struct BlockAccumulator {
    int64_t count = 0;
    Vector3R sum_v = Vector3R::Zero();
    Vector3R sum_b = Vector3R::Zero();
    WorkTensor defect;
    // Second moments of velocity (after Stage 1 path scaling) for exact thermal
    // energy variance along and perpendicular to the block magnetic axis.
    double vxx = 0.0;
    double vyy = 0.0;
    double vzz = 0.0;
    double vxy = 0.0;
    double vxz = 0.0;
    double vyz = 0.0;

    void add(const BlockAccumulator& other) noexcept {
        count += other.count;
        sum_v += other.sum_v;
        sum_b += other.sum_b;
        defect.add(other.defect);
        vxx += other.vxx;
        vyy += other.vyy;
        vzz += other.vzz;
        vxy += other.vxy;
        vxz += other.vxz;
        vyz += other.vyz;
    }
};

struct BlockTransform {
    Vector3R mean_v = Vector3R::Zero();
    Vector3R b_hat = Vector3R(0.0, 0.0, 1.0);
    double alpha_par = 1.0;
    double alpha_perp = 1.0;
    double radial_scale = 1.0;
    bool use_thermostat = false;
    bool use_radial = false;
};

struct CoarseBlockGrid {
    Vector3I block_size;
    Vector3I num_blocks;
    Vector3I shift;
    std::array<bool, 3> periodic;

    CoarseBlockGrid(const Vector3I& num_cells, int target_block, int step_index, const std::array<bool, 3>& is_periodic)
        : periodic(is_periodic) {
        for (int a = 0; a < 3; ++a) {
            const int n = std::max(1, num_cells[a]);
            const int b = std::clamp(target_block, 1, n);
            block_size[a] = b;
            if (periodic[a]) {
                num_blocks[a] = std::max(1, n / b);
                shift[a] = (num_blocks[a] > 1) ? (step_index % b) : 0;
            } else {
                const int raw_blocks = (n + b - 1) / b;
                shift[a] = (raw_blocks > 1) ? (step_index % b) : 0;
                num_blocks[a] = (n + shift[a] + b - 1) / b;
            }
        }
    }

    int total_blocks() const noexcept {
        return num_blocks.x() * num_blocks.y() * num_blocks.z();
    }

    int block_index(int bx, int by, int bz) const noexcept {
        return (bx * num_blocks.y() + by) * num_blocks.z() + bz;
    }

    int cell_to_block(const Vector3I& logical_cell, const Vector3I& num_cells) const noexcept {
        int coords[3];
        for (int a = 0; a < 3; ++a) {
            const int n = std::max(1, num_cells[a]);
            int c = logical_cell[a];
            if (periodic[a]) {
                c = ((c % n) + n) % n;
                const int shifted = (c + shift[a]) % n;
                coords[a] = std::min(shifted / block_size[a], num_blocks[a] - 1);
            } else {
                c = std::clamp(c, 0, n - 1);
                coords[a] = std::min((c + shift[a]) / block_size[a], num_blocks[a] - 1);
            }
        }
        return block_index(coords[0], coords[1], coords[2]);
    }
};

// Conservatively diffuse defect excess out of sparse/overloaded blocks into
// their 6-connected neighbors so no low-density boundary block blows up.
inline void diffuse_excess(std::vector<double>& defect, const std::vector<double>& capacity,
                           const CoarseBlockGrid& grid, double max_fraction, int iterations) {
    const int total = grid.total_blocks();
    if (total <= 1) {
        return;
    }
    std::vector<double> incoming(static_cast<size_t>(total), 0.0);
    for (int iter = 0; iter < iterations; ++iter) {
        bool any_over = false;
        std::fill(incoming.begin(), incoming.end(), 0.0);
        for (int bx = 0; bx < grid.num_blocks.x(); ++bx) {
            for (int by = 0; by < grid.num_blocks.y(); ++by) {
                for (int bz = 0; bz < grid.num_blocks.z(); ++bz) {
                    const int id = grid.block_index(bx, by, bz);
                    const double cap = max_fraction * capacity[static_cast<size_t>(id)];
                    const double val = defect[static_cast<size_t>(id)];
                    if (std::abs(val) <= cap) {
                        continue;
                    }
                    int neighbors[6];
                    double weights[6];
                    double weight_sum = 0.0;
                    int n_count = 0;
                    const int pos[3] = {bx, by, bz};
                    for (int axis = 0; axis < 3; ++axis) {
                        const int nb = grid.num_blocks[axis];
                        if (nb <= 1) {
                            continue;
                        }
                        for (int delta : {-1, 1}) {
                            int next = pos[axis] + delta;
                            if (grid.periodic[axis]) {
                                next = (next + nb) % nb;
                            } else if (next < 0 || next >= nb) {
                                continue;
                            }
                            int npos[3] = {bx, by, bz};
                            npos[axis] = next;
                            const int nid = grid.block_index(npos[0], npos[1], npos[2]);
                            const double ncap = capacity[static_cast<size_t>(nid)];
                            if (ncap > 0.0) {
                                neighbors[n_count] = nid;
                                weights[n_count] = ncap;
                                weight_sum += ncap;
                                ++n_count;
                            }
                        }
                    }
                    if (n_count == 0 || !(weight_sum > 0.0)) {
                        continue;
                    }
                    any_over = true;
                    const double excess = val - std::copysign(cap, val);
                    defect[static_cast<size_t>(id)] -= excess;
                    for (int n = 0; n < n_count; ++n) {
                        incoming[static_cast<size_t>(neighbors[n])] += excess * (weights[n] / weight_sum);
                    }
                }
            }
        }
        if (!any_over) {
            break;
        }
        for (int id = 0; id < total; ++id) {
            defect[static_cast<size_t>(id)] += incoming[static_cast<size_t>(id)];
        }
    }
}

template <ShapeFunction ShapeFn>
inline Result correct_with_diff(ParticlesArray& sp, const Field3d& predictor_electric, const Field3d& magnetic,
                                const Field3d& field_diff, double dt, const PathPolicy& policy,
                                const FieldBoundaryConditions& boundaries, int block_size, int step_index) {
    RECORD_TIMER;
    Result total;
    if (sp.is_neutral()) {
        return total;
    }

    const Domain& domain = sp.get_domain();
    const double qm = sp.charge() / sp.mass();
    const double qw = sp.charge() * sp.mpw();
    const double mw = sp.mass() * sp.mpw();
    const double half_dt = 0.5 * dt;
    const Vector3R charge_factors = sp.charge() * domain.cell_size() / (6.0 * half_dt) * sp.mpw();
    std::array<bool, 3> periodic = {boundaries.is_periodic(0), boundaries.is_periodic(1), boundaries.is_periodic(2)};

    const Vector3I num_cells = domain.num_cells();
    const CoarseBlockGrid block_grid(num_cells, block_size, step_index, periodic);
    const int n_blocks = block_grid.total_blocks();

    // Aggregate once per occupied cell. Storage scales with block count,
    // independent of the OpenMP team size.
    std::vector<BlockAccumulator> blocks(n_blocks);
    std::vector<std::mutex> block_mutex(n_blocks);

    double path_local = 0.0;
    double kinetic_before = 0.0;
    int64_t pooled = 0;

    // Pass 1: exact split dW_p = dW_p^(path) + dW_p^(field), apply clamped
    // radial path scaling in-place, and accumulate coarse-block moments.
#pragma omp parallel reduction(+ : path_local, kinetic_before, pooled)
    {
        // The fields are immutable throughout the pass. Cache a displaced
        // stencil across particles handled by this thread.
        std::optional<DualCellWorkField> fallback;
#pragma omp for schedule(dynamic, 64)
        for (int cell = 0; cell < sp.size(); ++cell) {
            std::vector<Particle>& particles = sp(cell);
            if (particles.empty()) {
                continue;
            }

            const Vector3I bin(domain.pos_sind(cell, Axis::X), domain.pos_sind(cell, Axis::Y),
                               domain.pos_sind(cell, Axis::Z));
            const Vector3I logical_cell = to_node_index(bin);
            const int b_id = block_grid.cell_to_block(logical_cell, num_cells);
            const DualCellWorkField cell_field(predictor_electric, field_diff, deposition_origin(logical_cell),
                                               domain.grid, periodic);
            BlockAccumulator cell_acc;

            for (Particle& p : particles) {
                const Vector3R v_before = p.velocity;
                const double k_before = 0.5 * mw * v_before.squaredNorm();
                kinetic_before += k_before;

                const Vector3R middle = p.coord - half_dt * v_before;
                const Vector3R coord = domain.to_cell_coordinates(middle);
                const Vector3I point_origin = checked_floor_index(coord);
                const Vector3I cell_origin = deposition_origin(point_origin);
                const Stencil3D<4> mid_shape = make_stencil_at<ShapeFn, 4>(coord, cell_origin);
                const Stencil3D<2> no = make_linear_stencil_at(coord, point_origin);
                const Stencil3D<2> sh = make_linear_stencil_at(coord, linear_half_shifted_origin(coord, point_origin),
                                                               Vector3R::Constant(0.5));
                Vector3R e_p;
                if constexpr (ShapeFn == Shape2) {
                    e_p = gather_quadratic_electric(predictor_electric, mid_shape, sh);
                } else {
                    e_p = interpolateE(predictor_electric, no, sh);
                }
                const Vector3R b_p = interpolateB(magnetic, no, sh);

                // Trial corrector passes never mutate particles. The committed
                // push uses the last fieldEp + external and this same gather.
                Particle first = p;
                borisPusher::update_vEB(first, qm, -1.0 * e_p, -1.0 * b_p, dt);
                const Vector3R old_velocity = first.velocity;

                Vector3R start = middle - half_dt * old_velocity;
                Vector3R mid = middle;
                unwrap_into_box(domain, periodic, start, mid);

                if (!reconstruct_start_in_domain(domain, periodic, start)) {
                    // Reflected during first half-drift: leave defect in exact remainder.
                    ++pooled;
                } else {
                    first.coord = mid;
                    WorkTensor pred_work;
                    WorkTensor diff_work;
                    two_path_dual_work<ShapeFn>(predictor_electric, field_diff, cell_field, fallback, domain, policy,
                                                charge_factors, start, first, middle, coord, mid_shape, p, pred_work,
                                                diff_work);

                    const Vector3R v_mid = 0.5 * (old_velocity + v_before);
                    cell_acc.defect.add(diff_work, half_dt);
                    const double dW_path = half_dt * pred_work.trace() - dt * qw * v_mid.dot(e_p);

                    constexpr double path_clamp_fraction = 0.25;
                    const double cap = path_clamp_fraction * k_before;
                    const double applied_path = (k_before > 0.0) ? std::clamp(dW_path, -cap, cap) : 0.0;
                    if (applied_path != 0.0) {
                        const double scale = std::sqrt(1.0 + applied_path / k_before);
                        p.velocity = scale * v_before;
                        path_local += applied_path;
                    }
                    const double overflow = dW_path - applied_path;
                    if (overflow != 0.0) {
                        const double frac = overflow / dW_path;
                        cell_acc.defect.add(pred_work, half_dt * frac);
                        for (int d = 0; d < 3; ++d) {
                            const int e = (d + 1) % 3;
                            cell_acc.defect.diagonal[d] -= frac * dt * qw * v_mid[d] * e_p[d];
                            cell_acc.defect.mixed[d] -= frac * dt * qw * (v_mid[d] * e_p[e] + v_mid[e] * e_p[d]);
                        }
                    }
                }

                // Accumulate post-Stage-1 moments for the block thermostat.
                const Vector3R& v = p.velocity;
                cell_acc.count += 1;
                cell_acc.sum_v += v;
                cell_acc.sum_b += b_p;
                cell_acc.vxx += v.x() * v.x();
                cell_acc.vyy += v.y() * v.y();
                cell_acc.vzz += v.z() * v.z();
                cell_acc.vxy += v.x() * v.y();
                cell_acc.vxz += v.x() * v.z();
                cell_acc.vyz += v.y() * v.z();
            }

            const std::lock_guard<std::mutex> lock(block_mutex[b_id]);
            blocks[b_id].add(cell_acc);
        }
    }

    // Build block thermal capacities and anisotropic defects wrt constant block b_hat.
    std::vector<BlockTransform> transforms(static_cast<size_t>(n_blocks));
    std::vector<double> d_par(static_cast<size_t>(n_blocks), 0.0);
    std::vector<double> d_perp(static_cast<size_t>(n_blocks), 0.0);
    std::vector<double> k_par(static_cast<size_t>(n_blocks), 0.0);
    std::vector<double> k_perp(static_cast<size_t>(n_blocks), 0.0);
    std::vector<double> k_tot_blocks(static_cast<size_t>(n_blocks), 0.0);
    std::vector<unsigned char> magnetized(static_cast<size_t>(n_blocks), false);

#pragma omp parallel for
    for (int b = 0; b < n_blocks; ++b) {
        const BlockAccumulator& acc = blocks[static_cast<size_t>(b)];
        BlockTransform& tr = transforms[static_cast<size_t>(b)];
        if (acc.count == 0) {
            continue;
        }
        const double inv_n = 1.0 / static_cast<double>(acc.count);
        tr.mean_v = inv_n * acc.sum_v;
        const double k_tot = 0.5 * mw * (acc.vxx + acc.vyy + acc.vzz);
        k_tot_blocks[static_cast<size_t>(b)] = k_tot;

        const double b_avg_norm = acc.sum_b.norm() * inv_n;
        if (b_avg_norm > 1e-12) {
            tr.b_hat = acc.sum_b / acc.sum_b.norm();
            magnetized[static_cast<size_t>(b)] = true;
        } else {
            tr.b_hat = Vector3R(0.0, 0.0, 1.0);
            magnetized[static_cast<size_t>(b)] = false;
        }

        const double d_total = acc.defect.trace();
        if (acc.count >= 2 && k_tot > 0.0) {
            const double u2 = tr.mean_v.squaredNorm();
            const double k_th_tot = 0.5 * mw * ((acc.vxx + acc.vyy + acc.vzz) - static_cast<double>(acc.count) * u2);
            if (k_th_tot > 1e-10 * k_tot) {
                if (magnetized[static_cast<size_t>(b)]) {
                    const double bx = tr.b_hat.x();
                    const double by = tr.b_hat.y();
                    const double bz = tr.b_hat.z();
                    const double sum_vpar2 = bx * bx * acc.vxx + by * by * acc.vyy + bz * bz * acc.vzz +
                                             2.0 * (bx * by * acc.vxy + bx * bz * acc.vxz + by * bz * acc.vyz);
                    const double u_par = tr.mean_v.dot(tr.b_hat);
                    const double kp =
                        std::max(0.0, 0.5 * mw * (sum_vpar2 - static_cast<double>(acc.count) * u_par * u_par));
                    const double kperp = std::max(0.0, k_th_tot - kp);
                    k_par[static_cast<size_t>(b)] = kp;
                    k_perp[static_cast<size_t>(b)] = kperp;
                    const double dp = acc.defect.parallel(tr.b_hat);
                    d_par[static_cast<size_t>(b)] = dp;
                    d_perp[static_cast<size_t>(b)] = d_total - dp;
                } else {
                    // Unmagnetized block: keep isotropic momentum-preserving thermostat.
                    k_par[static_cast<size_t>(b)] = k_th_tot;
                    k_perp[static_cast<size_t>(b)] = 0.0;
                    d_par[static_cast<size_t>(b)] = d_total;
                    d_perp[static_cast<size_t>(b)] = 0.0;
                }
            } else {
                // Nearly zero-temperature beam block: keep defect in d_par for radial fallback or diffusion.
                d_par[static_cast<size_t>(b)] = d_total;
            }
        } else {
            d_par[static_cast<size_t>(b)] = d_total;
        }
    }

    // Conservatively diffuse excess from sparse/boundary blocks to neighbors.
    diffuse_excess(d_par, k_par, block_grid, 0.1, 3);
    diffuse_excess(d_perp, k_perp, block_grid, 0.1, 3);

    double block_local = 0.0;
#pragma omp parallel for reduction(+ : block_local)
    for (int b = 0; b < n_blocks; ++b) {
        const size_t idx = static_cast<size_t>(b);
        const BlockAccumulator& acc = blocks[idx];
        BlockTransform& tr = transforms[idx];
        if (acc.count == 0) {
            continue;
        }

        const double kp = k_par[idx];
        const double kperp = k_perp[idx];
        const double dp = d_par[idx];
        const double dperp = d_perp[idx];
        const double d_sum = dp + dperp;

        // Try the directional transform, then share across thermal
        // components, then use total kinetic energy. Leave any excess to
        // the species balance. Bound heating and cooling symmetrically.
        constexpr double limit = 0.75;
        const double thermal = kp + kperp;
        if (magnetized[idx] && kp > 0.0 && kperp > 0.0 && std::abs(dp) <= limit * kp &&
            std::abs(dperp) <= limit * kperp) {
            tr.alpha_par = std::sqrt(1.0 + dp / kp);
            tr.alpha_perp = std::sqrt(1.0 + dperp / kperp);
            tr.use_thermostat = true;
            block_local += d_sum;
        } else if (thermal > 0.0 && std::abs(d_sum) <= limit * thermal) {
            tr.alpha_par = std::sqrt(1.0 + d_sum / thermal);
            tr.alpha_perp = tr.alpha_par;
            tr.use_thermostat = true;
            block_local += d_sum;
        } else if (k_tot_blocks[idx] > 0.0) {
            const double cap = limit * k_tot_blocks[idx];
            const double applied = std::clamp(d_sum, -cap, cap);
            tr.radial_scale = std::sqrt(1.0 + applied / k_tot_blocks[idx]);
            tr.use_radial = true;
            block_local += applied;
        }
    }

    // Pass 2: lightweight streaming velocity update + exact post-correction kinetic energy.
    double kinetic_after = 0.0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : kinetic_after)
    for (int cell = 0; cell < sp.size(); ++cell) {
        std::vector<Particle>& particles = sp(cell);
        if (particles.empty()) {
            continue;
        }

        const Vector3I bin(domain.pos_sind(cell, Axis::X), domain.pos_sind(cell, Axis::Y),
                           domain.pos_sind(cell, Axis::Z));
        const int b_id = block_grid.cell_to_block(to_node_index(bin), num_cells);
        const BlockTransform& tr = transforms[static_cast<size_t>(b_id)];

        if (tr.use_thermostat) {
            const Vector3R u = tr.mean_v;
            const Vector3R b_hat = tr.b_hat;
            const double a_par = tr.alpha_par;
            const double a_perp = tr.alpha_perp;
            const double diff_alpha = a_par - a_perp;
            for (Particle& p : particles) {
                const Vector3R dv = p.velocity - u;
                if (diff_alpha != 0.0) {
                    const double dv_par = dv.dot(b_hat);
                    p.velocity = u + a_perp * dv + (diff_alpha * dv_par) * b_hat;
                } else {
                    p.velocity = u + a_perp * dv;
                }
                kinetic_after += 0.5 * mw * p.velocity.squaredNorm();
            }
        } else if (tr.use_radial) {
            const double scale = tr.radial_scale;
            for (Particle& p : particles) {
                p.velocity = scale * p.velocity;
                kinetic_after += 0.5 * mw * p.velocity.squaredNorm();
            }
        } else {
            for (const Particle& p : particles) {
                kinetic_after += 0.5 * mw * p.velocity.squaredNorm();
            }
        }
    }

    total.path_local = path_local;
    total.block_local = block_local;
    total.kinetic_before = kinetic_before;
    total.kinetic_after = kinetic_after;
    total.pooled = pooled;
    return total;
}

template <ShapeFunction ShapeFn>
inline Result correct(ParticlesArray& sp, const Field3d& predictor_electric, const Field3d& magnetic,
                      const Field3d& corrected_electric, double dt, const PathPolicy& policy,
                      const FieldBoundaryConditions& boundaries, int block_size, int step_index) {
    if (sp.is_neutral()) {
        return {};
    }
    const Field3d field_diff = corrected_electric - predictor_electric;
    return correct_with_diff<ShapeFn>(sp, predictor_electric, magnetic, field_diff, dt, policy, boundaries, block_size,
                                      step_index);
}

}   // namespace ecsimCorrSplitLocal
