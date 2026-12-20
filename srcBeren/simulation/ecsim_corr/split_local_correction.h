#pragma once

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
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
// Stage 1 (per-particle path defect): dW_p^(path) vanishes identically in the
// cold linear limit with the compatible quadratic force, so applying it
// per-particle radially (clamped to +/- 25% of K_p, overflow passed to Stage 2)
// introduces zero linear anti-damping while suppressing finite-path
// electrostatic noise and keeping hot/cold populations isolated.
//
// Stage 2 (local ensemble field defect): dW_p^(field) plus any Stage 1 overflow
// is aggregated on cyclically shifted coarse blocks (default 4^3 cells) and
// applied via a momentum-preserving anisotropic thermostat relative to the
// block mean velocity u_b and block-mean magnetic direction b_b:
//   v'_p = u_b + alpha_par * dv_par + alpha_perp * dv_perp.
// Because sum_{p in b} dW_p^(field) = O(|E_bar - E'|^2), Stage 2 also has zero
// linear anti-damping while preserving local momentum, anisotropy, and spatial
// locality. Sparse boundary blocks diffuse excess conservatively to neighboring
// blocks; any tiny residual (wall-masked or first-half-reflected paths) is
// closed to machine precision by a species remainder factor.
namespace ecsimCorrSplitLocal {

struct Result {
    double path_local = 0.0;
    double block_local = 0.0;
    double kinetic_before = 0.0;
    double kinetic_after = 0.0;
    int64_t pooled = 0;
};

// Packed 3x3x4x4 field planes for a single midpoint cell stencil origin,
// storing E' (pred) and E_bar - E' (diff) side by side so both work
// contractions share the same Esirkepov prefix weights.
struct DualCellWorkField {
    Vector3I origin;
    alignas(64) double pred_planes[3][3][4][4];
    alignas(64) double diff_planes[3][3][4][4];

    DualCellWorkField(const Field3d& predictor, const Field3d& field_diff, const Vector3I& stencil_origin,
                      const Grid& grid, const std::array<bool, 3>& periodic)
        : origin(stencil_origin) {
        const Vector3I base = to_storage_index(origin);
        const Vector3I sizes = predictor.sizes();
        std::array<std::array<int, 4>, 3> nodes;
        for (int axis = 0; axis < 3; ++axis) {
            for (int offset = 0; offset < 4; ++offset) {
                const int idx = base[axis] + offset;
                const bool wrapped = periodic[axis] && (idx < 0 || idx >= sizes[axis]);
                nodes[axis][offset] = wrapped ? grid.periodic_node_owner(idx, axis) : idx;
            }
        }
        auto sample = [&](const Field3d& field, int x, int y, int z, Axis axis) -> double {
            const int i = nodes[0][x];
            const int j = nodes[1][y];
            const int k = nodes[2][z];
            return field.checkIndex(i, j, k, static_cast<int>(axis)) ? field(i, j, k, axis) : 0.0;
        };
        for (int plane = 0; plane < 3; ++plane) {
            for (int u = 0; u < 4; ++u) {
                for (int v = 0; v < 4; ++v) {
                    pred_planes[0][plane][u][v] = sample(predictor, plane, u, v, Axis::X);
                    pred_planes[1][plane][u][v] = sample(predictor, v, plane, u, Axis::Y);
                    pred_planes[2][plane][u][v] = sample(predictor, u, v, plane, Axis::Z);
                    diff_planes[0][plane][u][v] = sample(field_diff, plane, u, v, Axis::X);
                    diff_planes[1][plane][u][v] = sample(field_diff, v, plane, u, Axis::Y);
                    diff_planes[2][plane][u][v] = sample(field_diff, u, v, plane, Axis::Z);
                }
            }
        }
    }

    void accumulate_work(const Stencil3D<4>& start, const Stencil3D<4>& end, const Vector3R& charge_factors,
                         Vector3R& pred_work, Vector3R& diff_work) const {
        for (int d = 0; d < 3; ++d) {
            const Axis along = static_cast<Axis>(d);
            const Axis across_u = static_cast<Axis>((d + 1) % 3);
            const Axis across_v = static_cast<Axis>((d + 2) % 3);
            const double p0 = start(0, along) - end(0, along);
            const double p1 = p0 + (start(1, along) - end(1, along));
            const double p2 = p1 + (start(2, along) - end(2, along));
            const double (&ep)[3][4][4] = pred_planes[d];
            const double (&ed)[3][4][4] = diff_planes[d];
            double sum_p[4] = {};
            double sum_d[4] = {};
            for (int u = 0; u < 4; ++u) {
                const double start_weight = 2.0 * start(u, across_u) + end(u, across_u);
                const double end_weight = 2.0 * end(u, across_u) + start(u, across_u);
#pragma omp simd
                for (int v = 0; v < 4; ++v) {
                    const double transverse = start_weight * start(v, across_v) + end_weight * end(v, across_v);
                    sum_p[v] += transverse * (p0 * ep[0][u][v] + p1 * ep[1][u][v] + p2 * ep[2][u][v]);
                    sum_d[v] += transverse * (p0 * ed[0][u][v] + p1 * ed[1][u][v] + p2 * ed[2][u][v]);
                }
            }
            pred_work[d] += charge_factors[d] * (sum_p[0] + sum_p[1] + sum_p[2] + sum_p[3]);
            diff_work[d] += charge_factors[d] * (sum_d[0] + sum_d[1] + sum_d[2] + sum_d[3]);
        }
    }
};

// Single-field cell work contraction for first-half absorbed particles.
struct SingleCellWorkField {
    Vector3I origin;
    alignas(64) double planes[3][3][4][4];

    SingleCellWorkField(const Field3d& field, const Vector3I& stencil_origin, const Grid& grid,
                        const std::array<bool, 3>& periodic)
        : origin(stencil_origin) {
        const Vector3I base = to_storage_index(origin);
        const Vector3I sizes = field.sizes();
        std::array<std::array<int, 4>, 3> nodes;
        for (int axis = 0; axis < 3; ++axis) {
            for (int offset = 0; offset < 4; ++offset) {
                const int idx = base[axis] + offset;
                const bool wrapped = periodic[axis] && (idx < 0 || idx >= sizes[axis]);
                nodes[axis][offset] = wrapped ? grid.periodic_node_owner(idx, axis) : idx;
            }
        }
        auto sample = [&](int x, int y, int z, Axis axis) -> double {
            const int i = nodes[0][x];
            const int j = nodes[1][y];
            const int k = nodes[2][z];
            return field.checkIndex(i, j, k, static_cast<int>(axis)) ? field(i, j, k, axis) : 0.0;
        };
        for (int plane = 0; plane < 3; ++plane) {
            for (int u = 0; u < 4; ++u) {
                for (int v = 0; v < 4; ++v) {
                    planes[0][plane][u][v] = sample(plane, u, v, Axis::X);
                    planes[1][plane][u][v] = sample(v, plane, u, Axis::Y);
                    planes[2][plane][u][v] = sample(u, v, plane, Axis::Z);
                }
            }
        }
    }

    double work(const Stencil3D<4>& start, const Stencil3D<4>& end, const Vector3R& charge_factors) const {
        double total = 0.0;
        for (int d = 0; d < 3; ++d) {
            const Axis along = static_cast<Axis>(d);
            const Axis across_u = static_cast<Axis>((d + 1) % 3);
            const Axis across_v = static_cast<Axis>((d + 2) % 3);
            const double p0 = start(0, along) - end(0, along);
            const double p1 = p0 + (start(1, along) - end(1, along));
            const double p2 = p1 + (start(2, along) - end(2, along));
            const double (&e)[3][4][4] = planes[d];
            double sums[4] = {};
            for (int u = 0; u < 4; ++u) {
                const double start_weight = 2.0 * start(u, across_u) + end(u, across_u);
                const double end_weight = 2.0 * end(u, across_u) + start(u, across_u);
#pragma omp simd
                for (int v = 0; v < 4; ++v) {
                    const double transverse = start_weight * start(v, across_v) + end_weight * end(v, across_v);
                    sums[v] += transverse * (p0 * e[0][u][v] + p1 * e[1][u][v] + p2 * e[2][u][v]);
                }
            }
            total += charge_factors[d] * (sums[0] + sums[1] + sums[2] + sums[3]);
        }
        return total;
    }
};

template <ShapeFunction ShapeFn>
inline double single_path_work(const Field3d& field, const Vector3R& start, const Particle& trial, const Domain& domain,
                               const PathPolicy& policy, const Vector3R& charge_factors) {
    constexpr int SMAX = 4;
    const Stencil3D<SMAX> start_shape = make_deposition_stencil<ShapeFn, SMAX>(domain.to_cell_coordinates(start));
    double work = 0.0;
    visit_current_path<ShapeFn>(start_shape, start, trial, domain, policy,
                                [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool) {
                                    const SingleCellWorkField cell_field(field, a.origin, domain.grid, policy.periodic);
                                    work += cell_field.work(a, b, charge_factors);
                                });
    return work;
}

template <ShapeFunction ShapeFn>
inline void dual_path_work(const Field3d& predictor, const Field3d& field_diff, const DualCellWorkField& cell_field,
                           const Vector3R& start, const Particle& trial, const Domain& domain, const PathPolicy& policy,
                           const Vector3R& charge_factors, Vector3R& pred_work, Vector3R& diff_work) {
    constexpr int SMAX = 4;
    const Stencil3D<SMAX> start_shape = make_deposition_stencil<ShapeFn, SMAX>(domain.to_cell_coordinates(start));
    visit_current_path<ShapeFn>(
        start_shape, start, trial, domain, policy, [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool) {
            if (cell_field.origin == a.origin) {
                cell_field.accumulate_work(a, b, charge_factors, pred_work, diff_work);
                return;
            }
            const DualCellWorkField local(predictor, field_diff, a.origin, domain.grid, policy.periodic);
            local.accumulate_work(a, b, charge_factors, pred_work, diff_work);
        });
}

template <ShapeFunction ShapeFn>
inline Stencil3D<4> fitted_shape(const Vector3R& coord, const Vector3I& origin) {
    if constexpr (ShapeFn != Shape2)
        return make_stencil_at<ShapeFn, 4>(coord, origin);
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
                               const Domain& domain, const PathPolicy& policy, const Vector3R& charge_factors,
                               const Vector3R& start, const Particle& first, const Vector3R& middle,
                               const Vector3R& mid_coord, const Particle& last, Vector3R& pred_work,
                               Vector3R& diff_work) {
    pred_work = Vector3R::Zero();
    diff_work = Vector3R::Zero();
    const Stencil3D<4> mid_shape = fitted_shape<ShapeFn>(mid_coord, deposition_origin(mid_coord));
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
    dual_path_work<ShapeFn>(predictor, field_diff, cell, start, first, domain, policy, charge_factors, pred_work,
                            diff_work);
    dual_path_work<ShapeFn>(predictor, field_diff, cell, middle, last, domain, policy, charge_factors, pred_work,
                            diff_work);
}

inline void unwrap_into_box(const Domain& domain, const std::array<bool, 3>& periodic, Vector3R& start, Vector3R& end) {
    const Vector3R lower = domain.geom.box_min;
    const Vector3R upper = domain.geom.box_max;
    for (int a = 0; a < 3; ++a) {
        if (!periodic[a])
            continue;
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

struct BlockAccumulator {
    int64_t count = 0;
    Vector3R sum_v = Vector3R::Zero();
    Vector3R sum_b = Vector3R::Zero();
    Vector3R defect_vec = Vector3R::Zero();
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
        defect_vec += other.defect_vec;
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
    if (total <= 1)
        return;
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
                    if (std::abs(val) <= cap)
                        continue;
                    int neighbors[6];
                    double weights[6];
                    double weight_sum = 0.0;
                    int n_count = 0;
                    const int pos[3] = {bx, by, bz};
                    for (int axis = 0; axis < 3; ++axis) {
                        const int nb = grid.num_blocks[axis];
                        if (nb <= 1)
                            continue;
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
                    if (n_count == 0 || !(weight_sum > 0.0))
                        continue;
                    any_over = true;
                    const double excess = val - std::copysign(cap, val);
                    defect[static_cast<size_t>(id)] -= excess;
                    for (int n = 0; n < n_count; ++n)
                        incoming[static_cast<size_t>(neighbors[n])] += excess * (weights[n] / weight_sum);
                }
            }
        }
        if (!any_over)
            break;
        for (int id = 0; id < total; ++id) defect[static_cast<size_t>(id)] += incoming[static_cast<size_t>(id)];
    }
}

template <ShapeFunction ShapeFn>
inline Result correct(ParticlesArray& sp, const Field3d& predictor_electric, const Field3d& magnetic,
                      const Field3d& corrected_electric, double dt, const PathPolicy& policy,
                      const FieldBoundaryConditions& boundaries, int block_size, int step_index) {
    RECORD_TIMER;
    Result total;
    if (sp.is_neutral())
        return total;

    const Domain& domain = sp.get_domain();
    const double qm = sp.charge() / sp.mass();
    const double qw = sp.charge() * sp.mpw();
    const double mw = sp.mass() * sp.mpw();
    const double half_dt = 0.5 * dt;
    const Vector3R charge_factors = sp.charge() * domain.cell_size() / (6.0 * half_dt) * sp.mpw();
    const std::array<bool, 3> periodic = {boundaries.is_periodic(0), boundaries.is_periodic(1),
                                          boundaries.is_periodic(2)};
    bool periodic_flags[3] = {periodic[0], periodic[1], periodic[2]};

    const Field3d field_diff = corrected_electric - predictor_electric;
    const Vector3I num_cells = domain.num_cells();
    const CoarseBlockGrid block_grid(num_cells, block_size, step_index, periodic);
    const int n_blocks = block_grid.total_blocks();

    const int max_threads = omp_get_max_threads();
    std::vector<std::vector<BlockAccumulator>> thread_blocks(
        static_cast<size_t>(max_threads), std::vector<BlockAccumulator>(static_cast<size_t>(n_blocks)));

    double path_local = 0.0;
    double kinetic_before = 0.0;
    int64_t pooled = 0;

    // Pass 1: exact split dW_p = dW_p^(path) + dW_p^(field), apply clamped
    // radial path scaling in-place, and accumulate coarse-block moments.
#pragma omp parallel reduction(+ : path_local, kinetic_before, pooled)
    {
        const int tid = omp_get_thread_num();
        std::vector<BlockAccumulator>& local_blocks = thread_blocks[static_cast<size_t>(tid)];

#pragma omp for schedule(dynamic, 64)
        for (int cell = 0; cell < sp.size(); ++cell) {
            std::vector<Particle>& particles = sp(cell);
            if (particles.empty())
                continue;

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
                if constexpr (ShapeFn == Shape2)
                    e_p = gather_quadratic_electric(predictor_electric, mid_shape, sh);
                else
                    e_p = interpolateE(predictor_electric, no, sh);
                const Vector3R b_p = interpolateB(magnetic, no, sh);

                Particle first = p;
                borisPusher::update_vEB(first, qm, -1.0 * e_p, -1.0 * b_p, dt);
                const Vector3R old_velocity = first.velocity;

                Vector3R start = middle - half_dt * old_velocity;
                Vector3R mid = middle;
                unwrap_into_box(domain, periodic, start, mid);

                Vector3R dW_rem_vec = Vector3R::Zero();
                if (!domain.geom.contains(start, periodic_flags)) {
                    // Reflected during first half-drift: leave defect in exact remainder.
                    ++pooled;
                } else {
                    first.coord = mid;
                    Vector3R pred_work;
                    Vector3R diff_work;
                    two_path_dual_work<ShapeFn>(predictor_electric, field_diff, cell_field, domain, policy,
                                                charge_factors, start, first, middle, coord, p, pred_work, diff_work);

                    const Vector3R v_mid = 0.5 * (old_velocity + v_before);
                    const Vector3R w_boris_comp(dt * qw * v_mid.x() * e_p.x(), dt * qw * v_mid.y() * e_p.y(),
                                                dt * qw * v_mid.z() * e_p.z());
                    const Vector3R dW_path_comp = half_dt * pred_work - w_boris_comp;
                    const Vector3R dW_field_comp = half_dt * diff_work;
                    const double dW_path = dW_path_comp.x() + dW_path_comp.y() + dW_path_comp.z();

                    constexpr double path_clamp_fraction = 0.25;
                    const double cap = path_clamp_fraction * k_before;
                    const double applied_path = (k_before > 0.0) ? std::clamp(dW_path, -cap, cap) : 0.0;
                    if (applied_path != 0.0) {
                        const double scale = std::sqrt(1.0 + applied_path / k_before);
                        p.velocity = scale * v_before;
                        path_local += applied_path;
                    }
                    const double overflow = dW_path - applied_path;
                    if (overflow != 0.0 && std::abs(dW_path) > 0.0) {
                        const double frac = overflow / dW_path;
                        dW_rem_vec = dW_field_comp + frac * dW_path_comp;
                    } else {
                        dW_rem_vec = dW_field_comp;
                    }
                }

                // Accumulate post-Stage-1 moments for the block thermostat.
                const Vector3R& v = p.velocity;
                cell_acc.count += 1;
                cell_acc.sum_v += v;
                cell_acc.sum_b += b_p;
                cell_acc.defect_vec += dW_rem_vec;
                cell_acc.vxx += v.x() * v.x();
                cell_acc.vyy += v.y() * v.y();
                cell_acc.vzz += v.z() * v.z();
                cell_acc.vxy += v.x() * v.y();
                cell_acc.vxz += v.x() * v.z();
                cell_acc.vyz += v.y() * v.z();
            }

            local_blocks[static_cast<size_t>(b_id)].add(cell_acc);
        }
    }

    // Merge thread-local block accumulators.
    std::vector<BlockAccumulator> blocks(static_cast<size_t>(n_blocks));
    for (int tid = 0; tid < max_threads; ++tid) {
        for (int b = 0; b < n_blocks; ++b) {
            blocks[static_cast<size_t>(b)].add(thread_blocks[static_cast<size_t>(tid)][static_cast<size_t>(b)]);
        }
    }

    // Build block thermal capacities and anisotropic defects wrt constant block b_hat.
    std::vector<BlockTransform> transforms(static_cast<size_t>(n_blocks));
    std::vector<double> d_par(static_cast<size_t>(n_blocks), 0.0);
    std::vector<double> d_perp(static_cast<size_t>(n_blocks), 0.0);
    std::vector<double> k_par(static_cast<size_t>(n_blocks), 0.0);
    std::vector<double> k_perp(static_cast<size_t>(n_blocks), 0.0);
    std::vector<double> k_tot_blocks(static_cast<size_t>(n_blocks), 0.0);
    std::vector<bool> magnetized(static_cast<size_t>(n_blocks), false);

    for (int b = 0; b < n_blocks; ++b) {
        const BlockAccumulator& acc = blocks[static_cast<size_t>(b)];
        BlockTransform& tr = transforms[static_cast<size_t>(b)];
        if (acc.count == 0)
            continue;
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

        const double d_total = acc.defect_vec.x() + acc.defect_vec.y() + acc.defect_vec.z();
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
                    const double dp =
                        bx * bx * acc.defect_vec.x() + by * by * acc.defect_vec.y() + bz * bz * acc.defect_vec.z();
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
    for (int b = 0; b < n_blocks; ++b) {
        const size_t idx = static_cast<size_t>(b);
        const BlockAccumulator& acc = blocks[idx];
        BlockTransform& tr = transforms[idx];
        if (acc.count == 0)
            continue;

        const double kp = k_par[idx];
        const double kperp = k_perp[idx];
        const double dp = d_par[idx];
        const double dperp = d_perp[idx];
        const double d_sum = dp + dperp;

        if (acc.count >= 2 && (kp + kperp) > 0.0) {
            if (magnetized[idx]) {
                const bool par_ok = (kp > 0.0) && (1.0 + dp / kp > 0.25);
                const bool perp_ok = (kperp > 0.0) && (1.0 + dperp / kperp > 0.25);
                if (par_ok && perp_ok) {
                    tr.alpha_par = std::sqrt(1.0 + dp / kp);
                    tr.alpha_perp = std::sqrt(1.0 + dperp / kperp);
                    tr.use_thermostat = true;
                    block_local += d_sum;
                } else if (1.0 + d_sum / (kp + kperp) > 0.25) {
                    // Fallback to isotropic momentum-preserving scaling within the block.
                    const double alpha = std::sqrt(1.0 + d_sum / (kp + kperp));
                    tr.alpha_par = alpha;
                    tr.alpha_perp = alpha;
                    tr.use_thermostat = true;
                    block_local += d_sum;
                } else if (k_tot_blocks[idx] > 0.0 && 1.0 + d_sum / k_tot_blocks[idx] > 0.25) {
                    tr.radial_scale = std::sqrt(1.0 + d_sum / k_tot_blocks[idx]);
                    tr.use_radial = true;
                    block_local += d_sum;
                }
            } else {
                if (1.0 + d_sum / kp > 0.25) {
                    const double alpha = std::sqrt(1.0 + d_sum / kp);
                    tr.alpha_par = alpha;
                    tr.alpha_perp = alpha;
                    tr.use_thermostat = true;
                    block_local += d_sum;
                } else if (k_tot_blocks[idx] > 0.0 && 1.0 + d_sum / k_tot_blocks[idx] > 0.25) {
                    tr.radial_scale = std::sqrt(1.0 + d_sum / k_tot_blocks[idx]);
                    tr.use_radial = true;
                    block_local += d_sum;
                }
            }
        } else if (k_tot_blocks[idx] > 0.0 && 1.0 + d_sum / k_tot_blocks[idx] > 0.25) {
            // Cold beam or 1-particle block: safe radial scaling without momentum singularity.
            tr.radial_scale = std::sqrt(1.0 + d_sum / k_tot_blocks[idx]);
            tr.use_radial = true;
            block_local += d_sum;
        }
    }

    // Pass 2: lightweight streaming velocity update + exact post-correction kinetic energy.
    double kinetic_after = 0.0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : kinetic_after)
    for (int cell = 0; cell < sp.size(); ++cell) {
        std::vector<Particle>& particles = sp(cell);
        if (particles.empty())
            continue;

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

}   // namespace ecsimCorrSplitLocal
