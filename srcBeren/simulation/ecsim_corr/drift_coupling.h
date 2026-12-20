#pragma once

#include <omp.h>

#include <algorithm>
#include <array>
#include <exception>
#include <numeric>
#include <stdexcept>

#include "coupling/current.h"
#include "drift_guide.h"
#include "guiding_center.h"
#include "simulation/boundary_conditions.h"

namespace corr_drift {

// Cell-local buffer for magnetization deposition: accumulates all particles in
// one cell without atomics and flushes once per cell. Collapses 1-cell periodic
// axes so 1D/2D runs clear and flush only the active slice.
struct MomentBuffer {
    static constexpr int extent = 6;
    std::array<int, 3> active{extent, extent, extent};
    alignas(64) std::array<double, 3 * extent * extent * extent> data{};

    void configure(const Domain& domain, const std::array<bool, 3>& periodic) noexcept {
        for (int a = 0; a < 3; ++a) {
            active[a] = (periodic[a] && domain.num_cells(a) <= 1) ? 1 : extent;
        }
    }

    int flat_index(int i, int j, int k, int c) const noexcept {
        return ((i * active[1] + j) * active[2] + k) * 3 + c;
    }

    double& operator()(int i, int j, int k, int c) noexcept {
        return data[static_cast<size_t>(flat_index(i, j, k, c))];
    }

    double operator()(int i, int j, int k, int c) const noexcept {
        return data[static_cast<size_t>(flat_index(i, j, k, c))];
    }

    void zero() noexcept {
        const size_t used = static_cast<size_t>(3 * active[0] * active[1] * active[2]);
        std::fill_n(data.begin(), used, 0.0);
    }
};

// M = -sum mpw mu b_hat S2_B, the exact transpose of quadratic face gather.
// Out-of-storage indices on non-periodic axes are skipped.
inline void deposit_moment(Field3d& moment, const MagneticPoint& s, const Vector3R& value) {
    const Vector3I sizes = moment.sizes();
    const int nx = s.axis[0].count;
    const int ny = s.axis[1].count;
    const int nz = s.axis[2].count;
    for (int c = 0; c < 3; ++c) {
        if (value[c] == 0.0) {
            continue;
        }
        const int sx = c == 0 ? 0 : 1;
        const int sy = c == 1 ? 0 : 1;
        const int sz = c == 2 ? 0 : 1;
        const std::array<int, 3>& ix = s.axis[0].index[sx];
        const std::array<int, 3>& iy = s.axis[1].index[sy];
        const std::array<int, 3>& iz = s.axis[2].index[sz];
        const std::array<double, 3>& wx = s.axis[0].weight[sx];
        const std::array<double, 3>& wy = s.axis[1].weight[sy];
        const std::array<double, 3>& wz = s.axis[2].weight[sz];
        for (int i = 0; i < nx; ++i) {
            if (ix[i] < 0 || ix[i] >= sizes.x()) {
                continue;
            }
            for (int j = 0; j < ny; ++j) {
                if (iy[j] < 0 || iy[j] >= sizes.y()) {
                    continue;
                }
                for (int k = 0; k < nz; ++k) {
                    if (iz[k] < 0 || iz[k] >= sizes.z()) {
                        continue;
                    }
                    const double contribution = value[c] * wx[i] * wy[j] * wz[k];
#pragma omp atomic update
                    moment(ix[i], iy[j], iz[k], c) += contribution;
                }
            }
        }
    }
}

// Accumulate one dipole into a cell-local MomentBuffer when its unwrapped S2
// stencil fits in [buffer_origin, buffer_origin + extent). Returns false if
// the endpoint left the cell buffer and must fall back to atomic scatter.
inline bool try_accumulate_moment_buffer(MomentBuffer& buffer, const Vector3I& buffer_origin, const Vector3R& position,
                                         const Vector3R& value, const Domain& domain) {
    const Vector3R r = domain.to_cell_coordinates(position);
    std::array<int, 3> count{};
    std::array<std::array<std::array<int, 3>, 2>, 3> local_idx{};
    std::array<std::array<std::array<double, 3>, 2>, 3> weight{};
    for (int axis = 0; axis < 3; ++axis) {
        if (buffer.active[axis] == 1) {
            count[axis] = 1;
            for (int shift = 0; shift < 2; ++shift) {
                local_idx[axis][shift][0] = 0;
                weight[axis][shift][0] = 1.0;
            }
            continue;
        }
        count[axis] = 3;
        for (int shift = 0; shift < 2; ++shift) {
            const double u = r[axis] - (shift == 1 ? 0.5 : 0.0);
            const int center = checked_floor_index(u + 0.5);
            const int first = center - 1 - buffer_origin[axis];
            if (first < 0 || first + 2 >= buffer.active[axis]) {
                return false;
            }
            const double d = u - center;
            local_idx[axis][shift][0] = first;
            local_idx[axis][shift][1] = first + 1;
            local_idx[axis][shift][2] = first + 2;
            weight[axis][shift][0] = 0.5 * (0.5 - d) * (0.5 - d);
            weight[axis][shift][1] = 0.75 - d * d;
            weight[axis][shift][2] = 0.5 * (0.5 + d) * (0.5 + d);
        }
    }
    for (int c = 0; c < 3; ++c) {
        if (value[c] == 0.0) {
            continue;
        }
        const int sx = c == 0 ? 0 : 1;
        const int sy = c == 1 ? 0 : 1;
        const int sz = c == 2 ? 0 : 1;
        for (int i = 0; i < count[0]; ++i) {
            const int bi = local_idx[0][sx][i];
            const double vx = value[c] * weight[0][sx][i];
            for (int j = 0; j < count[1]; ++j) {
                const int bj = local_idx[1][sy][j];
                const double vxy = vx * weight[1][sy][j];
                for (int k = 0; k < count[2]; ++k) {
                    const int bk = local_idx[2][sz][k];
                    buffer(bi, bj, bk, c) += vxy * weight[2][sz][k];
                }
            }
        }
    }
    return true;
}

inline void flush_moment_buffer(Field3d& moment, const MomentBuffer& buffer, const Vector3I& buffer_origin,
                                const Grid& grid, const std::array<bool, 3>& periodic) {
    const Vector3I sizes = moment.sizes();
    const Vector3I storage_origin = to_storage_index(buffer_origin);
    std::array<std::array<int, MomentBuffer::extent>, 3> nodes{};
    for (int axis = 0; axis < 3; ++axis) {
        if (buffer.active[axis] == 1) {
            nodes[axis][0] = GHOST_CELLS;
            continue;
        }
        for (int offset = 0; offset < buffer.active[axis]; ++offset) {
            const int raw = storage_origin[axis] + offset;
            if (periodic[axis]) {
                nodes[axis][offset] = grid.periodic_node_owner(raw, axis);
            } else {
                nodes[axis][offset] = (raw >= 0 && raw < sizes[axis]) ? raw : -1;
            }
        }
    }
    for (int i = 0; i < buffer.active[0]; ++i) {
        const int ix = nodes[0][i];
        if (ix < 0) {
            continue;
        }
        for (int j = 0; j < buffer.active[1]; ++j) {
            const int iy = nodes[1][j];
            if (iy < 0) {
                continue;
            }
            for (int k = 0; k < buffer.active[2]; ++k) {
                const int iz = nodes[2][k];
                if (iz < 0) {
                    continue;
                }
                for (int c = 0; c < 3; ++c) {
                    const double val = buffer(i, j, k, c);
                    if (val == 0.0) {
                        continue;
                    }
#pragma omp atomic update
                    moment(ix, iy, iz, c) += val;
                }
            }
        }
    }
}

// An orbit may reject the step. Propagate its error only after the
// OpenMP barrier, without throwing across a work-sharing region.
template <typename Operation>
void for_cells(const ParticlesArray& sp, const Operation& operation) {
    std::exception_ptr failure;
#pragma omp parallel for schedule(dynamic, 8)
    for (int cell = 0; cell < sp.size(); ++cell) {
        if (sp(cell).empty()) {
            continue;
        }
        try {
            operation(cell);
        } catch (...) {
#pragma omp critical(corr_orbit_failure)
            {
                if (!failure) {
                    failure = std::current_exception();
                }
            }
        }
    }
    if (failure) {
        std::rethrow_exception(failure);
    }
}

inline void deposit_paths(ParticlesArray& sp, const Guide& guide, const Field3d& electric, double dt,
                          const PathPolicy& policy, Field3d* moment, Paths& paths, bool first_pass,
                          bool commit = false) {
    RECORD_TIMER;
    const Domain& domain = sp.get_domain();
    const Vector3R cell_size = domain.cell_size();
    const Vector3R scale = (sp.charge() * sp.mpw() / (6 * dt)) * cell_size;
    constexpr ShapeFunction shape = ShapeKernel<SHAPE_CH>::weight;
    sp.currentOnGrid.setZero();
    if (moment) {
        moment->setZero();
    }
    if (first_pass) {
        paths.first.resize(sp.size() + 1);
        paths.first[0] = 0;
        for (int cell = 0; cell < sp.size(); ++cell) {
            paths.first[cell + 1] = paths.first[cell] + sp(cell).size();
        }
        paths.endpoints.resize(paths.first.back());
    }
    for_cells(sp, [&](int cell) {
        std::vector<Particle>& particles = sp(cell);
        const Vector3R first_r = domain.to_cell_coordinates(particles.front().coord);
        const Vector3I origin = deposition_origin(first_r);
        const Vector3I moment_origin = checked_floor_index(first_r) - Vector3I::Constant(2);
        CurrentBuffer<4> buffer;
        buffer.zero();
        MomentBuffer moment_buffer;
        bool moment_buffered = false;
        if (moment) {
            moment_buffer.configure(domain, guide.periodic());
            moment_buffer.zero();
        }
        size_t index = paths.first[cell];
        for (Particle& p : particles) {
            const Vector3R start_coord = p.coord;
            // Project p.velocity in the start-of-step total magnetic field B^n,
            // matching the frame used by finish_paths on the previous step.
            const Vector3R start_r = guide.cell_coordinate(start_coord);
            const MagneticPoint start_pt = guide.magnetic_point_at(start_r);
            const StrengthPair start_pair = guide.evaluate_pair(start_pt);
            const double strength = std::sqrt(start_pair.start.squaredNorm());
            const Vector3R b = start_pair.start / strength;
            const double u = p.velocity.dot(b);
            const double mu = 0.5 * sp.mass() * (p.velocity - u * b).squaredNorm() / strength;
            // The input particle stays at n throughout the trial passes.
            // Start the next fixed-point solve at the previous trial endpoint.
            Endpoint& cached = paths.endpoints[index++];
            const Orbit guess = first_pass ? Orbit{{}, u} : Orbit{cached.position - start_coord, cached.parallel};
            const auto sample = [&](const Vector3R& start_pos, const Vector3R& displacement) {
                return guide.sample_step(electric, start_pos, displacement, start_r, start_pt, start_pair);
            };
            const Orbit orbit = push(start_coord, u, mu, sp.charge(), sp.mass(), dt, sample, &guess, &cell_size);
            for (int axis = 0; axis < 3; ++axis) {
                if (!(std::abs(orbit.displacement[axis]) < cell_size[axis])) {
                    throw std::runtime_error("DriftKinetic displacement reaches one cell, reduce Dt");
                }
            }
            const Vector3R end_coord = start_coord + orbit.displacement;
            const Stencil3D<4> start = make_stencil_at<shape, 4>(domain.to_cell_coordinates(start_coord), origin);
            const auto deposit_cb = [&](const Stencil3D<4>& a, const Stencil3D<4>& z, bool local) {
                if (local) {
                    decompose_esirkepov_current(a, z, scale.x(), scale.y(), scale.z(), buffer);
                } else {
                    CurrentBuffer<4> scratch;
                    scratch.zero();
                    decompose_esirkepov_current(a, z, scale.x(), scale.y(), scale.z(), scratch);
                    flush_current_buffer(sp.currentOnGrid, scratch, to_storage_index(a.origin), domain.grid,
                                         policy.periodic);
                }
            };
            if (commit) {
                // Record wall-crossing events against the stored particle address
                // so BoundaryConditionHandler::apply_to_particles finds them.
                p.coord = end_coord;
                visit_current_path<shape>(start, start_coord, p, domain, policy, deposit_cb);
            } else {
                Particle trial_end = p;
                trial_end.coord = end_coord;
                visit_current_path<shape>(start, start_coord, trial_end, domain, policy, deposit_cb);
            }
            if (moment && mu > 0.0) {
                // Endpoint-averaged magnetization with exact betatron direction
                // b_hat . (B^{n+1} - B^n) = |B^{n+1}| - |B^n| matches the temporal
                // half of delta(mu |B|) to all orders in delta B.
                const MagneticPoint end_pt = guide.magnetic_point(end_coord);
                const StrengthPair end_pair = guide.evaluate_pair(end_pt);
                const Vector3R dir0 = betatron_direction(start_pair.start, start_pair.end);
                const Vector3R dir1 = betatron_direction(end_pair.start, end_pair.end);
                const double half_moment = -0.5 * sp.mpw() * mu;
                const Vector3R m0 = half_moment * dir0;
                const Vector3R m1 = half_moment * dir1;
                if (try_accumulate_moment_buffer(moment_buffer, moment_origin, start_coord, m0, domain)) {
                    moment_buffered = true;
                } else {
                    deposit_moment(*moment, guide.deposit_point(start_coord), m0);
                }
                if (try_accumulate_moment_buffer(moment_buffer, moment_origin, end_coord, m1, domain)) {
                    moment_buffered = true;
                } else {
                    deposit_moment(*moment, guide.deposit_point(end_coord), m1);
                }
            }
            cached = {end_coord, orbit.parallel, mu};
        }
        flush_current_buffer(sp.currentOnGrid, buffer, to_storage_index(origin), domain.grid, policy.periodic);
        if (moment && moment_buffered) {
            flush_moment_buffer(*moment, moment_buffer, moment_origin, domain.grid, guide.periodic());
        }
    });
}

inline void finish_paths(ParticlesArray& sp, Paths& paths, const Guide& final_guide, double work) {
    RECORD_TIMER;
    // Cell reductions avoid a critical section per particle and give
    // reproducible sums across thread counts.
    paths.parallel_energy.assign(sp.size(), 0.);
    paths.energy_change.assign(sp.size(), 0.);
    for_cells(sp, [&](int cell) {
        double kinetic = 0;
        double delta = 0;
        size_t index = paths.first[cell];
        for (const Particle& p : sp(cell)) {
            const Endpoint& end = paths.endpoints[index++];
            const double energy = 0.5 * sp.mass() * end.parallel * end.parallel;
            kinetic += energy;
            delta += energy + end.mu * final_guide.magnetic(end.position).norm() -
                     0.5 * sp.mass() * p.velocity.squaredNorm();
        }
        paths.parallel_energy[cell] = sp.mpw() * kinetic;
        paths.energy_change[cell] = sp.mpw() * delta;
    });
    const double energy = std::accumulate(paths.parallel_energy.begin(), paths.parallel_energy.end(), 0.);
    const double defect = work - std::accumulate(paths.energy_change.begin(), paths.energy_change.end(), 0.);
    double lambda = 1;
    if (energy > 0) {
        lambda = std::sqrt(1 + defect / energy);
    } else {
        double total_energy_scale = 0.0;
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const Particle& p : sp(cell)) {
                total_energy_scale += 0.5 * sp.mpw() * sp.mass() * p.velocity.squaredNorm();
            }
        }
        if (std::abs(defect) > 1e-13 * std::max(1.0, total_energy_scale) || !std::isfinite(defect)) {
            throw std::runtime_error("DriftKinetic has no parallel energy for correction");
        }
    }
    if (!std::isfinite(lambda) || lambda <= 0) {
        throw std::runtime_error("DriftKinetic invalid parallel energy correction, reduce Dt");
    }
    for_cells(sp, [&](int cell) {
        size_t index = paths.first[cell];
        for (Particle& p : sp(cell)) {
            const Endpoint& end = paths.endpoints[index++];
            const Vector3R field = final_guide.magnetic(end.position);
            const double strength = std::sqrt(field.squaredNorm());
            const Vector3R b = field / strength;
            if (end.mu > 0.0) {
                // Only the magnitude encodes mu. The transverse direction is arbitrary,
                // but must stay orthogonal to b to preserve u = p.velocity.dot(b).
                Vector3R axis = p.velocity - p.velocity.dot(b) * b;
                const double v2 = p.velocity.squaredNorm();
                if (axis.squaredNorm() <= 1e-12 * v2 || axis.squaredNorm() <= 1e-28) {
                    axis = b.cross(std::abs(b.x()) < 0.8 ? Vector3R(1, 0, 0) : Vector3R(0, 1, 0));
                }
                axis -= axis.dot(b) * b;
                p.velocity = (lambda * end.parallel) * b +
                             std::sqrt(2 * end.mu * strength / (sp.mass() * axis.squaredNorm())) * axis;
            } else {
                p.velocity = (lambda * end.parallel) * b;
            }
            p.coord = end.position;
        }
    });
}
}   // namespace corr_drift
