#pragma once

#include <memory>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>

#include "coupling/current.h"
#include "coupling/gather.h"
#include "grid/cell_tiles.h"
#include "particles/boris_pusher.h"
#include "particles/particle_array.h"
#include "particles/particle_boundaries.h"

namespace ecsim_corr_detail {
// L1-resident cell field bricks: loaded once per cell, eliminating thousands of
// random 3D gathers from the 24 MB global Field3d arrays and allowing branchless
// SIMD evaluation across all 8 octants of a cell.
struct alignas(64) CellFieldBrickQuad {
    alignas(64) double ex[3][4][4];
    alignas(64) double ey[4][3][4];
    alignas(64) double ez[4][4][3];
    alignas(64) double bx[2][3][3];
    alignas(64) double by[3][2][3];
    alignas(64) double bz[3][3][2];

    void load(const Field3d& fieldE, const Field3d& fieldB, int ix, int iy, int iz) noexcept {
        const Vector3I b = fieldE.storage_begin();
        const Vector3I e = fieldE.storage_end();
        const int x0 = ix - 1;
        const int y0 = iy - 1;
        const int z0 = iz - 1;
        const bool interior =
            (x0 >= b.x() && y0 >= b.y() && z0 >= b.z() && x0 + 4 <= e.x() && y0 + 4 <= e.y() && z0 + 4 <= e.z());
        if (interior) [[likely]] {
            for (int a = 0; a < 3; ++a) {
                for (int bb = 0; bb < 4; ++bb) {
                    for (int c = 0; c < 4; ++c) {
                        ex[a][bb][c] = fieldE(x0 + a, y0 + bb, z0 + c, 0);
                    }
                }
            }
            for (int a = 0; a < 4; ++a) {
                for (int bb = 0; bb < 3; ++bb) {
                    for (int c = 0; c < 4; ++c) {
                        ey[a][bb][c] = fieldE(x0 + a, y0 + bb, z0 + c, 1);
                    }
                }
            }
            for (int a = 0; a < 4; ++a) {
                for (int bb = 0; bb < 4; ++bb) {
                    for (int c = 0; c < 3; ++c) {
                        ez[a][bb][c] = fieldE(x0 + a, y0 + bb, z0 + c, 2);
                    }
                }
            }
            for (int a = 0; a < 2; ++a) {
                for (int bb = 0; bb < 3; ++bb) {
                    for (int c = 0; c < 3; ++c) {
                        bx[a][bb][c] = fieldB(ix + a, y0 + bb, z0 + c, 0);
                    }
                }
            }
            for (int a = 0; a < 3; ++a) {
                for (int bb = 0; bb < 2; ++bb) {
                    for (int c = 0; c < 3; ++c) {
                        by[a][bb][c] = fieldB(x0 + a, iy + bb, z0 + c, 1);
                    }
                }
            }
            for (int a = 0; a < 3; ++a) {
                for (int bb = 0; bb < 3; ++bb) {
                    for (int c = 0; c < 2; ++c) {
                        bz[a][bb][c] = fieldB(x0 + a, y0 + bb, iz + c, 2);
                    }
                }
            }
        } else {
            auto safe_load = [&](const Field3d& f, int gx, int gy, int gz, int comp) noexcept -> double {
                if (gx < b.x() || gy < b.y() || gz < b.z() || gx >= e.x() || gy >= e.y() || gz >= e.z()) {
                    return 0.0;
                }
                return f(gx, gy, gz, comp);
            };
            for (int a = 0; a < 3; ++a) {
                for (int bb = 0; bb < 4; ++bb) {
                    for (int c = 0; c < 4; ++c) {
                        ex[a][bb][c] = safe_load(fieldE, x0 + a, y0 + bb, z0 + c, 0);
                    }
                }
            }
            for (int a = 0; a < 4; ++a) {
                for (int bb = 0; bb < 3; ++bb) {
                    for (int c = 0; c < 4; ++c) {
                        ey[a][bb][c] = safe_load(fieldE, x0 + a, y0 + bb, z0 + c, 1);
                    }
                }
            }
            for (int a = 0; a < 4; ++a) {
                for (int bb = 0; bb < 4; ++bb) {
                    for (int c = 0; c < 3; ++c) {
                        ez[a][bb][c] = safe_load(fieldE, x0 + a, y0 + bb, z0 + c, 2);
                    }
                }
            }
            for (int a = 0; a < 2; ++a) {
                for (int bb = 0; bb < 3; ++bb) {
                    for (int c = 0; c < 3; ++c) {
                        bx[a][bb][c] = safe_load(fieldB, ix + a, y0 + bb, z0 + c, 0);
                    }
                }
            }
            for (int a = 0; a < 3; ++a) {
                for (int bb = 0; bb < 2; ++bb) {
                    for (int c = 0; c < 3; ++c) {
                        by[a][bb][c] = safe_load(fieldB, x0 + a, iy + bb, z0 + c, 1);
                    }
                }
            }
            for (int a = 0; a < 3; ++a) {
                for (int bb = 0; bb < 3; ++bb) {
                    for (int c = 0; c < 2; ++c) {
                        bz[a][bb][c] = safe_load(fieldB, x0 + a, y0 + bb, iz + c, 2);
                    }
                }
            }
        }
    }

    // Octant-reduced quadratic-electric + linear-magnetic gather from the L1 brick:
    // skips exact-zero weight entries (2x3x3 per E component, 2x2x2 per B component;
    // 93 FMAs instead of 234 FMAs, identical to full-stencil gather).
    inline void gather(double fx, double fy, double fz, const double qx[4], const double qy[4], const double qz[4],
                       Vector3R& E_out, Vector3R& B_out) const noexcept {
        const int ox = fx >= 0.5 ? 1 : 0;
        const int oy = fy >= 0.5 ? 1 : 0;
        const int oz = fz >= 0.5 ? 1 : 0;

        const double lx1 = fx + 0.5 - ox;
        const double lx0 = 1.0 - lx1;
        const double ly1 = fy + 0.5 - oy;
        const double ly0 = 1.0 - ly1;
        const double lz1 = fz + 0.5 - oz;
        const double lz0 = 1.0 - lz1;
        const double nx1 = fx;
        const double nx0 = 1.0 - fx;
        const double ny1 = fy;
        const double ny0 = 1.0 - fy;
        const double nz1 = fz;
        const double nz0 = 1.0 - fz;

        const double qx0 = qx[ox];
        const double qx1 = qx[ox + 1];
        const double qx2 = qx[ox + 2];
        const double qy0 = qy[oy];
        const double qy1 = qy[oy + 1];
        const double qy2 = qy[oy + 2];
        const double qz0 = qz[oz];
        const double qz1 = qz[oz + 1];
        const double qz2 = qz[oz + 2];

        auto dot3z = [&](const double* row) noexcept -> double { return qz0 * row[0] + qz1 * row[1] + qz2 * row[2]; };

        const double ex0 =
            qy0 * dot3z(&ex[ox][oy][oz]) + qy1 * dot3z(&ex[ox][oy + 1][oz]) + qy2 * dot3z(&ex[ox][oy + 2][oz]);
        const double ex1 = qy0 * dot3z(&ex[ox + 1][oy][oz]) + qy1 * dot3z(&ex[ox + 1][oy + 1][oz]) +
                           qy2 * dot3z(&ex[ox + 1][oy + 2][oz]);
        const double Ex = lx0 * ex0 + lx1 * ex1;

        const double ey0 = ly0 * dot3z(&ey[ox][oy][oz]) + ly1 * dot3z(&ey[ox][oy + 1][oz]);
        const double ey1 = ly0 * dot3z(&ey[ox + 1][oy][oz]) + ly1 * dot3z(&ey[ox + 1][oy + 1][oz]);
        const double ey2 = ly0 * dot3z(&ey[ox + 2][oy][oz]) + ly1 * dot3z(&ey[ox + 2][oy + 1][oz]);
        const double Ey = qx0 * ey0 + qx1 * ey1 + qx2 * ey2;

        auto dot2z = [&](const double* row) noexcept -> double { return lz0 * row[0] + lz1 * row[1]; };
        const double ez0 =
            qy0 * dot2z(&ez[ox][oy][oz]) + qy1 * dot2z(&ez[ox][oy + 1][oz]) + qy2 * dot2z(&ez[ox][oy + 2][oz]);
        const double ez1 = qy0 * dot2z(&ez[ox + 1][oy][oz]) + qy1 * dot2z(&ez[ox + 1][oy + 1][oz]) +
                           qy2 * dot2z(&ez[ox + 1][oy + 2][oz]);
        const double ez2 = qy0 * dot2z(&ez[ox + 2][oy][oz]) + qy1 * dot2z(&ez[ox + 2][oy + 1][oz]) +
                           qy2 * dot2z(&ez[ox + 2][oy + 2][oz]);
        const double Ez = qx0 * ez0 + qx1 * ez1 + qx2 * ez2;
        E_out = Vector3R(Ex, Ey, Ez);

        const double bx0 = ly0 * dot2z(&bx[0][oy][oz]) + ly1 * dot2z(&bx[0][oy + 1][oz]);
        const double bx1 = ly0 * dot2z(&bx[1][oy][oz]) + ly1 * dot2z(&bx[1][oy + 1][oz]);
        const double Bx = nx0 * bx0 + nx1 * bx1;

        const double by0 = ny0 * dot2z(&by[ox][0][oz]) + ny1 * dot2z(&by[ox][1][oz]);
        const double by1 = ny0 * dot2z(&by[ox + 1][0][oz]) + ny1 * dot2z(&by[ox + 1][1][oz]);
        const double By = lx0 * by0 + lx1 * by1;

        auto dot2nz = [&](const double* row) noexcept -> double { return nz0 * row[0] + nz1 * row[1]; };
        const double bz0 = ly0 * dot2nz(&bz[ox][oy][0]) + ly1 * dot2nz(&bz[ox][oy + 1][0]);
        const double bz1 = ly0 * dot2nz(&bz[ox + 1][oy][0]) + ly1 * dot2nz(&bz[ox + 1][oy + 1][0]);
        const double Bz = lx0 * bz0 + lx1 * bz1;
        B_out = Vector3R(Bx, By, Bz);
    }
};
}   // namespace ecsim_corr_detail

// fieldJ receives the current of the second half-path x^{n+1/2} -> x^{n+1}
// divided by dt/2; the caller averages it with the first half-path current.
// commit stores v^{n+1}, x^{n+1} in the particles, records the wall decisions
// and accumulates predictor_power = sum(q*mpw*v_mid . E_predictor), without dt.
// Without commit the same paths only deposit their current: the particles keep
// x^{n+1/2}, v^n for the next pass.
template <bool commit, ShapeFunction shapeFn, int shapeSize>
inline void update_v_move_and_calc_current_impl(std::conditional_t<commit, ParticlesArray, const ParticlesArray>& sp,
                                                const Field3d& fieldE, const Field3d& fieldB, double dt,
                                                Field3d& fieldJ, double& predictor_power, const PathPolicy& policy,
                                                double* kinetic = nullptr) {
    RECORD_TIMER;
    constexpr int SMAX = 2 * shapeSize;
    const double half_dt = 0.5 * dt;
    static_assert(SMAX == 4, "trajectory deposition uses a common four-node envelope");

    double energy = 0.0;
    const double mass = sp.mass();
    const double qm = sp.charge() / mass;
    const double charge = sp.charge();
    const double mpw = sp.mpw();
    const double energy_factor = 0.5 * mpw * mass;
    const double power_factor = 0.5 * mpw * charge;
    const Domain& domain = sp.get_domain();
    require_gather_grid(fieldE, domain.grid);
    require_gather_grid(fieldB, domain.grid);

    const Vector3R h = domain.cell_size();
    const double inv_hx = 1.0 / h.x();
    const double inv_hy = 1.0 / h.y();
    const double inv_hz = 1.0 / h.z();
    const auto is_pow2 = [](double v) noexcept {
        int exp = 0;
        return v > 0.0 && std::frexp(v, &exp) == 0.5;
    };
    const bool exact_inv = is_pow2(h.x()) && is_pow2(h.y()) && is_pow2(h.z());

    const double qx = charge * h.x() / (6 * half_dt) * mpw;
    const double qy = charge * h.y() / (6 * half_dt) * mpw;
    const double qz = charge * h.z() / (6 * half_dt) * mpw;

    auto& cells = sp.cells();
    const int local_cells = cells.local_size();

#pragma omp parallel for schedule(dynamic, 32) reduction(+ : predictor_power, energy)
    for (int lc = 0; lc < local_cells; ++lc) {
        auto& bin = cells.data()[lc];
        const int npart = static_cast<int>(bin.size());
        if (npart == 0) {
            continue;
        }
        int ix, iy, iz;
        cells.global_coords(lc, ix, iy, iz);
        const int cell_id = domain.sind(ix, iy, iz);
        const Vector3I point_origin(ix - GHOST_CELLS, iy - GHOST_CELLS, iz - GHOST_CELLS);
        const Vector3I cell_origin = deposition_origin(point_origin);
        const bool strictly_inside = cell_envelope_strictly_inside(domain, point_origin);

        CellCurrent4 cellBuf;
        cellBuf.zero();

        const double ox = static_cast<double>(cell_origin.x());
        const double oy = static_cast<double>(cell_origin.y());
        const double oz = static_cast<double>(cell_origin.z());
        const double px0_d = static_cast<double>(point_origin.x());
        const double py0_d = static_cast<double>(point_origin.y());
        const double pz0_d = static_cast<double>(point_origin.z());

        const auto to_cell = [&](double cx, double cy, double cz, double& ux, double& uy, double& uz) noexcept {
            if (exact_inv) {
                ux = cx * inv_hx;
                uy = cy * inv_hy;
                uz = cz * inv_hz;
            } else {
                ux = cx / h.x();
                uy = cy / h.y();
                uz = cz / h.z();
            }
        };

        if constexpr (shapeFn == Shape2) {
            ecsim_corr_detail::CellFieldBrickQuad brick;
            brick.load(fieldE, fieldB, ix, iy, iz);

            const double* __restrict__ rx = bin.x();
            const double* __restrict__ ry = bin.y();
            const double* __restrict__ rz = bin.z();
            const double* __restrict__ rvx = bin.vx();
            const double* __restrict__ rvy = bin.vy();
            const double* __restrict__ rvz = bin.vz();

            double cell_power = 0.0;
            double cell_v2 = 0.0;

            for (int idx = 0; idx < npart; ++idx) {
                const double sx_w = rx[idx];
                const double sy_w = ry[idx];
                const double sz_w = rz[idx];
                const Vector3R old_v(rvx[idx], rvy[idx], rvz[idx]);

                double u0x, u0y, u0z;
                to_cell(sx_w, sy_w, sz_w, u0x, u0y, u0z);
                const double fx = u0x - px0_d;
                const double fy = u0y - py0_d;
                const double fz = u0z - pz0_d;

                double wx0[4], wy0[4], wz0[4];
                shape2_cell_weights(fx, wx0);
                shape2_cell_weights(fy, wy0);
                shape2_cell_weights(fz, wz0);

                Vector3R E_p, B_p;
                brick.gather(fx, fy, fz, wx0, wy0, wz0, E_p, B_p);

                Particle trial(sx_w, sy_w, sz_w, old_v.x(), old_v.y(), old_v.z());
                borisPusher::update_vEB(trial, qm, E_p, B_p, dt);
                trial.move(half_dt);

                if constexpr (commit) {
                    bin.set(idx, trial);
                    cell_v2 += trial.velocity.dot(trial.velocity);
                    cell_power += (old_v + trial.velocity).dot(E_p);
                }

                double u1x, u1y, u1z;
                to_cell(trial.coord.x(), trial.coord.y(), trial.coord.z(), u1x, u1y, u1z);
                const double e_ox = u1x - ox;
                const double e_oy = u1y - oy;
                const double e_oz = u1z - oz;
                const bool fits =
                    (e_ox >= 0.5 && e_ox <= 2.5 && e_oy >= 0.5 && e_oy <= 2.5 && e_oz >= 0.5 && e_oz <= 2.5);

                if (fits && (strictly_inside || domain.contains(trial.coord))) [[likely]] {
                    double wx1[4], wy1[4], wz1[4];
                    shape2_envelope_weights(e_ox, wx1);
                    shape2_envelope_weights(e_oy, wy1);
                    shape2_envelope_weights(e_oz, wz1);
                    decompose_esirkepov_4(wx0, wy0, wz0, wx1, wy1, wz1, qx, qy, qz, cellBuf);
                } else {
                    Stencil3D<SMAX> start_shape;
                    start_shape.origin = cell_origin;
                    for (int a = 0; a < 4; ++a) {
                        start_shape.weights[a] = wx0[a];
                        start_shape.weights[4 + a] = wy0[a];
                        start_shape.weights[8 + a] = wz0[a];
                    }
                    visit_current_path<shapeFn>(
                        start_shape, Vector3R(sx_w, sy_w, sz_w), trial, domain, policy,
                        [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool cell_local) {
                            if (cell_local) {
                                decompose_esirkepov_4(a, b, qx, qy, qz, cellBuf);
                            } else {
                                CurrentBuffer<SMAX> scratch;
                                scratch.zero();
                                decompose_esirkepov_current(a, b, qx, qy, qz, scratch);
                                flush_current_buffer(fieldJ, scratch, to_storage_index(a.origin), domain.grid,
                                                     policy.periodic);
                            }
                        },
                        cell_id, idx);
                }
            }

            if constexpr (commit) {
                energy += energy_factor * cell_v2;
                predictor_power += power_factor * cell_power;
            }
        } else {
            for (int idx = 0; idx < npart; ++idx) {
                Particle trial = bin.get(idx);
                const Vector3R start = trial.coord;
                const Vector3R old_v = trial.velocity;
                const Vector3R coord = domain.to_cell_coordinates(start);
                const Stencil3D<SMAX> start_shape = make_stencil_at<shapeFn, SMAX>(coord, cell_origin);
                const Stencil3D<2> no = make_linear_stencil_at(coord, point_origin);
                const Vector3I shifted_origin = linear_half_shifted_origin(coord, point_origin);
                const Stencil3D<2> sh = make_linear_stencil_at(coord, shifted_origin, Vector3R::Constant(0.5));
                const Vector3R E_p = interpolateE(fieldE, no, sh);
                const Vector3R B_p = interpolateB(fieldB, no, sh);
                borisPusher::update_vEB(trial, qm, E_p, B_p, dt);
                trial.move(half_dt);
                if constexpr (commit) {
                    bin.set(idx, trial);
                }

                visit_current_path<shapeFn>(
                    start_shape, start, trial, domain, policy,
                    [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool cell_local) {
                        if (cell_local) {
                            decompose_esirkepov_4(a, b, qx, qy, qz, cellBuf);
                        } else {
                            CurrentBuffer<SMAX> scratch;
                            scratch.zero();
                            decompose_esirkepov_current(a, b, qx, qy, qz, scratch);
                            flush_current_buffer(fieldJ, scratch, to_storage_index(a.origin), domain.grid,
                                                 policy.periodic);
                        }
                    },
                    cell_id, idx);

                if constexpr (commit) {
                    energy += get_energy_particle(trial.velocity, mass, mpw);
                    predictor_power += mpw * charge * 0.5 * (old_v + trial.velocity).dot(E_p);
                }
            }
        }

        flush_cell_current4(fieldJ, cellBuf, to_storage_index(cell_origin), domain.grid, policy.periodic);
    }
    if (kinetic) {
        *kinetic = energy;
    }
}

template <ShapeType ST>
inline void fused_push_and_deposit(ParticlesArray& sp, const Field3d& fieldE, const Field3d& fieldB, double dt,
                                   Field3d& fieldJ, double& predictor_power,
                                   const PathPolicy& policy = PathPolicy::none(), double* kinetic = nullptr) {
    if (sp.is_neutral()) {
        return;
    }

    update_v_move_and_calc_current_impl<true, ShapeKernel<ST>::weight, ShapeKernel<ST>::deposit_half_width>(
        sp, fieldE, fieldB, dt, fieldJ, predictor_power, policy, kinetic);
}

// The current of fused_push_and_deposit without moving the particles or
// recording wall decisions: a corrector pass needs only the current.
template <ShapeType ST = SHAPE>
inline void trial_push_and_deposit(const ParticlesArray& sp, const Field3d& fieldE, const Field3d& fieldB, double dt,
                                   Field3d& fieldJ, const PathPolicy& policy = PathPolicy::none()) {
    if (sp.is_neutral()) {
        return;
    }

    PathPolicy trial_policy = policy;
    trial_policy.events = nullptr;
    double unused_power = 0;
    update_v_move_and_calc_current_impl<false, ShapeKernel<ST>::weight, ShapeKernel<ST>::deposit_half_width>(
        sp, fieldE, fieldB, dt, fieldJ, unused_power, trial_policy);
}

// fieldJ += q*mpw*(v^n+v')/2 S, with v' from a trial Boris push in E, B and S
// the weights of the compatible Corr force. The particles are not changed.
template <ShapeType ST>
inline void deposit_trial_point_current(const ParticlesArray& sp, const Field3d& fieldE, const Field3d& fieldB,
                                        double dt, Field3d& fieldJ) {
    static_assert(ST == ShapeType::Quadratic, "the trial current is the adjoint of the quadratic Corr force");
    RECORD_TIMER;
    if (sp.is_neutral()) {
        return;
    }
    const double qm = sp.charge() / sp.mass();
    const double weight = sp.charge() * sp.mpw();
    const Domain& domain = sp.get_domain();
    require_gather_grid(fieldE, domain.grid);
    require_gather_grid(fieldB, domain.grid);
    const CellArray<ParticleBin>& particlesData = sp.cells();
    const CellTiles tiles(particlesData.sizes(), domain.num_cells(), 3, omp_get_max_threads());

    auto deposit_cell = [&](const Vector3I& cell) {
        if (!particlesData.contains(cell.x(), cell.y(), cell.z())) {
            return;
        }
        const ParticleBin& particles = particlesData(cell.x(), cell.y(), cell.z());
        if (particles.empty()) {
            return;
        }
        const Vector3I point_origin = checked_floor_index(domain.to_cell_coordinates(particles.front().coord));
        assert(to_storage_index(point_origin) == cell && "the tile owns the nodes of its cells");
        const Vector3I cell_origin = deposition_origin(point_origin);
        CurrentBuffer<4> cellBuf;
        cellBuf.zero();
        for (const Particle& particle : particles) {
            const Vector3R coord = domain.to_cell_coordinates(particle.coord);
            const Stencil3D<4> shape = make_stencil_at<Shape2, 4>(coord, cell_origin);
            const Stencil3D<2> no = make_linear_stencil_at(coord, point_origin);
            const Stencil3D<2> sh =
                make_linear_stencil_at(coord, linear_half_shifted_origin(coord, point_origin), Vector3R::Constant(0.5));
            Particle trial = particle;
            borisPusher::update_vEB(trial, qm, gather_quadratic_electric(fieldE, shape, sh),
                                    interpolateB(fieldB, no, sh), dt);
            decompose_quadratic_point_current(shape, sh, 0.5 * weight * (particle.velocity + trial.velocity), cellBuf);
        }
        add_current_buffer(fieldJ, cellBuf, to_storage_index(cell_origin));
    };

#pragma omp parallel
    for (const std::vector<Vector3I>& tiles_of_color : tiles.colors()) {
#pragma omp for schedule(dynamic, 1)
        for (int t = 0; t < std::ssize(tiles_of_color); ++t) {
            tiles.for_each_cell(tiles_of_color[t], deposit_cell);
        }
    }
}

bool has_wall_births(const std::unordered_map<std::string, std::vector<EmittedParticle>>& secondaries);

void deposit_wall_birth_current(const std::unordered_map<std::string, std::vector<EmittedParticle>>& secondaries,
                                const std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>& species,
                                const Domain& domain, double dt, Field3d& fieldJ);
