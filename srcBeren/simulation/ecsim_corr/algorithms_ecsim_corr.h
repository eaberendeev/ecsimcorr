#pragma once

#include <memory>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>

#include "coupling/current.h"
#include "coupling/field_bricks.h"
#include "coupling/gather.h"
#include "grid/cell_tiles.h"
#include "particles/boris_pusher.h"
#include "particles/particle_array.h"
#include "particles/particle_boundaries.h"
#include "runtime/mpi_comm.h"

namespace ecsim_corr_detail {

// Single-particle ECSIM-Corr second half-step:
//   v^{n+1} = Boris(v^n, E', B^n, dt)
//   x^{n+1} = x^{n+1/2} + (dt/2) v^{n+1}
//   work_dot = (v^n + v^{n+1}) . E'   (caller scales by 0.5 * q * mpw)
struct CorrPushResult {
    Particle after;
    double velocity_sq = 0.0;
    double work_dot = 0.0;
};

inline CorrPushResult push_corr_particle(const Vector3R& pos_half, const Vector3R& v_old, const Vector3R& E_p,
                                         const Vector3R& B_p, double alpha, double half_dt) noexcept {
    const Vector3R v_new = borisPusher::updated_velocity(v_old, alpha, E_p, B_p);
    const Vector3R pos_new = pos_half + v_new * half_dt;
    return {Particle(pos_new, v_new), v_new.dot(v_new), (v_old + v_new).dot(E_p)};
}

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
    const double alpha = dt * qm;
    const double charge = sp.charge();
    const double mpw = sp.mpw();
    const double energy_factor = 0.5 * mpw * mass;
    const double power_factor = 0.5 * mpw * charge;
    const Domain& domain = sp.get_domain();
    require_gather_grid(fieldE, domain.grid);
    require_gather_grid(fieldB, domain.grid);

    const Vector3R h = domain.cell_size();
    const CellCoordMapper coords(h);

    const double qx = charge * h.x() / (6 * half_dt) * mpw;
    const double qy = charge * h.y() / (6 * half_dt) * mpw;
    const double qz = charge * h.z() / (6 * half_dt) * mpw;

    std::conditional_t<commit, CellArray<ParticleBin>&, const CellArray<ParticleBin>&> cells = sp.cells();
    const int local_cells = static_cast<int>(cells.local_size());

#pragma omp parallel for schedule(dynamic, 32) reduction(+ : predictor_power, energy)
    for (int lc = 0; lc < local_cells; ++lc) {
        std::conditional_t<commit, ParticleBin&, const ParticleBin&> bin = cells.data()[lc];
        const int npart = static_cast<int>(bin.size());
        if (npart == 0) {
            continue;
        }
        const Vector3I gc = cells.global_coords(lc);
        const int ix = gc.x();
        const int iy = gc.y();
        const int iz = gc.z();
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

        if constexpr (shapeFn == Shape2) {
            coupling::CellFieldBrickQuad brick;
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
                const Vector3R start(rx[idx], ry[idx], rz[idx]);
                const Vector3R old_v(rvx[idx], rvy[idx], rvz[idx]);

                double u0x, u0y, u0z;
                coords.to_cell(start.x(), start.y(), start.z(), u0x, u0y, u0z);
                const double fx = u0x - px0_d;
                const double fy = u0y - py0_d;
                const double fz = u0z - pz0_d;

                double wx0[4], wy0[4], wz0[4];
                shape2_cell_weights(fx, wx0);
                shape2_cell_weights(fy, wy0);
                shape2_cell_weights(fz, wz0);

                Vector3R E_p, B_p;
                brick.gather(fx, fy, fz, wx0, wy0, wz0, E_p, B_p);

                const ecsim_corr_detail::CorrPushResult pushed =
                    ecsim_corr_detail::push_corr_particle(start, old_v, E_p, B_p, alpha, half_dt);
                const Particle& trial = pushed.after;

                if constexpr (commit) {
                    bin.set(idx, trial);
                    cell_v2 += pushed.velocity_sq;
                    cell_power += pushed.work_dot;
                }

                double u1x, u1y, u1z;
                coords.to_cell(trial.coord.x(), trial.coord.y(), trial.coord.z(), u1x, u1y, u1z);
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
                    deposit_current_path_into_cell<shapeFn>(start_shape, start, trial, domain, policy, qx, qy, qz,
                                                            cellBuf, fieldJ, cell_id, idx);
                }
            }

            if constexpr (commit) {
                energy += energy_factor * cell_v2;
                predictor_power += power_factor * cell_power;
            }
        } else {
            for (int idx = 0; idx < npart; ++idx) {
                const Particle before = bin.get(idx);
                const Vector3R coord = domain.to_cell_coordinates(before.coord);
                const Stencil3D<SMAX> start_shape = make_stencil_at<shapeFn, SMAX>(coord, cell_origin);
                const Stencil3D<2> no = make_linear_stencil_at(coord, point_origin);
                const Vector3I shifted_origin = linear_half_shifted_origin(coord, point_origin);
                const Stencil3D<2> sh = make_linear_stencil_at(coord, shifted_origin, Vector3R::Constant(0.5));
                const Vector3R E_p = interpolateE(fieldE, no, sh);
                const Vector3R B_p = interpolateB(fieldB, no, sh);

                const ecsim_corr_detail::CorrPushResult pushed =
                    ecsim_corr_detail::push_corr_particle(before.coord, before.velocity, E_p, B_p, alpha, half_dt);
                if constexpr (commit) {
                    bin.set(idx, pushed.after);
                    energy += energy_factor * pushed.velocity_sq;
                    predictor_power += power_factor * pushed.work_dot;
                }

                deposit_current_path_into_cell<shapeFn>(start_shape, before.coord, pushed.after, domain, policy, qx, qy,
                                                        qz, cellBuf, fieldJ, cell_id, idx);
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

    double local_power = 0.0;
    double local_kinetic = 0.0;
    update_v_move_and_calc_current_impl<true, ShapeKernel<ST>::weight, ShapeKernel<ST>::deposit_half_width>(
        sp, fieldE, fieldB, dt, fieldJ, local_power, policy, kinetic ? &local_kinetic : nullptr);
    double totals[2] = {local_power, local_kinetic};
    Mpi::allreduce(totals, 2, Mpi::Op::Sum);
    predictor_power += totals[0];
    if (kinetic) {
        *kinetic = totals[1];
    }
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
    const Vector3I local_begin = particlesData.local_begin();
    const Vector3I local_end = local_begin + particlesData.local_extent();
    const CellTiles tiles(particlesData.sizes(), domain.num_cells(), 3, omp_get_max_threads());
    const std::array<std::vector<Vector3I>, 27> active_colors = tiles.active_colors_in(
        local_begin, local_end, [&](int x, int y, int z) -> bool { return !particlesData(x, y, z).empty(); });

    auto deposit_cell = [&](const Vector3I& cell) {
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
            const Vector3R trial_velocity = borisPusher::updated_velocity(
                particle.velocity, dt * qm, gather_quadratic_electric(fieldE, shape, sh), interpolateB(fieldB, no, sh));
            decompose_quadratic_point_current(shape, sh, 0.5 * weight * (particle.velocity + trial_velocity), cellBuf);
        }
        add_current_buffer(fieldJ, cellBuf, to_storage_index(cell_origin));
    };

#pragma omp parallel
    for (const std::vector<Vector3I>& tiles_of_color : active_colors) {
        if (tiles_of_color.empty()) {
            continue;
        }
#pragma omp for schedule(dynamic, 1)
        for (int t = 0; t < std::ssize(tiles_of_color); ++t) {
            tiles.for_each_cell_in(tiles_of_color[t], local_begin, local_end, deposit_cell);
        }
    }
}

bool has_wall_births(const std::unordered_map<std::string, std::vector<EmittedParticle>>& secondaries);

void deposit_wall_birth_current(const std::unordered_map<std::string, std::vector<EmittedParticle>>& secondaries,
                                const std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>& species,
                                const Domain& domain, double dt, Field3d& fieldJ,
                                const std::array<bool, 3>& periodic = {false, false, false});
