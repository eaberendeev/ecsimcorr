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
    using StoredParticle = std::conditional_t<commit, Particle, const Particle>;
    RECORD_TIMER;
    constexpr int SMAX = 2 * shapeSize;
    const double half_dt = 0.5 * dt;
    static_assert(SMAX == 4, "trajectory deposition uses a common four-node envelope");

    double energy = 0.0;
    const double mass = sp.mass();
    const double qm = sp.charge() / mass;
    const double charge = sp.charge();
    const double mpw = sp.mpw();
    const Domain& domain = sp.get_domain();
    require_gather_grid(fieldE, domain.grid);
    require_gather_grid(fieldB, domain.grid);
    const Array3DMpi<std::vector<Particle>>& cells = sp.cells();

    const double qx = charge * domain.cell_size().x() / (6 * half_dt) * mpw;
    const double qy = charge * domain.cell_size().y() / (6 * half_dt) * mpw;
    const double qz = charge * domain.cell_size().z() / (6 * half_dt) * mpw;

    const Vector3I cell_begin = cells.local_begin();
    const Vector3I cell_extent = cells.local_extent();
#pragma omp parallel for schedule(dynamic, 64) collapse(3) reduction(+ : predictor_power, energy)
    for (int li = 0; li < cell_extent.x(); ++li) {
        for (int lj = 0; lj < cell_extent.y(); ++lj) {
            for (int lk = 0; lk < cell_extent.z(); ++lk) {
        const int ix = cell_begin.x() + li;
        const int iy = cell_begin.y() + lj;
        const int iz = cell_begin.z() + lk;
        std::conditional_t<commit, std::vector<Particle>, const std::vector<Particle>>& particles = sp(ix, iy, iz);
        if (particles.empty()) {
            continue;
        }

        const Vector3I point_origin = checked_floor_index(domain.to_cell_coordinates(particles.front().coord));
        const Vector3I cell_origin = deposition_origin(point_origin);
        Stencil3D<SMAX> start_shape;
        CurrentBuffer<SMAX> cellBuf;
        cellBuf.zero();

        for (StoredParticle& particle : particles) {
            const Vector3R start = particle.coord;
            const Vector3R old_v = particle.velocity;
            const Vector3R coord = domain.to_cell_coordinates(start);
            start_shape = make_stencil_at<shapeFn, SMAX>(coord, cell_origin);

            const Stencil3D<2> no = make_linear_stencil_at(coord, point_origin);
            const Vector3I shifted_origin = linear_half_shifted_origin(coord, point_origin);
            const Stencil3D<2> sh = make_linear_stencil_at(coord, shifted_origin, Vector3R::Constant(0.5));
            Vector3R E_p;
            if constexpr (shapeFn == Shape2) {
                E_p = gather_quadratic_electric(fieldE, start_shape, sh);
            } else {
                E_p = interpolateE(fieldE, no, sh);
            }
            const Vector3R B_p = interpolateB(fieldB, no, sh);
            Particle trial = particle;
            borisPusher::update_vEB(trial, qm, E_p, B_p, dt);
            trial.move(half_dt);
            if constexpr (commit) {
                particle = trial;
            }
            // Wall decisions are looked up by the address of the stored particle.
            const Particle& end = commit ? particle : trial;

            visit_current_path<shapeFn>(start_shape, start, end, domain, policy,
                                        [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool cell_local) {
                                            if (cell_local) {
                                                // Accumulate directly: no per-particle buffer clear/copy.
                                                decompose_esirkepov_current(a, b, qx, qy, qz, cellBuf);
                                            } else {
                                                CurrentBuffer<SMAX> scratch;
                                                scratch.zero();
                                                decompose_esirkepov_current(a, b, qx, qy, qz, scratch);
                                                flush_current_buffer(fieldJ, scratch, to_storage_index(a.origin),
                                                                     domain.grid, policy.periodic);
                                            }
                                        });

            if constexpr (commit) {
                energy += get_energy_particle(trial.velocity, mass, mpw);
                predictor_power += mpw * charge * 0.5 * (old_v + trial.velocity).dot(E_p);
            }
        }
        flush_current_buffer(fieldJ, cellBuf, to_storage_index(cell_origin), domain.grid, policy.periodic);
            }
        }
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
// A cell writes the nodes from x-1 to x+2, so CellTiles of three cells let
// tiles of one color add their buffers without atomics.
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
    const Array3DMpi<std::vector<Particle>>& particlesData = sp.cells();
    const CellTiles tiles(particlesData.size(), domain.num_cells(), 3, omp_get_max_threads());

    auto deposit_cell = [&](const Vector3I& cell) {
        if (!particlesData.contains(cell.x(), cell.y(), cell.z())) {
            return;
        }
        const std::vector<Particle>& particles = particlesData(cell.x(), cell.y(), cell.z());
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

// Current of the secondaries born on a wall (SecondaryEmissionModel with
// "position": "wall"): each one is an absorbed particle run backwards, from the
// end of the absorbed path beyond its birth face to its birth point, so the
// charge the wall took leaves it again. Normalized by dt like the averaged Corr
// current. Secondaries born off the wall carry no current.
void deposit_wall_birth_current(const std::unordered_map<std::string, std::vector<EmittedParticle>>& secondaries,
                                const std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>& species,
                                const Domain& domain, double dt, Field3d& fieldJ);
