#pragma once

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "coupling/current.h"
#include "coupling/gather.h"
#include "particles/boris_pusher.h"
#include "particles/particle_array.h"
#include "particles/particle_boundaries.h"

// Accumulate predictor_power = sum(q*mpw*v_mid . E_predictor), without dt.
// fieldJ receives the second half-path current normalized by half_dt; the
// caller averages it with the first half-path current after this kernel.
template <ShapeFunction ShapeFn, int ShapeSize>
inline void update_v_move_and_calc_current_impl(ParticlesArray& sp, const Field3d& fieldE, const Field3d& fieldB,
                                                double dt, double half_dt, Field3d& fieldJ, double& predictor_power,
                                                const PathPolicy& policy) {
    RECORD_TIMER;
    constexpr int SMAX = 2 * ShapeSize;
    static_assert(SMAX == 4, "trajectory deposition uses a common four-node envelope");

    const double qm = sp.charge() / sp.mass();
    const double charge = sp.charge();
    const double mpw = sp.mpw();
    const Domain& domain = sp.get_domain();
    require_gather_grid(fieldE, domain.grid);
    require_gather_grid(fieldB, domain.grid);
    Array3D<std::vector<Particle>>& particlesData = sp.cells();

    const double qx = charge * domain.cell_size().x() / (6 * half_dt) * mpw;
    const double qy = charge * domain.cell_size().y() / (6 * half_dt) * mpw;
    const double qz = charge * domain.cell_size().z() / (6 * half_dt) * mpw;

#pragma omp parallel for schedule(dynamic, 64) reduction(+ : predictor_power)
    for (int pk = 0; pk < particlesData.capacity(); ++pk) {
        std::vector<Particle>& particles = particlesData(pk);
        if (particles.empty()) {
            continue;
        }

        const Vector3I point_origin = checked_floor_index(domain.to_cell_coordinates(particles.front().coord));
        const Vector3I cell_origin = deposition_origin(point_origin);
        Stencil3D<SMAX> start_shape;
        CurrentBuffer<SMAX> cellBuf;
        cellBuf.zero();

        for (Particle& particle : particles) {
            Vector3R start = particle.coord;
            Vector3R old_v = particle.velocity;
            const Vector3R coord = domain.to_cell_coordinates(start);
            start_shape = make_stencil_at<ShapeFn, SMAX>(coord, cell_origin);

            const Stencil3D<2> no = make_linear_stencil_at(coord, point_origin);
            const Vector3I shifted_origin = linear_half_shifted_origin(coord, point_origin);
            const Stencil3D<2> sh = make_linear_stencil_at(coord, shifted_origin, Vector3R::Constant(0.5));
            const Vector3R E_p = interpolateE(fieldE, no, sh);
            const Vector3R B_p = interpolateB(fieldB, no, sh);
            borisPusher::update_vEB(particle, qm, E_p, B_p, dt);

            particle.move(half_dt);

            visit_current_path<ShapeFn>(start_shape, start, particle, domain, policy,
                                        [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool cell_local) {
                                            if (cell_local) {
                                                // Accumulate directly: no per-particle buffer clear/copy.
                                                decompose_esirkepov_current(a, b, qx, qy, qz, cellBuf);
                                            } else {
                                                CurrentBuffer<SMAX> scratch;
                                                scratch.zero();
                                                decompose_esirkepov_current(a, b, qx, qy, qz, scratch);
                                                flush_current_buffer(fieldJ, scratch, to_storage_index(a.origin));
                                            }
                                        });

            predictor_power += mpw * charge * 0.5 * (old_v + particle.velocity).dot(E_p);
        }
        flush_current_buffer(fieldJ, cellBuf, to_storage_index(cell_origin));
    }
}

template <ShapeType ST = SHAPE>
inline void fused_push_and_deposit(ParticlesArray& sp, const Field3d& fieldE, const Field3d& fieldB, double dt,
                                   double half_dt, Field3d& fieldJ, double& predictor_power,
                                   const PathPolicy& policy = PathPolicy::none()) {
    if (sp.is_neutral())
        return;

    update_v_move_and_calc_current_impl<ShapeKernel<ST>::weight, ShapeKernel<ST>::deposit_half_width>(
        sp, fieldE, fieldB, dt, half_dt, fieldJ, predictor_power, policy);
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
