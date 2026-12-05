#pragma once

#include <type_traits>

#include "coupling/current.h"
#include "coupling/gather.h"
#include "particles/boris_pusher.h"
#include "particles/particle_array.h"

// fieldJ receives the current of the second half-path x^{n+1/2} -> x^{n+1}
// divided by dt/2; the caller averages it with the first half-path current.
// commit stores v^{n+1}, x^{n+1} in the particles, records the wall decisions
// and accumulates predictor_power = sum(q*mpw*v_mid . E_predictor), without dt.
// Without commit the same paths only deposit their current: the particles keep
// x^{n+1/2}, v^n for the next pass.
template <bool commit, ShapeFunction shapeFn, int shapeSize>
inline void update_v_move_and_calc_current_impl(std::conditional_t<commit, ParticlesArray, const ParticlesArray>& sp,
                                                const Field3d& fieldE, const Field3d& fieldB, double dt,
                                                Field3d& fieldJ, double& predictor_power, const PathPolicy& policy) {
    using StoredParticle = std::conditional_t<commit, Particle, const Particle>;
    RECORD_TIMER;
    constexpr int SMAX = 2 * shapeSize;
    const double half_dt = 0.5 * dt;
    static_assert(SMAX == 4, "trajectory deposition uses a common four-node envelope");

    const double qm = sp.charge() / sp.mass();
    const double charge = sp.charge();
    const double mpw = sp.mpw();
    const Domain& domain = sp.get_domain();
    require_gather_grid(fieldE, domain.grid);
    require_gather_grid(fieldB, domain.grid);
    const Array3D<std::vector<Particle>>& cells = sp.cells();

    const double qx = charge * domain.cell_size().x() / (6 * half_dt) * mpw;
    const double qy = charge * domain.cell_size().y() / (6 * half_dt) * mpw;
    const double qz = charge * domain.cell_size().z() / (6 * half_dt) * mpw;

#pragma omp parallel for schedule(dynamic, 64) reduction(+ : predictor_power)
    for (int pk = 0; pk < cells.capacity(); ++pk) {
        std::conditional_t<commit, std::vector<Particle>, const std::vector<Particle>>& particles = sp(pk);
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
            const Vector3R E_p = interpolateE(fieldE, no, sh);
            const Vector3R B_p = interpolateB(fieldB, no, sh);
            Particle trial = particle;
            borisPusher::update_vEB(trial, qm, E_p, B_p, dt);
            trial.move(half_dt);
            if constexpr (commit)
                particle = trial;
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
                                                flush_current_buffer(fieldJ, scratch, to_storage_index(a.origin));
                                            }
                                        });

            if constexpr (commit)
                predictor_power += mpw * charge * 0.5 * (old_v + trial.velocity).dot(E_p);
        }
        flush_current_buffer(fieldJ, cellBuf, to_storage_index(cell_origin));
    }
}

template <ShapeType ST = SHAPE>
inline void fused_push_and_deposit(ParticlesArray& sp, const Field3d& fieldE, const Field3d& fieldB, double dt,
                                   Field3d& fieldJ, double& predictor_power,
                                   const PathPolicy& policy = PathPolicy::none()) {
    if (sp.is_neutral())
        return;

    update_v_move_and_calc_current_impl<true, ShapeKernel<ST>::weight, ShapeKernel<ST>::deposit_half_width>(
        sp, fieldE, fieldB, dt, fieldJ, predictor_power, policy);
}

// The current of fused_push_and_deposit without moving the particles or
// recording wall decisions: a corrector pass needs only the current.
template <ShapeType ST = SHAPE>
inline void trial_push_and_deposit(const ParticlesArray& sp, const Field3d& fieldE, const Field3d& fieldB, double dt,
                                   Field3d& fieldJ, const PathPolicy& policy = PathPolicy::none()) {
    if (sp.is_neutral())
        return;

    PathPolicy trial_policy = policy;
    trial_policy.events = nullptr;
    double unused_power = 0;
    update_v_move_and_calc_current_impl<false, ShapeKernel<ST>::weight, ShapeKernel<ST>::deposit_half_width>(
        sp, fieldE, fieldB, dt, fieldJ, unused_power, trial_policy);
}
