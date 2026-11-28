#pragma once

#include <type_traits>

#include "coupling/current.h"
#include "coupling/gather.h"
#include "particles/boris_pusher.h"
#include "particles/particle_array.h"

// Accumulate predictor_power = sum(q*mpw*v_mid . E_predictor), without dt, on the committed pass.
// fieldJ receives the second half-path current normalized by half_dt; the
// caller averages it with the first half-path current after this kernel.
template <ShapeType Shape, bool Commit>
inline void update_v_move_and_calc_current_impl(std::conditional_t<Commit, ParticlesArray, const ParticlesArray>& sp,
                                                const Field3d& fieldE, const Field3d& fieldB, double dt, double half_dt,
                                                Field3d& fieldJ, double& predictor_power, const PathPolicy& policy) {
    RECORD_TIMER;
    constexpr ShapeFunction shape = ShapeKernel<Shape>::weight;
    constexpr int SMAX = 2 * ShapeKernel<Shape>::deposit_half_width;
    static_assert(SMAX == 4, "trajectory deposition uses a common four-node envelope");

    const double qm = sp.charge() / sp.mass();
    const double charge = sp.charge();
    const double mpw = sp.mpw();
    const Domain& domain = sp.get_domain();
    require_gather_grid(fieldE, domain.grid);
    require_gather_grid(fieldB, domain.grid);
    using Bucket = std::conditional_t<Commit, std::vector<Particle>, const std::vector<Particle>>;

    const double qx = charge * domain.cell_size().x() / (6 * half_dt) * mpw;
    const double qy = charge * domain.cell_size().y() / (6 * half_dt) * mpw;
    const double qz = charge * domain.cell_size().z() / (6 * half_dt) * mpw;
    const PeriodicCurrentNodes aliases{domain.grid, policy.periodic};

#pragma omp parallel for schedule(dynamic, 64) reduction(+ : predictor_power)
    for (int pk = 0; pk < sp.size(); ++pk) {
        Bucket& particles = sp(pk);
        if (particles.empty()) {
            continue;
        }

        const Vector3I point_origin = checked_floor_index(domain.to_cell_coordinates(particles.front().coord));
        const Vector3I cell_origin = deposition_origin(point_origin);
        CurrentBuffer<SMAX> cellBuf;
        cellBuf.zero();
        const CurrentPathDeposit<SMAX> deposit{fieldJ, cellBuf, qx, qy, qz, aliases};

        for (std::size_t i = 0; i < particles.size(); ++i) {
            Particle trial = particles[i];
            const Vector3R start = trial.coord;
            const Vector3R coord = domain.to_cell_coordinates(start);
            const Stencil3D<SMAX> start_shape = make_stencil_at<shape, SMAX>(coord, cell_origin);

            const Stencil3D<2> no = make_linear_stencil_at(coord, point_origin);
            const Vector3I shifted_origin = linear_half_shifted_origin(coord, point_origin);
            const Stencil3D<2> sh = make_linear_stencil_at(coord, shifted_origin, Vector3R::Constant(0.5));
            Vector3R E_p;
            if constexpr (Shape == ShapeType::Quadratic)
                E_p = gather_quadratic_electric(fieldE, make_point_stencil<ShapeType::Quadratic>(coord), sh);
            else
                E_p = interpolateE(fieldE, no, sh);
            const Vector3R B_p = interpolateB(fieldB, no, sh);
            borisPusher::update_vEB(trial, qm, E_p, B_p, dt);
            trial.move(half_dt);
            if constexpr (Commit) {
                Particle& particle = particles[i];
                predictor_power += mpw * charge * 0.5 * (particle.velocity + trial.velocity).dot(E_p);
                particle = trial;
                visit_current_path<shape>(start_shape, start, particle, domain, policy, deposit);
            } else {
                visit_current_path<shape>(start_shape, start, trial, domain, policy, deposit);
            }
        }
        flush_current_buffer(fieldJ, cellBuf, to_storage_index(cell_origin), &aliases);
    }
}

template <ShapeType ST = SHAPE>
inline void fused_push_and_deposit(ParticlesArray& sp, const Field3d& fieldE, const Field3d& fieldB, double dt,
                                   double half_dt, Field3d& fieldJ, double& predictor_power,
                                   const PathPolicy& policy = PathPolicy::none()) {
    if (sp.is_neutral())
        return;

    update_v_move_and_calc_current_impl<ST, true>(sp, fieldE, fieldB, dt, half_dt, fieldJ, predictor_power, policy);
}

inline void trial_corr_current(const ParticlesArray& sp, const Field3d& fieldE, const Field3d& fieldB, double dt,
                               Field3d& current, const PathPolicy& policy) {
    assert(policy.events == nullptr);
    double unused_power = 0.0;
    update_v_move_and_calc_current_impl<SHAPE_CH, false>(sp, fieldE, fieldB, dt, 0.5 * dt, current, unused_power, policy);
}
