#pragma once

#include <exception>
#include <numeric>

#include "coupling/current.h"
#include "coupling/gather.h"
#include "guiding_center.h"
#include "simulation/boundary_conditions.h"

namespace corr_drift {

// Both the gather and its transpose use the same staggered supports.
struct LinearPoint {
    Stencil3D<2> node;
    Stencil3D<2> half;
};

class Guide {
    const Domain& domain_;
    const FieldBoundaryConditions& boundaries_;
    const Field3d& field_;
    Vector3R constant_;
    bool uniform_ = true;

   public:
    Guide(const Domain& domain, const FieldBoundaryConditions& boundaries, const Field3d& field)
        : domain_(domain), boundaries_(boundaries), field_(field), constant_{field[0], field[1], field[2]} {
        for (Eigen::Index i = 3; i < field.data().size(); ++i)
            if (field.data()[i] != constant_[static_cast<int>(i % 3)]) {
                uniform_ = false;
                break;
            }
        if (uniform_)
            check(constant_);
    }

    LinearPoint point(const Vector3R& position) const {
        // Only seam crossings require a remainder operation.
        const Vector3R x = domain_.to_cell_coordinates(
            domain_.contains(position) ? position : boundaries_.wrap_periodic(position, domain_));
        const Vector3I origin = checked_floor_index(x);
        return {make_linear_stencil_at(x, origin),
                make_linear_stencil_at(x, linear_half_shifted_origin(x, origin), Vector3R::Constant(0.5))};
    }

    static void check(const Vector3R& value) {
        const double square = value.squaredNorm();
        if (!(square > 0) || !std::isfinite(square))
            throw std::runtime_error("DriftKinetic requires finite nonzero total magnetic field");
    }

    Vector3R magnetic(const Vector3R& position) const {
        if (uniform_)
            return constant_;
        const LinearPoint s = point(position);
        const Vector3R value = interpolateB(field_, s.node, s.half);
        check(value);
        return value;
    }

    Fields sample(const Field3d& electric, const Vector3R& position) const {
        const LinearPoint s = point(position);
        Fields result{interpolateE(electric, s.node, s.half), constant_, {}, {}};
        if (uniform_)
            return result;
        result.magnetic = interpolateB(field_, s.node, s.half);
        for (int axis = 0; axis < 3; ++axis) {
            Vector3R unit{};
            unit[axis] = 1;
            const double h = domain_.cell_size(axis);
            const Vector3R plus = magnetic(position + 0.5 * h * unit);
            const Vector3R minus = magnetic(position - 0.5 * h * unit);
            const double high = std::sqrt(plus.squaredNorm());
            const double low = std::sqrt(minus.squaredNorm());
            result.grad_strength[axis] = (high - low) / h;
            result.curl_direction += unit.cross(plus / high - minus / low) / h;
        }
        return result;
    }
};

// M = -sum mpw mu b S_B. The component along a Yee face normal
// uses node weights, the two transverse coordinates use half weights.
inline void deposit_moment(Field3d& moment, const LinearPoint& s, const Vector3R& value) {
    for (int c = 0; c < 3; ++c) {
        const Stencil3D<2>& x = c == 0 ? s.node : s.half;
        const Stencil3D<2>& y = c == 1 ? s.node : s.half;
        const Stencil3D<2>& z = c == 2 ? s.node : s.half;
        const Vector3I base = to_storage_index({x.origin.x(), y.origin.y(), z.origin.z()});
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                for (int k = 0; k < 2; ++k) {
                    const double contribution = value[c] * x(i, Axis::X) * y(j, Axis::Y) * z(k, Axis::Z);
#pragma omp atomic update
                    moment(base.x() + i, base.y() + j, base.z() + k, c) += contribution;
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
        if (sp(cell).empty())
            continue;
        try {
            operation(cell);
        } catch (...) {
#pragma omp critical(corr_orbit_failure)
            {
                if (!failure)
                    failure = std::current_exception();
            }
        }
    }
    if (failure)
        std::rethrow_exception(failure);
}

inline void deposit_paths(ParticlesArray& sp, const Guide& guide, const Field3d& electric, double dt,
                          const PathPolicy& policy, Field3d* moment, Paths& paths, bool first_pass) {
    const Domain& domain = sp.get_domain();
    const Vector3R scale = (sp.charge() * sp.mpw() / (6 * dt)) * domain.cell_size();
    constexpr ShapeFunction shape = ShapeKernel<SHAPE_CH>::weight;
    sp.currentOnGrid.setZero();
    if (moment)
        moment->setZero();
    if (first_pass) {
        paths.first.resize(sp.size() + 1);
        paths.first[0] = 0;
        for (int cell = 0; cell < sp.size(); ++cell) paths.first[cell + 1] = paths.first[cell] + sp(cell).size();
        paths.endpoints.resize(paths.first.back());
    }
    const auto sample = [&](const Vector3R& position) { return guide.sample(electric, position); };
    for_cells(sp, [&](int cell) {
        const std::vector<Particle>& particles = sp(cell);
        const Vector3I origin = deposition_origin(domain.to_cell_coordinates(particles.front().coord));
        CurrentBuffer<4> buffer;
        buffer.zero();
        size_t index = paths.first[cell];
        for (const Particle& p : particles) {
            const Vector3R initial = guide.magnetic(p.coord);
            const double strength = std::sqrt(initial.squaredNorm());
            const Vector3R b = initial / strength;
            const double u = p.velocity.dot(b);
            const double mu = 0.5 * sp.mass() * (p.velocity - u * b).squaredNorm() / strength;
            // The input particle stays at n throughout the field passes.
            // Start the next fixed-point solve at the previous trial endpoint.
            Endpoint& cached = paths.endpoints[index++];
            const Orbit guess = first_pass ? Orbit{{}, u} : Orbit{cached.position - p.coord, cached.parallel};
            const Orbit orbit = push(p.coord, u, mu, sp.charge(), sp.mass(), dt, sample, &guess);
            for (int axis = 0; axis < 3; ++axis)
                if (!(std::abs(orbit.displacement[axis]) < domain.cell_size(axis)))
                    throw std::runtime_error("DriftKinetic displacement reaches one cell, reduce Dt");
            Particle end = p;
            end.coord += orbit.displacement;
            const Stencil3D<4> start = make_stencil_at<shape, 4>(domain.to_cell_coordinates(p.coord), origin);
            visit_current_path<shape>(
                start, p.coord, end, domain, policy, [&](const Stencil3D<4>& a, const Stencil3D<4>& z, bool local) {
                    if (local) {
                        decompose_esirkepov_current(a, z, scale.x(), scale.y(), scale.z(), buffer);
                    } else {
                        CurrentBuffer<4> scratch;
                        scratch.zero();
                        decompose_esirkepov_current(a, z, scale.x(), scale.y(), scale.z(), scratch);
                        flush_current_buffer(sp.currentOnGrid, scratch, to_storage_index(a.origin), domain.grid,
                                             policy.periodic);
                    }
                });
            if (moment) {
                const Vector3R middle = p.coord + 0.5 * orbit.displacement;
                deposit_moment(*moment, guide.point(middle), (-sp.mpw() * mu) * guide.magnetic(middle).normalized());
            }
            cached = {end.coord, orbit.parallel, mu};
        }
        flush_current_buffer(sp.currentOnGrid, buffer, to_storage_index(origin), domain.grid, policy.periodic);
    });
}

inline void finish_paths(ParticlesArray& sp, Paths& paths, const Guide& final_guide, double work) {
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
    if (energy > 0)
        lambda = std::sqrt(1 + defect / energy);
    else if (std::abs(defect) > 1e-13 || !std::isfinite(defect))
        throw std::runtime_error("DriftKinetic has no parallel energy for correction");
    if (!std::isfinite(lambda) || lambda <= 0)
        throw std::runtime_error("DriftKinetic invalid parallel energy correction, reduce Dt");
    for_cells(sp, [&](int cell) {
        size_t index = paths.first[cell];
        for (Particle& p : sp(cell)) {
            const Endpoint& end = paths.endpoints[index++];
            const Vector3R field = final_guide.magnetic(end.position);
            const double strength = std::sqrt(field.squaredNorm());
            const Vector3R b = field / strength;
            // Only the magnitude encodes mu. The transverse direction is arbitrary.
            Vector3R axis = p.velocity - p.velocity.dot(b) * b;
            if (axis.squaredNorm() < 1e-28)
                axis = b.cross(std::abs(b.x()) < 0.8 ? Vector3R(1, 0, 0) : Vector3R(0, 1, 0));
            p.velocity = (lambda * end.parallel) * b +
                         std::sqrt(2 * end.mu * strength / (sp.mass() * axis.squaredNorm())) * axis;
            p.coord = end.position;
        }
    });
}
}   // namespace corr_drift
