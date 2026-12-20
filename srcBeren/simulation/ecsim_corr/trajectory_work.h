#pragma once

#include <functional>
#include <limits>

#include "algorithms_ecsim_corr.h"
#include "fields/field_boundaries.h"

namespace corr_work {
inline constexpr ShapeFunction shape = ShapeKernel<SHAPE_CH>::weight;

struct Work {
    double particle = 0;
    double wall = 0;
};

inline double segment_work(const Field3d& field, const Stencil3D<4>& from, const Stencil3D<4>& to,
                           const Vector3R& scale) {
    CurrentBuffer<4> integrated;
    integrated.zero();
    decompose_esirkepov_current(from, to, scale.x(), scale.y(), scale.z(), integrated);
    const Vector3I origin = to_storage_index(from.origin);
    double result = 0;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            for (int k = 0; k < 4; ++k) {
                for (int d = 0; d < 3; ++d) {
                    const int x = origin.x() + i, y = origin.y() + j, z = origin.z() + k;
                    if (field.checkIndex(x, y, z, d)) {
                        result += integrated(i, j, k, d) * field(x, y, z, d);
                    }
                }
            }
        }
    }
    return result;
}

inline Work measure(const Field3d& field, const Domain& domain, const Vector3R& start, const ParticleCurrentPath& path,
                    const Vector3R& scale) {
    Work result;
    if (start == path.end && !path.reflected && !path.tail) {
        return result;
    }
    using Deposit = std::function<void(const Stencil3D<4>&, const Stencil3D<4>&, bool)>;
    const Deposit physical = [&field, &scale, &result](const Stencil3D<4>& from, const Stencil3D<4>& to, bool) {
        result.particle += segment_work(field, from, to, scale);
    };
    const Deposit wall = [&field, &scale, &result](const Stencil3D<4>& from, const Stencil3D<4>& to, bool) {
        result.wall += segment_work(field, from, to, scale);
    };
    const Stencil3D<4> stencil = make_deposition_stencil<shape, 4>(domain.to_cell_coordinates(start));
    visit_deposited_path<shape>(stencil, start, path, domain, physical, wall);
    if (path.crossing.fate == ParticleFate::Removed && !path.tail) {
        // The planar deposit is a single segment ending outside the wall.
        // Keep that Maxwell current. The transfer work is its work minus
        // the work obtained by ending the same deposit at the physical hit.
        const double full = result.particle;
        result.particle = 0;
        const ParticleCurrentPath flight{path.crossing.point, path.crossing.point, {}, false, false};
        visit_deposited_path<shape>(stencil, start, flight, domain, physical, wall);
        result.wall = full - result.particle;
    }
    return result;
}

inline Particle before_push(const Particle& after, const Vector3R& middle, const Domain& domain,
                            const Field3d& predictor, const Field3d& magnetic, double qm, double dt) {
    const Vector3R u = domain.to_cell_coordinates(middle);
    const Vector3I origin = checked_floor_index(u);
    const Stencil3D<2> no = make_linear_stencil_at(u, origin);
    const Stencil3D<2> sh = make_linear_stencil_at(u, linear_half_shifted_origin(u, origin), Vector3R::Constant(0.5));
    Vector3R e;
    if constexpr (shape == Shape2) {
        e = gather_quadratic_electric(predictor, make_stencil_at<Shape2, 4>(u, deposition_origin(origin)), sh);
    } else {
        e = interpolateE(predictor, no, sh);
    }
    const Vector3R b = interpolateB(magnetic, no, sh);
    Particle first = after;
    borisPusher::update_vEB(first, qm, e, b, -dt);
    first.coord = middle;
    return first;
}

// Restore the unwrapped trial of the first drift from its post-boundary midpoint.
inline bool rewind_drift(Particle& first, double half_dt, Vector3R& start, const Domain& domain,
                         const FieldBoundaryConditions& boundaries, const PathPolicy& policy) {
    start = first.coord - half_dt * first.velocity;
    const Vector3R wrapped = boundaries.wrap_periodic(start, domain);
    first.coord += wrapped - start;
    start = wrapped;
    const double roundoff = 16 * std::numeric_limits<double>::epsilon() * std::max(1.0, domain.geom.box_max.abs_max());
    if (domain.contains(start, -roundoff)) {
        return true;
    }

    // The supported reflection reverses the axial velocity. Reversing the
    // drift then lands in the reflected image of the original starting point.
    const Face face = start.z() < domain.geom.box_min.z() ? Face::ZMIN : Face::ZMAX;
    if (!policy.clips(face)) {
        return false;
    }
    const Vector3R original = domain.geom.reflect_from_face(face, start);
    Particle outgoing = first;
    outgoing.coord = domain.geom.reflect_from_face(face, first.coord);
    outgoing.velocity.z() = -outgoing.velocity.z();
    if (!domain.contains(original) ||
        !current_particle_path(original, outgoing, domain, policy, shape_support_radius<shape>()).reflected) {
        return false;
    }
    start = original;
    first = outgoing;
    return true;
}
}   // namespace corr_work
