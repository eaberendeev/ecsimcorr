#pragma once

#include "coupling/esirkepov.h"
#include "coupling/stencil.h"
#include "particles/particle_array.h"

// Accumulate Yee point weights into a buffer with an explicit logical origin.
// The caller groups particles sharing the same unshifted point stencil origin.
template <int N>
inline void decompose_point_current(const Stencil3D<N>& no, const Stencil3D<N>& sh, const Vector3R& value,
                                    CurrentBuffer<N + 1>& buffer, const Vector3I& buffer_origin) {
    const Vector3I unshifted_offset = no.origin - buffer_origin;
    const Vector3I shifted_offset = sh.origin - buffer_origin;
    for (int x = 0; x < N; ++x) {
        const int ix = x + unshifted_offset.x();
        const int ix05 = x + shifted_offset.x();
        assert(ix >= 0 && ix < N + 1 && ix05 >= 0 && ix05 < N + 1);
        for (int y = 0; y < N; ++y) {
            const int iy = y + unshifted_offset.y();
            const int iy05 = y + shifted_offset.y();
            assert(iy >= 0 && iy < N + 1 && iy05 >= 0 && iy05 < N + 1);
            for (int z = 0; z < N; ++z) {
                const int iz = z + unshifted_offset.z();
                const int iz05 = z + shifted_offset.z();
                assert(iz >= 0 && iz < N + 1 && iz05 >= 0 && iz05 < N + 1);
                buffer(ix05, iy, iz, 0) += value.x() * sh(x, Axis::X) * no(y, Axis::Y) * no(z, Axis::Z);
                buffer(ix, iy05, iz, 1) += value.y() * no(x, Axis::X) * sh(y, Axis::Y) * no(z, Axis::Z);
                buffer(ix, iy, iz05, 2) += value.z() * no(x, Axis::X) * no(y, Axis::Y) * sh(z, Axis::Z);
            }
        }
    }
}

// Adjoint of gather_quadratic_electric: value times the compatible weights of
// each component, into a buffer at the point's deposition origin.
template <int component>
inline void decompose_quadratic_point_component(const Stencil3D<4>& quadratic, const Stencil3D<2>& sh, double value,
                                                CurrentBuffer<4>& buffer) {
    constexpr int nx = component == 0 ? 2 : 3;
    constexpr int ny = component == 1 ? 2 : 3;
    constexpr int nz = component == 2 ? 2 : 3;
    const Vector3I offset = sh.origin - quadratic.origin;
    for (int x = 0; x < nx; ++x) {
        const double wx = value * quadratic_electric_weight<component == 0>(quadratic, sh, Axis::X, x);
        for (int y = 0; y < ny; ++y) {
            const double wxy = wx * quadratic_electric_weight<component == 1>(quadratic, sh, Axis::Y, y);
            for (int z = 0; z < nz; ++z) {
                buffer(offset.x() + x, offset.y() + y, offset.z() + z, component) +=
                    wxy * quadratic_electric_weight<component == 2>(quadratic, sh, Axis::Z, z);
            }
        }
    }
}

inline void decompose_quadratic_point_current(const Stencil3D<4>& quadratic, const Stencil3D<2>& sh,
                                              const Vector3R& value, CurrentBuffer<4>& buffer) {
    decompose_quadratic_point_component<0>(quadratic, sh, value.x(), buffer);
    decompose_quadratic_point_component<1>(quadratic, sh, value.y(), buffer);
    decompose_quadratic_point_component<2>(quadratic, sh, value.z(), buffer);
}

namespace coupling {
// Accumulate the instantaneous linear Yee current sum(q*mpw*v*S), with the
// half-shifted factor along each component of shape Staggered (as_staggered).
// fieldJ must be cleared by the caller before accumulating species.
template <ShapeType Staggered = ShapeType::Linear>
void deposit_point_current(const ParticlesArray& particles, Field3d& fieldJ);

// Drift coordinates by dt and accumulate the trajectory-averaged current.
// Every segment (including both reflected legs) uses this same dt for its
// normalization. Wall fates are recorded by the path policy and applied by the
// caller before cell redistribution invalidates particle addresses.
template <ShapeType ST = SHAPE>
inline void drift_and_deposit_current(ParticlesArray& sp, double dt, Field3d& fieldJ,
                                      const PathPolicy& policy = PathPolicy::none()) {
    if (sp.is_neutral()) {
        return;
    }
    ::move_and_calc_current<ST>(sp.cells(), sp.get_domain(), sp.charge(), sp.mpw(), dt, fieldJ, policy);
}

template <ShapeType ST = SHAPE>
inline void drift_and_deposit_current_reference(ParticlesArray& sp, double dt, Field3d& fieldJ,
                                                const PathPolicy& policy = PathPolicy::none()) {
    if (sp.is_neutral()) {
        return;
    }
    ::move_and_calc_current_reference<ST>(sp.cells(), sp.get_domain(), sp.charge(), sp.mpw(), dt, fieldJ, policy);
}

}   // namespace coupling
