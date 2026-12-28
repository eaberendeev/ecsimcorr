#pragma once

#include "Particle.h"
#include "core/vector3.h"

namespace borisPusher {

// Non-relativistic Boris rotation over one timestep:
//   w = v^n + (alpha/2) E,   b = -alpha B,   alpha = dt * (q / m)
//   v^{n+1} = v^n + alpha E + (b x w + 0.5 * b x (b x w)) / (1 + |b|^2 / 4)
// Pure value function so scalar loops, SIMD pushers, and future GPU kernels
// share the exact same algebraic formula.
inline Vector3R updated_velocity(const Vector3R& velocity, double alpha, const Vector3R& E_p,
                                 const Vector3R& B_p) noexcept {
    const Vector3R a = alpha * E_p;
    const Vector3R b = -alpha * B_p;
    const Vector3R w = velocity + 0.5 * a;
    const Vector3R tmp = b.cross(w);
    return velocity + a + (tmp + 0.5 * b.cross(tmp)) / (1.0 + 0.25 * b.squaredNorm());
}

inline void update_vEB(Particle& particle, const double qm, const Vector3R& E_p, const Vector3R& B_p,
                       const double dt) noexcept {
    particle.velocity = updated_velocity(particle.velocity, dt * qm, E_p, B_p);
}

}   // namespace borisPusher
