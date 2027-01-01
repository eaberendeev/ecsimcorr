#pragma once

#include "Particle.h"
#include "core/vector3.h"

namespace borisPusher {

// Non-relativistic Boris rotation over one timestep:
//   w = v^n + (alpha/2) E,   r = -alpha B,   alpha = dt * (q / m)
//   v^{n+1} = v^n + alpha E + (r x w + 0.5 * r x (r x w)) / (1 + |r|^2 / 4)
// Component form is the single source of truth so scalar loops, #pragma omp simd
// pushers (avoiding 24-byte aggregate return blocking GCC loop vectorization),
// and future device kernels share the exact same algebraic formula.
[[gnu::always_inline]] inline void updated_velocity_components(double vx, double vy, double vz, double alpha, double ex,
                                                               double ey, double ez, double bx, double by, double bz,
                                                               double& out_vx, double& out_vy,
                                                               double& out_vz) noexcept {
    const double ax = alpha * ex;
    const double ay = alpha * ey;
    const double az = alpha * ez;
    const double rx = -alpha * bx;
    const double ry = -alpha * by;
    const double rz = -alpha * bz;
    const double wx = vx + 0.5 * ax;
    const double wy = vy + 0.5 * ay;
    const double wz = vz + 0.5 * az;
    const double tx = ry * wz - rz * wy;
    const double ty = rz * wx - rx * wz;
    const double tz = rx * wy - ry * wx;
    const double btx = ry * tz - rz * ty;
    const double bty = rz * tx - rx * tz;
    const double btz = rx * ty - ry * tx;
    const double inv = 1.0 / (1.0 + 0.25 * (rx * rx + ry * ry + rz * rz));
    out_vx = vx + ax + (tx + 0.5 * btx) * inv;
    out_vy = vy + ay + (ty + 0.5 * bty) * inv;
    out_vz = vz + az + (tz + 0.5 * btz) * inv;
}

inline Vector3R updated_velocity(const Vector3R& velocity, double alpha, const Vector3R& E_p,
                                 const Vector3R& B_p) noexcept {
    double out_vx = 0.0;
    double out_vy = 0.0;
    double out_vz = 0.0;
    updated_velocity_components(velocity.x(), velocity.y(), velocity.z(), alpha, E_p.x(), E_p.y(), E_p.z(), B_p.x(),
                                B_p.y(), B_p.z(), out_vx, out_vy, out_vz);
    return Vector3R(out_vx, out_vy, out_vz);
}

inline void update_vEB(Particle& particle, const double qm, const Vector3R& E_p, const Vector3R& B_p,
                       const double dt) noexcept {
    particle.velocity = updated_velocity(particle.velocity, dt * qm, E_p, B_p);
}

}   // namespace borisPusher
