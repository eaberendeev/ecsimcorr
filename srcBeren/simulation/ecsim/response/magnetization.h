#pragma once

namespace ecsim_response {

// Boris rotation numerator M(b) = I + [b]_x + b b^T for the dimensionless
// cyclotron vector b = (dt / 2) * (q / m) * B (Lapenta 2017, ECSIM):
//   v_mid = (I + [b]_x + b b^T) / (1 + |b|^2) * (v^n + (dt/2)(q/m) E')
//   J_p   = q w / (1 + |b|^2) * M(b) * v^n
//   L_p   = (dt^2 / 4) (q / m) * q w / (1 + |b|^2) * M(b)
// Plain value struct so both scalar references, CPU SIMD loops, and future
// device kernels share the exact algebraic formula.
struct RotationNumerator {
    double m00, m01, m02;
    double m10, m11, m12;
    double m20, m21, m22;
};

inline RotationNumerator rotation_numerator(double bx, double by, double bz) noexcept {
    return {
        1.0 + bx * bx, +bz + bx * by, -by + bx * bz, -bz + by * bx, 1.0 + by * by,
        +bx + by * bz, +by + bz * bx, -bx + bz * by, 1.0 + bz * bz,
    };
}

}   // namespace ecsim_response
