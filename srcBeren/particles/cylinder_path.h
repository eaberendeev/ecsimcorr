#pragma once

#include <cmath>

#include "core/vector3.h"

// The outward root of the transverse displacement, in units of the step.
// A start outside, a tangency and a hit at the trial endpoint give 1.
BEREN_HOST_DEVICE inline double cylinder_exit_fraction(const Vector3R& start, const Vector3R& end,
                                                       const Vector3R& center, double radius) {
    const double x = start[0] - center[0], y = start[1] - center[1];
    const double dx = end[0] - start[0], dy = end[1] - start[1];
    const double c = x * x + y * y - radius * radius;
    const double a = dx * dx + dy * dy;
    if (c > 0.0 || a < 1e-30) {
        return 1.0;
    }
    const double b = 2.0 * (x * dx + y * dy);
    const double discriminant = b * b - 4.0 * a * c;
    if (discriminant <= 0.0) {
        return 1.0;
    }
    const double t = (-b + sqrt(discriminant)) / (2.0 * a);
    return t >= 0.0 && t < 1.0 ? t : 1.0;
}

// Follow the radial ray until the shape misses every node whose electric
// edges lie inside the cylinder. On an interval endpoint the weight is zero.
template <typename FieldNode>
BEREN_HOST_DEVICE Vector3R cylinder_absorption_end(const Vector3R& hit, const Vector3R& center,
                                                   const Vector3R& coordinates, const Vector3R& cell_size,
                                                   double support_radius, const FieldNode& inside) {
    const double rx = hit[0] - center[0], ry = hit[1] - center[1];
    const double radius = hypot(rx, ry);
    if (radius == 0.0) {
        return hit;
    }
    const Vector3R direction(rx / radius / cell_size[0], ry / radius / cell_size[1], 0.0);
    constexpr int window = 6;
    const int i0 = static_cast<int>(floor(coordinates[0]));
    const int j0 = static_cast<int>(floor(coordinates[1]));
    double distance = 0.0;
    bool moved = true;
    while (moved) {
        moved = false;
        for (int i = i0 - window; i <= i0 + window; ++i) {
            for (int j = j0 - window; j <= j0 + window; ++j) {
                if (!inside(i, j)) {
                    continue;
                }
                double lower = -HUGE_VAL;
                double upper = HUGE_VAL;
                const double offset[2] = {i - coordinates[0], j - coordinates[1]};
                for (int axis = 0; axis < 2; ++axis) {
                    const double u = direction[axis];
                    if (u == 0.0) {
                        if (fabs(offset[axis]) >= support_radius) {
                            upper = lower;
                        }
                    } else {
                        const double first = (offset[axis] - support_radius) / u;
                        const double last = (offset[axis] + support_radius) / u;
                        lower = fmax(lower, fmin(first, last));
                        upper = fmin(upper, fmax(first, last));
                    }
                }
                if (lower < distance && distance < upper) {
                    distance = upper;
                    moved = true;
                }
            }
        }
    }
    return {hit[0] + distance * rx / radius, hit[1] + distance * ry / radius, hit[2]};
}
