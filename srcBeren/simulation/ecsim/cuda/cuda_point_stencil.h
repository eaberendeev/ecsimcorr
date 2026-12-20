#pragma once

#include <cmath>

#include "core/vector3.h"
#include "coupling/shape.h"

namespace ecsim_cuda {
struct PointStencil {
    double weights[2][3][2];
    int base;
    Vector3I shifted_origin_offset;
};

// Quadratic nodal weights of a particle per axis, for the ECSIM-Corr electric
// force: the nodes start at the linear origin plus origin_offset (-1 or 0).
struct QuadraticAcross {
    double weights[3][3];
    Vector3I origin_offset;
};

// `coord` is the logical cell coordinate and `origin` its floor, as for PointStencil.
BEREN_HOST_DEVICE inline QuadraticAcross quadratic_across(const Vector3R& coord, const Vector3I& origin) {
    QuadraticAcross result{};
    for (int axis = 0; axis < 3; ++axis) {
        const int first = static_cast<int>(floor(coord[axis] + 0.5)) - 1;
        result.origin_offset[axis] = first - origin[axis];
        for (int node = 0; node < 3; ++node) {
            result.weights[axis][node] = Shape2(double(first + node) - coord[axis]);
        }
    }
    return result;
}

struct PointParticle {
    PointStencil stencil;
    Vector3R velocity;
};
}   // namespace ecsim_cuda
