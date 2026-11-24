#pragma once

#include "cuda_point_stencil.h"

namespace ecsim_cuda {
template <bool Magnetic>
__device__ int point_node(const PointStencil& stencil, const Vector3I& strides, int component, int node,
                          double& weight) {
    int index = stencil.base + component;
    weight = 1.0;
    for (int axis = 0; axis < 3; ++axis) {
        const int local = (node >> (2 - axis)) & 1;
        const int shifted = Magnetic ? axis != component : axis == component;
        index += (local + shifted * stencil.shifted_origin_offset[axis]) * strides[axis];
        weight *= stencil.weights[shifted][axis][local];
    }
    return index;
}

template <bool Magnetic>
__device__ Vector3R gather(const double* field, const PointStencil& stencil, const Vector3I& strides) {
    Vector3R result;
    for (int component = 0; component < 3; ++component)
        for (int node = 0; node < 8; ++node) {
            double weight;
            const int index = point_node<Magnetic>(stencil, strides, component, node, weight);
            result[component] += weight * field[index];
        }
    return result;
}
}   // namespace ecsim_cuda
