#pragma once

#include "cuda_point_stencil.h"

namespace ecsim_cuda {
template <bool Magnetic>
__device__ double point_weight(const PointStencil& stencil, int component, int node) {
    double weight = 1.0;
#pragma unroll
    for (int axis = 0; axis < 3; ++axis) {
        const bool upper = ((node >> (2 - axis)) & 1) != 0;
        const bool shifted = Magnetic ? axis != component : axis == component;
        const double lower_weight = shifted ? stencil.weights[1][axis][0] : stencil.weights[0][axis][0];
        const double upper_weight = shifted ? stencil.weights[1][axis][1] : stencil.weights[0][axis][1];
        weight *= upper ? upper_weight : lower_weight;
    }
    return weight;
}

template <bool Magnetic>
__device__ int point_node(const PointStencil& stencil, const Vector3I& strides, int component, int node,
                          double& weight) {
    int index = stencil.base + component;
    weight = point_weight<Magnetic>(stencil, component, node);
#pragma unroll
    for (int axis = 0; axis < 3; ++axis) {
        const int local = (node >> (2 - axis)) & 1;
        const int shifted = Magnetic ? axis != component : axis == component;
        index += (local + shifted * stencil.shifted_origin_offset[axis]) * strides[axis];
    }
    return index;
}

// Same weights and summation order as point_node, with the node offsets of each
// component computed once.
template <bool Magnetic>
__device__ Vector3R gather(const double* field, const PointStencil& stencil, const Vector3I& strides) {
    Vector3R result;
#pragma unroll
    for (int component = 0; component < 3; ++component) {
        double lower[3], upper[3];
        int index = stencil.base + component;
#pragma unroll
        for (int axis = 0; axis < 3; ++axis) {
            const int shifted = (Magnetic ? axis != component : axis == component) ? 1 : 0;
            lower[axis] = stencil.weights[shifted][axis][0];
            upper[axis] = stencil.weights[shifted][axis][1];
            index += shifted * stencil.shifted_origin_offset[axis] * strides[axis];
        }
        double sum = 0.0;
#pragma unroll
        for (int node = 0; node < 8; ++node) {
            const int x = (node >> 2) & 1, y = (node >> 1) & 1, z = node & 1;
            const double weight =
                1.0 * (x ? upper[0] : lower[0]) * (y ? upper[1] : lower[1]) * (z ? upper[2] : lower[2]);
            sum += weight * field[index + x * strides[0] + y * strides[1] + z * strides[2]];
        }
        result[component] = sum;
    }
    return result;
}

// ECSIM-Corr electric force: for each component the half-shifted linear weights
// along it and quadratic weights across it, the weights of the short-path
// Esirkepov current. Same summation order as gather_quadratic_electric_component.
__device__ inline Vector3R gather_compatible_electric(const double* field, const PointStencil& stencil,
                                                      const QuadraticAcross& across, const Vector3I& strides) {
    Vector3R result;
#pragma unroll
    for (int component = 0; component < 3; ++component) {
        const int a = (component + 1) % 3;
        const int b = (component + 2) % 3;
        const int origin = stencil.base + component + stencil.shifted_origin_offset[component] * strides[component] +
                           across.origin_offset[a] * strides[a] + across.origin_offset[b] * strides[b];
        double sum = 0.0;
#pragma unroll
        for (int i = 0; i < 2; ++i) {
            double plane = 0.0;
#pragma unroll
            for (int j = 0; j < 3; ++j) {
                double row = 0.0;
#pragma unroll
                for (int k = 0; k < 3; ++k)
                    row +=
                        across.weights[b][k] * field[origin + i * strides[component] + j * strides[a] + k * strides[b]];
                plane += across.weights[a][j] * row;
            }
            sum += stencil.weights[1][component][i] * plane;
        }
        result[component] = sum;
    }
    return result;
}
}   // namespace ecsim_cuda
