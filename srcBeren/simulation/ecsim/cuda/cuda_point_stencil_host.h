#pragma once

#include "coupling/stencil.h"
#include "cuda_point_stencil.h"
#include "grid/domain.h"

namespace ecsim_cuda {
inline PointStencil point_stencil(const Vector3R& coord, const Domain& domain) {
    const Vector3R local = domain.to_cell_coordinates(coord);
    const Vector3I origin = checked_floor_index(local);
    const Vector3I shifted_origin = linear_half_shifted_origin(local, origin);
    const Stencil3D<2> no = make_linear_stencil_at(local, origin);
    const Stencil3D<2> sh = make_linear_stencil_at(local, shifted_origin, Vector3R::Constant(0.5));
    const Vector3I cell = to_storage_index(origin);
    PointStencil result{{}, domain.vind(cell.x(), cell.y(), cell.z(), 0), shifted_origin - origin};
    for (int axis = 0; axis < 3; ++axis) {
        for (int node = 0; node < 2; ++node) {
            result.weights[0][axis][node] = no(node, static_cast<Axis>(axis));
            result.weights[1][axis][node] = sh(node, static_cast<Axis>(axis));
        }
    }
    return result;
}

// The ECSIM-Corr force also needs the quadratic weights across each component.
inline QuadraticAcross point_quadratic_across(const Vector3R& coord, const Domain& domain) {
    const Vector3R local = domain.to_cell_coordinates(coord);
    return quadratic_across(local, checked_floor_index(local));
}

inline Vector3I vector_field_strides(const Grid& grid) {
    return {grid.vind(1, 0, 0, 0), grid.vind(0, 1, 0, 0), grid.vind(0, 0, 1, 0)};
}
}   // namespace ecsim_cuda
