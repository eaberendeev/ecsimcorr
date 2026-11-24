#pragma once

#include "core/vector3.h"

namespace borisPusher {
BEREN_HOST_DEVICE inline Vector3R updated_velocity(const Vector3R& velocity, double alpha, const Vector3R& electric,
                                                   const Vector3R& magnetic) {
    const Vector3R a = alpha * electric;
    const Vector3R b = -alpha * magnetic;
    const Vector3R w = velocity + 0.5 * a;
    const Vector3R tmp = b.cross(w);
    return velocity + (a + (tmp + 0.5 * b.cross(tmp)) / (1.0 + 0.25 * b.squaredNorm()));
}
}   // namespace borisPusher
