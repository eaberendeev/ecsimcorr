#pragma once

#include "core/vector3.h"

namespace ecsim_cuda {
struct PointStencil {
    double weights[2][3][2];
    int base;
    Vector3I shifted_origin_offset;
};

struct PointParticle {
    PointStencil stencil;
    Vector3R velocity;
};
}   // namespace ecsim_cuda
