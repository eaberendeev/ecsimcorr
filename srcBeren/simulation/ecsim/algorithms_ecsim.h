#pragma once
#include "fields/field_boundaries.h"
#include "particles/particle_array.h"

namespace algorithmsECSIM {

// Staggered: shape of the half-shifted factors of the E and B gather, as in the response.
template <ShapeType ST = SHAPE, ShapeType Staggered = ShapeType::Linear>
void predict_velocity(ParticlesArray& particles, const Field3d& fieldEp, const Field3d& fieldB, const double dt);

Vector3R calc_JE_component(const Field3d& fieldE, const Field3d& fieldJ, const Grid& grid,
                           const FieldBoundaryConditions& bc);

}   // namespace algorithmsECSIM
