#pragma once

#include "utils/containers.h"

class ParticlesArray;

namespace ecsim_cuda {
// Updates velocities in place, preserving the storage and addresses of all particles.
// Returns the predictor work per unit time if requested.
double push_velocities(ParticlesArray& species, const Field3d& electric, const Field3d& magnetic, double dt,
                       bool measure_work);
}   // namespace ecsim_cuda
