#pragma once

#include "utils/containers.h"

class ParticlesArray;

namespace ecsim_cuda {
// Updates velocities in place, preserving the storage and addresses of all particles.
// Returns the predictor work per unit time if requested. `compatible_electric`
// gathers E with the ECSIM-Corr weights (linear along, quadratic across).
double push_velocities(ParticlesArray& species, const Field3d& electric, const Field3d& magnetic, double dt,
                       bool measure_work, bool compatible_electric);
}   // namespace ecsim_cuda
