#pragma once

class ParticlesArray;
struct PathPolicy;

#include "utils/containers.h"

namespace ecsim_cuda {
void drift_and_deposit(ParticlesArray& particles, double half_dt, Field3d& current, const PathPolicy& policy);
void push_and_deposit(ParticlesArray& particles, const Field3d& electric, const Field3d& magnetic, double dt,
                      double half_dt, Field3d& current, double& predictor_power, const PathPolicy& policy);
}   // namespace ecsim_cuda
