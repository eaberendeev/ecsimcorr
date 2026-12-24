#pragma once

#include "coupling/esirkepov.h"
#include "particles/Particle.h"
#include "particles/particle_bin.h"
#include "response.h"
#include "utils/bmatrix.h"
#include "utils/memory.h"

namespace ecsim_response {
// Predicted current of the particles of a cell, J = q w (I + R(b)) v / (1 + b^2)
// on the Linear Yee nodes. The buffer starts one node below
// the cell (deposition_origin).
using PredictedCurrent = CurrentBuffer<3>;

// Scalar reference kernel for a single particle.
void update_Lmat2(const Particle& particle, const Domain& domain, double charge, double mass, double mpw,
                  const Field3d& fieldB, double dt, Block& block, PredictedCurrent* current);

// Vectorized SoA cell kernel: preloads the cell's 3x3x3 magnetic field brick
// into L1 once, groups particles by shifted-stencil octant in SoA micro-batches,
// and accumulates the cell response block and optional predicted current.
void accumulate_bin_response(const ParticleBin& bin, const Domain& domain, const Vector3I& storage_cell, double charge,
                             double mass, double mpw, const Field3d& fieldB, double dt, Block& block,
                             PredictedCurrent* current);
}   // namespace ecsim_response
