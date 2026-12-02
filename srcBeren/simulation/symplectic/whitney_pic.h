#pragma once

#include <vector>

#include "fields/field_boundaries.h"
#include "particles/particle_array.h"
#include "utils/containers.h"

// Lowest-order cubical Whitney forms on the Yee mesh: nodal charge, edge E, face B; c = 1.
// The kernels index storage directly, without periodic wrapping: fields must hold
// their periodic images in the ghost nodes, particles must lie inside the box, and
// deposits into ghost nodes are left for the periodic boundary condition to fold.
namespace symplectic {
// The exact flow of H_axis over dt: x_axis moves by dt*v_axis, the transverse velocities
// rotate by the path integral of B and q*mpw times the path integral of the axis edge
// forms is deposited.
struct AxisFlow {
    int axis;
    double dt;
};

// One pass over the particles at fixed B: with E, first the kick v += kick_dt*(q/m)*E(x),
// then the flows in order. Adds the deposits to `current` and leaves its ghost deposits
// for the periodic fold. Then wraps the particles into the box and moves the ones that
// left their cell to its bucket. Every flow must end in its starting cell or in a
// neighbor, and within one cell of the bucket of the pass, so abs(dt*v_axis) may not
// exceed cell_size(axis) per flow; otherwise particles are left between flows and false
// is returned.
bool advance_particles(ParticlesArray& particles, const Field3d& B, const Field3d* E, double kick_dt,
                       const std::vector<AxisFlow>& flows, const FieldBoundaryConditions& boundaries,
                       Field3d& current);

// Maximum of abs(div B) over the cells.
double max_magnetic_divergence(const Domain& domain, const Field3d& B);
}   // namespace symplectic
