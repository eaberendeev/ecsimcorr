#pragma once

#include <span>
#include <vector>

#include "fields/field_boundaries.h"
#include "particles/particle_array.h"
#include "particles/particle_path.h"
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

// One pass over the particles at fixed B (plus the imposed external_B, if any): with E,
// first the kick v += kick_dt*(q/m)*E(x), then the flows in order. Adds the deposits to
// `current` and leaves its ghost deposits for the periodic fold. A particle that hits an
// open wall of `walls` is erased at the hit, its loss recorded in the step state, and its
// current continued beyond the wall to remove the remaining nodal charge. Then wraps the
// particles into the box and moves the ones that left their cell to its bucket. Every flow must end in its starting
// cell or in a neighbor, and within one cell of the bucket of the pass, so abs(dt*v_axis) may not exceed
// cell_size(axis) per flow; false indicates a partial step that must be discarded.
bool advance_particles(ParticlesArray& particles, const Field3d& B, const Field3d* external_B, const Field3d* E,
                       double kick_dt, std::span<const AxisFlow> flows, const FieldBoundaryConditions& boundaries,
                       const PathPolicy& walls, Field3d& current);

// Near open walls a bucket can reach a wall within one pass: its particles then leave
// the pass at the first wall hit. A wall stays out of reach when the cells within one
// of the bucket, where the flows keep the particles, lie inside the box and the cylinder.
bool reaches_wall(const Domain& domain, const FieldBoundaryConditions& boundaries, const PathPolicy& walls,
                  const Vector3I& bucket_cell);

// 1 for the storage cells of the div B diagnostic: all cells with an upper neighbor on every
// axis; with nonperiodic boundaries, only those whose faces are all solved.
std::vector<unsigned char> magnetic_divergence_cells(const Domain& domain, const FieldBoundaryConditions* boundaries);

// Maximum of abs(div B) over the cells; with nonperiodic boundaries, over the cells
// whose faces are all solved.
double max_magnetic_divergence(const Domain& domain, const Field3d& B,
                               const FieldBoundaryConditions* boundaries = nullptr);
}   // namespace symplectic
