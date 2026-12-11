#pragma once

#include <omp.h>

#include <algorithm>
#include <cassert>
#include <nlohmann/json.hpp>
#include <stdexcept>

#include "grid/domain.h"
#include "grid/grid.h"
#include "particles/Particle.h"
#include "simulation/boundary_conditions.h"
#include "utils/containers.h"

// ECCAPFIM formulas from vakurshakov/xpic, implemented with Beren3D shapes/buffers.
// See XPIC_LICENSE and docs/eccapfim.md for provenance and time levels.
namespace algorithmsECCAPFIM {
// Chunk of storage cells for dynamic OpenMP scheduling of particle loops:
// at most 64 cells, and at least eight chunks per thread, so that a small or
// column-shaped grid (few cells hold all markers) still uses every thread.
inline int particle_cell_chunk(int cells) {
    return std::clamp(cells / (8 * omp_get_max_threads()), 1, 64);
}

inline int periodic_node(int physical_index, int axis, const Domain& domain) {
    return domain.grid.periodic_node_owner(physical_index + GHOST_CELLS, axis);
}

inline int node_owner(int physical_index, int axis, const Domain& domain, const BoundaryConditionHandler& bc) {
    if (bc.is_periodic(axis))
        return periodic_node(physical_index, axis, domain);
    const int stored = physical_index + GHOST_CELLS;
    assert(stored >= 0 && stored < domain.size()[axis]);
    return stored;
}

inline Vector3R wrap_position(const Vector3R& position, const Domain& domain, const BoundaryConditionHandler& bc) {
    return bc.wrap_periodic(position, domain);
}

void copy_periodic_nodes(Field3d& field, const Domain& domain, const BoundaryConditionHandler& bc);

struct OrbitFields {
    Vector3R electric{0, 0, 0};
    Vector3R magnetic{0, 0, 0};
};

// Integrate along a straight orbit, split at half-integer cell coordinates.
// The electric gather and current scatter use exactly the same weights.
// deposit_orbit is not thread-safe: each thread deposits into its own array.
OrbitFields gather_orbit(const Field3d& electric, const Field3d& magnetic, const Vector3R& start, const Vector3R& end,
                         const Domain& domain, const BoundaryConditionHandler& bc);
void deposit_orbit(Field3d& current, const Vector3R& start, const Vector3R& end, const Vector3R& velocity,
                   double charge_weight, const Domain& domain, const BoundaryConditionHandler& bc);
// Removes from the field the charge of a particle absorbed at `hit` on `face`.
// At the wall point its quadratic shape still lies on solved nodes (1/8 of the
// charge on the first interior node of a plane, most of it at the cylinder,
// whose wall is a staircase of nodes); dropping the particle there would leave
// that charge in div E. After the accepted step, the current of the
// absorbed-path tail of the explicit deposits (to a point where the shape
// covers only wall and outside nodes) is applied as an impulse,
// E -= dt J_tail, on the free DOFs (free_mask = 1). Inside the nonlinear solve
// the tail would make every absorption a jump of the current. Returns the
// field energy 0.5 sum E^2 over `range` that the impulse removes.
double remove_absorbed_charge(Field3d& electric, const Field3d& free_mask, const IndexRange& range, const Vector3R& hit,
                              Face face, double charge_weight, const Domain& domain,
                              const BoundaryConditionHandler& bc);
void deposit_charge(Field3d& density, const Vector3R& position, double charge_weight, const Domain& domain,
                    const BoundaryConditionHandler& bc);

// Numerical failure data are assembled only on failure; kernels perform no I/O.
struct ParticleSolveFailure : std::runtime_error {
    nlohmann::json details;

    explicit ParticleSolveFailure(nlohmann::json report)
        : std::runtime_error("ECCAPFIM: particle solve did not converge: " + report.at("reason").get<std::string>()),
          details(std::move(report)) {
    }
};

struct OrbitBoundaryEvents {
    Face removed = Face::UNAVAILABLE;
    std::array<int, static_cast<size_t>(Face::Count)> reflected_counts{};
    // Orbit solve statistics: substeps taken, substeps halved after a failed
    // Lorentz solve, and Lorentz iterations of the accepted substeps.
    int substeps = 0;
    int halvings = 0;
    int iterations = 0;
    // Substep level kept across the field iterations of one step: substeps
    // are at most dt / 2^level. It only grows, so a particle whose orbit had
    // to be split once keeps the same split and J[E] stays continuous.
    int level = 0;

    int& reflected(Face face) {
        return reflected_counts[static_cast<size_t>(face)];
    }

    int reflected(Face face) const {
        return reflected_counts[static_cast<size_t>(face)];
    }
};

// x and v are colocated at integer times. Each unwrapped substep is deposited
// before wrapping; the returned endpoint is periodic. Current uses dtau/dt.
// `guess` (optional) is the end state of the previous field iterate; it starts
// the orbit iteration of the whole step instead of free flight.
// `current` is updated without synchronization (see deposit_orbit).
Particle advance_particle(const Particle& initial, const Field3d& electric, const Field3d& magnetic, Field3d& current,
                          double charge_mass, double charge_weight, double dt, const Domain& domain, double tolerance,
                          int max_iterations, const BoundaryConditionHandler& bc,
                          const PathPolicy& policy = PathPolicy::none(), OrbitBoundaryEvents* events = nullptr,
                          const Particle* guess = nullptr);
}   // namespace algorithmsECCAPFIM
