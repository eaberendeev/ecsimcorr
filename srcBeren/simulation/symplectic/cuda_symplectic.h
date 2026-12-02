#pragma once

#include <array>
#include <memory>
#include <vector>

#include "core/vector3.h"
#include "grid/geometry.h"

// The symplectic Whitney scheme resident on the device: fields, charged particles and
// their currents stay there between steps. Particles are stored per species as
// coordinate planes, sorted by storage cell, so that one block advances one bucket
// with the field patch of the bucket in shared memory, as advance_particles does
// on the host. The host keeps the neutrals, the injection and the diagnostics.
namespace symplectic_cuda {
struct Mesh {
    Vector3I size;      // storage nodes per axis
    Vector3I strides;   // vector-field storage strides of one node step
    Vector3R cell_size;
    Vector3R box_min, box_max;
    bool periodic[3];
    bool use_cylinder;
    Vector3R cylinder_center;
    double cylinder_radius;
};

struct Particle {
    Vector3R position;
    Vector3R velocity;
};

struct SpeciesInput {
    double charge;
    double mass;
    double mpw;
    std::vector<Particle> particles;
};

struct Input {
    Mesh mesh;
    // Row offsets of the storage Yee curls: curl_e maps E to B, curl_b maps B to E.
    const int* curl_e_offsets;
    const int* curl_b_offsets;
    // Periodic owner of every vector-field storage entry.
    const int* storage_owner;
    // 1 where the wall conditions keep a field entry; the current shares the electric mask.
    const unsigned char* electric_mask;
    const unsigned char* magnetic_mask;
    // Per storage cell: the bucket can reach an open wall within one pass.
    const unsigned char* wall_buckets;
    // Per storage node (x, y): the node is solved from inside the open cylinder.
    const unsigned char* cylinder_nodes;
    // Bit f: the open walls remove the particles at face f.
    unsigned clip_faces;
    const double* electric;
    const double* magnetic;
    const double* kick_field;
    const double* external_magnetic;   // may be null
};

struct Flow {
    int axis;
    double dt;
};

struct Losses {
    std::array<double, ALL_FACES.size()> energy{};
    std::array<int, ALL_FACES.size()> count{};
};

class State {
   public:
    State(const Input& input, const std::vector<SpeciesInput>& species);
    ~State();
    State(const State&) = delete;
    State& operator=(const State&) = delete;

    // One pass of every species at fixed B, as SimulationSymplectic::particle_pass:
    // the kick by kick_dt (none if 0) and the flows; E -= J dt and each species
    // current += J. False if a flow moves a particle more than a cell.
    bool particle_pass(double kick_dt, const std::vector<Flow>& flows, double dt);
    // HB(dt/2) HE(dt) HB(dt/2) without the kick; keeps the E of the kick.
    void field_flow(double dt);
    void zero_currents();
    void append_particles(int species, const std::vector<Particle>& particles);

    // Wall losses of the last pass.
    Losses losses(int species) const;
    int particle_count(int species) const;
    // `magnetic` may be null.
    void download_fields(double* electric, double* magnetic) const;
    void download_current(int species, double* current) const;
    void download_particles(int species, std::vector<Particle>& particles) const;
    // Diagnostics without the particle snapshot: sum of 0.5 m mpw v_d^2 per component,
    // and the Whitney nodal charge q mpw S of all species on every storage node, before
    // the density boundary conditions.
    Vector3R kinetic_components(int species) const;
    void download_charge_density(double* density) const;

   private:
    struct Storage;
    std::unique_ptr<Storage> storage_;
};
}   // namespace symplectic_cuda
