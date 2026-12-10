#pragma once

#include <cstddef>
#include <memory>
#include <vector>

#include "core/vector3.h"
#include "grid/geometry.h"

namespace ecsim_response::cuda {
struct HostStencilColumns;
struct HostResponseSlots;
struct RegularPositions;
}   // namespace ecsim_response::cuda

namespace ecsim_cuda {
struct ResidentGrid {
    Vector3I strides;
    Vector3I size;
    Vector3R cell_size;
    Vector3R exact_inverse_cell_size;
    Vector3R lower;
    Vector3R upper;
    Vector3R reflection_center;
    int field_count;
    Vector3R cylinder_center;
    double cylinder_radius;
    bool use_cylinder;
    Vector3I active_start;
    Vector3I active_end;
};

struct ResidentFieldEnergies {
    double energy_e_old;
    double energy_b_old;
    double energy_e;
    double energy_b;
    double energy_b_full;
    double external_power;
    double current_power;
};

struct HostCsr {
    int rows;
    const int* offsets;
    const int* columns;
    const double* values;
};

struct ResidentParticle {
    Vector3R position;
    Vector3R velocity;
    int wall_event = -1;
    bool reflected = false;
};

struct ResidentSpeciesInput {
    double charge;
    double mass;
    double weight;
    bool reflects_as_electron;
    // Same predicate as ParticlesArray::is_neutral() for field coupling.
    bool neutral;
    std::vector<ResidentParticle> particles;
};

struct ResidentWall {
    Face face;
    bool reflects_electrons;
    double radius;
    double energy_threshold;
};

struct ResidentBoundaryFields {
    const int* storage_owner;
    const double* electric_scale;
    const double* electric_offset;
    const double* magnetic_scale;
    const double* current_scale;
    const double* density_scale;
    const double* port_field;
    const int* dirichlet_rows;
    const double* dirichlet_values;
    int dirichlet_count;
    const char* response_mask;
    HostCsr fixed_columns;
};

struct ResidentWallEvents {
    double lost_energy[ALL_FACES.size()];
    int lost[ALL_FACES.size()];
    int reflected[ALL_FACES.size()];
};

struct ResidentContinuity {
    double l2;
    double linf;
};

struct ResidentInput {
    Vector3I periods;
    ResidentGrid grid;
    double dt;
    bool mixed_precision;
    double response_tolerance;
    const int* curl_e_offsets;
    const int* curl_b_offsets;
    HostCsr divergence;
    HostCsr correction;
    const int* response_offsets;
    const int* response_csr_columns;
    const ecsim_response::cuda::RegularPositions* regular_response_positions;
    const ecsim_response::cuda::HostResponseSlots* response_slots;
    const ecsim_response::cuda::HostStencilColumns* response_columns;
    const int* storage_to_unknown;
    const int* unknown_to_storage;
    const int* fixed_positions;
    const double* fixed_values;
    int fixed_count;
    const double* electric;
    const double* magnetic;
    const double* imposed_electric;
    const double* imposed_magnetic;
    const double* damping;
    const unsigned char* cylinder_nodes;
    ResidentBoundaryFields boundary;
    std::vector<ResidentWall> walls;
};

class ResidentState {
   public:
    ResidentState(const ResidentInput& input, const std::vector<ResidentSpeciesInput>& species);
    ~ResidentState();
    ResidentState(const ResidentState&) = delete;
    ResidentState& operator=(const ResidentState&) = delete;

    // `corrector_passes` applies to ECSIM-Corr (`correction`) only.
    // `quadratic_predictor` refines E' as SimulationEcsimCorr::refine_quadratic_point_predictor.
    double step(bool correction, int corrector_passes, ResidentContinuity* continuity,
                bool quadratic_predictor = false);
    void append_particles(int species, const std::vector<ResidentParticle>& particles);
    double apply_damping(double* damped_electric, double* damped_magnetic);
    // Predictor snapshots are optional when diagnostics only use corrected fields.
    void download_fields(double* electric, double* magnetic, double* predictor, double* predicted_current);
    void download_energy_response(double* field);
    void download_particles(int species, ResidentParticle* particles) const;
    void download_current(int species, double* current);
    // Download only the requested 2D storage planes (axis, storage index) of E, B and each
    // non-null species current directly into their positions in the host Field3d buffers.
    void download_field_planes(const std::vector<int>& axes, const std::vector<int>& positions, double* electric,
                               double* magnetic, const std::vector<double*>& species_currents);
    ResidentFieldEnergies field_energies() const;
    // Diagnostic deposits on the device, without the particle snapshot: the quadratic charge density
    // q mpw S (one value per storage node, no boundary condition) and the six raw second moments
    // m mpw v_a v_b in cylindrical components about `center` (six values per node), complete on
    // the requested planes (axis, storage node index).
    void download_density(int species, double* density);
    void download_second_moments(int species, const std::vector<int>& axes, const std::vector<int>& positions,
                                 const Vector3R& center, double* moments);
    // ParticlesArray::calculate_energy_spectrum on the device (1000 bins between the extreme energies).
    void download_spectrum(int species, std::vector<int>& counts, double& minimum, double& maximum);
    Vector3R kinetic_components(int species) const;
    int particle_count(int species) const;
    ResidentWallEvents wall_events(int species) const;
    double wall_work() const;

   private:
    struct Storage;
    std::unique_ptr<Storage> state_;
};
}   // namespace ecsim_cuda
