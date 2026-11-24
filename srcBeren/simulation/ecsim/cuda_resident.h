#pragma once

#include <cstddef>
#include <memory>
#include <vector>

#include "core/vector3.h"

namespace ecsim_cuda {
struct ResidentGrid {
    Vector3I strides;
    Vector3R cell_size;
    Vector3R lower;
    Vector3R upper;
    int field_count;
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
};

struct ResidentSpeciesInput {
    double charge;
    double mass;
    double weight;
    std::vector<ResidentParticle> particles;
};

struct ResidentInput {
    Vector3I periods;
    ResidentGrid grid;
    double dt;
    bool mixed_precision;
    HostCsr curl_e;
    HostCsr curl_b;
    HostCsr maxwell_term;
    HostCsr correction;
    HostCsr response_pattern;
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
};

class ResidentState {
   public:
    ResidentState(const ResidentInput& input, const std::vector<ResidentSpeciesInput>& species);
    ~ResidentState();
    ResidentState(const ResidentState&) = delete;
    ResidentState& operator=(const ResidentState&) = delete;

    void step(bool correction);
    void append_particles(int species, const std::vector<ResidentParticle>& particles);
    double apply_damping(double* damped_electric, double* damped_magnetic);
    void download_fields(double* electric, double* magnetic, double* predictor, double* predicted_current,
                         double* response);
    void download_species(int species, ResidentParticle* particles, double* current);

   private:
    struct Storage;
    std::unique_ptr<Storage> state_;
};
}   // namespace ecsim_cuda
