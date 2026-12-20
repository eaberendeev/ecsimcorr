#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "core/indexing.h"
#include "cuda_field_solver.h"
#include "cuda_point_stencil.h"

namespace ecsim_response::cuda {
inline constexpr int components = 3;
inline constexpr int nodes_per_component = 12;
inline constexpr int support_nodes = 8;
inline constexpr int support_groups = 8;
inline constexpr int block_entries = components * components * nodes_per_component * nodes_per_component;

struct ParticleInput {
    ecsim_cuda::PointParticle point;
    int support_group;
};

struct ResponseScales {
    double half_dt;
    double half_dt_qm;
    double macro_charge;
};

class MagneticField {
   public:
    MagneticField(const double* values, std::size_t count, const Vector3I& strides);
    ~MagneticField();
    MagneticField(const MagneticField&) = delete;
    MagneticField& operator=(const MagneticField&) = delete;
    void upload(const double* values);
    const double* values() const;
    const Vector3I& strides() const;

   private:
    double* values_ = nullptr;
    std::size_t count_;
    Vector3I strides_;
};

struct SupportLayout {
    int nodes[support_groups][components][support_nodes];
    Vector3I offsets[components][nodes_per_component];
};

// Upper bound of 123 columns in a regular response row fits in int8_t.
struct RegularPositions {
    std::int8_t slot[support_groups][components][support_nodes][components][support_nodes];
    std::int8_t cell_slot[block_entries];
    std::uint8_t cell_node[support_groups][components][support_nodes];
    Vector3I cell_offset[components][nodes_per_component];
};

struct HostStencilColumns {
    // Empty when the original CSR already represents every row explicitly.
    std::vector<int> row_layout;
    std::vector<int> explicit_columns;
    ecsim_cuda::StencilColumnOffsets by_component{};
};

struct HostResponseSlots {
    // Regular rows use canonical slots directly. Other rows map canonical slots to CSR slots.
    std::vector<int> offsets;
    std::vector<int> slots;
};

BEREN_HOST_DEVICE inline int support_group(const Vector3I& shifted_origin_offset) {
    return Indexer<2, 2, 2>::calculate(shifted_origin_offset[0] + 1, shifted_origin_offset[1] + 1,
                                       shifted_origin_offset[2] + 1);
}

SupportLayout linear_support_layout();
RegularPositions regular_response_positions(const int* block_positions);
ecsim_cuda::StencilColumnOffsets padded_stencil_offsets(const Vector3I& padded_strides);

struct CellResponse {
    double matrix[block_entries];
    double current[components][nodes_per_component];
};

struct AssemblyInput {
    const int* row_offsets;
    const int* columns;
    const double* values;
    int rows;
    int nonzeros;
    const int* unknowns;
    std::size_t storage_count;
    bool deposit_current;
    Vector3I storage_size;
};

class ResponseAssembly {
   public:
    ResponseAssembly(const AssemblyInput& input, const SupportLayout& layout, bool use_wmma, const double* magnetic,
                     const Vector3I& strides);
    ~ResponseAssembly();
    ResponseAssembly(const ResponseAssembly&) = delete;
    ResponseAssembly& operator=(const ResponseAssembly&) = delete;

    void reset(const double* magnetic, bool deposit_current);

    // Each cell occupies [offsets[cell], offsets[cell+1]). With WMMA, each
    // range is grouped by support_group. Add batches in species order.
    void add(const ParticleInput* particles, std::size_t particle_count, const std::size_t* offsets,
             const Vector3I* cells, int cell_count, const ResponseScales& scales);
    void download(double* values, double* current);
    void configure_predictor(const char* response_mask, const int* fixed_positions, const double* fixed_values,
                             int fixed_count);
    ecsim_cuda::DeviceCsr predictor(double response_tolerance);

   private:
    struct Storage;
    std::unique_ptr<Storage> storage_;
};
}   // namespace ecsim_response::cuda
