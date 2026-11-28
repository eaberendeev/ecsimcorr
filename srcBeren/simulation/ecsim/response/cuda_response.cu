#include <cuda_runtime.h>
#include <mma.h>

#include <stdexcept>
#include <string>

#include "cuda_response.h"
#include "simulation/ecsim/cuda_gather.cuh"
#include "simulation/ecsim/cuda_memory.cuh"

namespace ecsim_response::cuda {
namespace {
constexpr int threads_per_cell = 256;
constexpr int particles_per_tile = 32;
constexpr int entries_per_thread = (block_entries + threads_per_cell - 1) / threads_per_cell;

struct ParticleResponse {
    double weights[components][nodes_per_component];
    double rotation[components][components];
    double current[components];
    int support_group;
};

using ecsim_cuda::check;
using ecsim_cuda::DeviceBuffer;

__global__ void prepare_particles(const ParticleInput* input, std::size_t count, const double* magnetic_field,
                                  Vector3I strides, SupportLayout layout, ResponseScales scales,
                                  ParticleResponse* output) {
    const std::size_t index = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (index >= count)
        return;
    const ParticleInput& particle = input[index];
    const ecsim_cuda::PointStencil& stencil = particle.point.stencil;
    ParticleResponse response{};
    const int group = particle.support_group;
    response.support_group = group;
    const Vector3R field = ecsim_cuda::gather<true>(magnetic_field, stencil, strides);
    for (int component = 0; component < components; ++component) {
        for (int node = 0; node < support_nodes; ++node) {
            double electric_weight = 1.0;
            for (int axis = 0; axis < components; ++axis) {
                const int local = (node >> (2 - axis)) & 1;
                electric_weight *= stencil.weights[axis == component][axis][local];
            }
            response.weights[component][layout.nodes[group][component][node]] = electric_weight;
        }
    }
    const Vector3R b = scales.half_dt_qm * field;
    const double current_scale = scales.macro_charge / (1.0 + b.squaredNorm());
    const double factor = scales.half_dt * scales.half_dt_qm * current_scale;
    const double bx = b[0], by = b[1], bz = b[2];
    response.rotation[0][0] = factor * (1.0 + bx * bx);
    response.rotation[0][1] = factor * (bz + bx * by);
    response.rotation[0][2] = factor * (-by + bx * bz);
    response.rotation[1][0] = factor * (-bz + by * bx);
    response.rotation[1][1] = factor * (1.0 + by * by);
    response.rotation[1][2] = factor * (bx + by * bz);
    response.rotation[2][0] = factor * (by + bz * bx);
    response.rotation[2][1] = factor * (-bx + bz * by);
    response.rotation[2][2] = factor * (1.0 + bz * bz);
    const Vector3R& velocity = particle.point.velocity;
    const Vector3R current = current_scale * (velocity + velocity.cross(b) + b * velocity.dot(b));
    for (int component = 0; component < components; ++component) response.current[component] = current[component];
    output[index] = response;
}

__global__ void accumulate_cells(const ParticleResponse* particles, const std::size_t* offsets, CellResponse* blocks) {
    __shared__ ParticleResponse tile[particles_per_tile];
    const int lane = threadIdx.x;
    const int cell = blockIdx.x;
    const std::size_t end = offsets[cell + 1];
    double sums[entries_per_thread]{};
    double current = 0.0;
    for (std::size_t begin = offsets[cell]; begin < end; begin += particles_per_tile) {
        const int count = end - begin < particles_per_tile ? int(end - begin) : particles_per_tile;
        if (lane < count)
            tile[lane] = particles[begin + lane];
        __syncthreads();

        if (lane < components * nodes_per_component) {
            const int component = lane / nodes_per_component;
            const int node = lane % nodes_per_component;
            for (int p = 0; p < count; ++p) current += tile[p].weights[component][node] * tile[p].current[component];
        }
        for (int i = 0; i < entries_per_thread; ++i) {
            const int entry = lane + i * threads_per_cell;
            if (entry >= block_entries)
                break;
            const int column_node = entry % nodes_per_component;
            const int row_node = entry / nodes_per_component % nodes_per_component;
            const int pair = entry / (nodes_per_component * nodes_per_component);
            const int row_component = pair / components;
            const int column_component = pair % components;
            for (int p = 0; p < count; ++p) {
                const ParticleResponse& particle = tile[p];
                sums[i] += particle.weights[row_component][row_node] * particle.weights[column_component][column_node] *
                           particle.rotation[row_component][column_component];
            }
        }
        __syncthreads();
    }

    CellResponse& block = blocks[cell];
    if (lane < components * nodes_per_component)
        block.current[lane / nodes_per_component][lane % nodes_per_component] = current;
    for (int i = 0; i < entries_per_thread; ++i) {
        const int entry = lane + i * threads_per_cell;
        if (entry < block_entries)
            block.matrix[entry] = sums[i];
    }
}

// A warp accumulates one component pair, and each support group has a fixed
// 8-by-8 output footprint in the 12-by-12 block of that pair.
__global__ void accumulate_cells_wmma(const ParticleResponse* particles, const std::size_t* offsets,
                                      SupportLayout layout, CellResponse* blocks, int* assembly_error) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
    namespace wmma = nvcuda::wmma;
    constexpr int warp_size = 32;
    constexpr int particles_per_mma = 4;
    constexpr int pairs = components * components;
    constexpr unsigned full_warp = 0xffffffffu;
    __shared__ __align__(32) double left_tiles[pairs][warp_size];
    __shared__ __align__(32) double right_tiles[pairs][warp_size];
    __shared__ __align__(32) double output_tiles[pairs][support_nodes * support_nodes];

    const int pair = threadIdx.x / warp_size;
    const int lane = threadIdx.x % warp_size;
    const int row_component = pair / components;
    const int col_component = pair % components;
    const int cell = blockIdx.x;
    const std::size_t end = offsets[cell + 1];
    double* pair_block = blocks[cell].matrix + pair * nodes_per_component * nodes_per_component;
    double current = 0.0;
    for (int entry = lane; entry < nodes_per_component * nodes_per_component; entry += warp_size)
        pair_block[entry] = 0.0;
    __syncwarp();

    for (std::size_t begin = offsets[cell]; begin < end;) {
        const int kind = particles[begin].support_group;
        const int* row_nodes = layout.nodes[kind][row_component];
        const int* col_nodes = layout.nodes[kind][col_component];
        std::size_t group_end = begin;
        if (lane == 0)
            while (group_end < end && particles[group_end].support_group == kind) ++group_end;
        const unsigned long long lane_end = group_end;
        group_end = __shfl_sync(full_warp, lane_end, 0);

        if (row_component == col_component && lane < nodes_per_component)
            for (std::size_t p = begin; p < group_end; ++p)
                current += particles[p].weights[row_component][lane] * particles[p].current[row_component];

        wmma::fragment<wmma::accumulator, support_nodes, support_nodes, particles_per_mma, double> product;
        wmma::fill_fragment(product, 0.0);
        for (std::size_t batch = begin; batch < group_end; batch += particles_per_mma) {
            const std::size_t p = batch + lane % particles_per_mma;
            const int node = lane / particles_per_mma;
            double left = 0.0;
            double right = 0.0;
            if (p < group_end) {
                const ParticleResponse& particle = particles[p];
                left =
                    particle.weights[row_component][row_nodes[node]] * particle.rotation[row_component][col_component];
                right = particle.weights[col_component][col_nodes[node]];
            }
            left_tiles[pair][lane] = left;
            right_tiles[pair][lane] = right;
            __syncwarp();
            wmma::fragment<wmma::matrix_a, support_nodes, support_nodes, particles_per_mma, double, wmma::row_major> a;
            wmma::fragment<wmma::matrix_b, support_nodes, support_nodes, particles_per_mma, double, wmma::col_major> b;
            wmma::load_matrix_sync(a, left_tiles[pair], particles_per_mma);
            wmma::load_matrix_sync(b, right_tiles[pair], particles_per_mma);
            wmma::mma_sync(product, a, b, product);
            __syncwarp();
        }
        wmma::store_matrix_sync(output_tiles[pair], product, support_nodes, wmma::mem_row_major);
        __syncwarp();
        for (int entry = lane; entry < support_nodes * support_nodes; entry += warp_size) {
            const int row = row_nodes[entry / support_nodes];
            const int col = col_nodes[entry % support_nodes];
            pair_block[row * nodes_per_component + col] += output_tiles[pair][entry];
        }
        __syncwarp();
        begin = group_end;
    }
    if (row_component == col_component && lane < nodes_per_component)
        blocks[cell].current[row_component][lane] = current;
#else
    if (blockIdx.x == 0 && threadIdx.x == 0)
        atomicExch(assembly_error, 2);
#endif
}

struct StorageView {
    const int* row_offsets;
    const int* columns;
    const int* unknowns;
    double* values;
    double* current;
    int* outside_pattern;
    Vector3I size;
    Vector3I strides;
};

__global__ void scatter_cells(const CellResponse* blocks, const Vector3I* cells, SupportLayout layout,
                              StorageView view, bool use_wmma) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ < 800
    if (use_wmma)
        return;
#endif
    __shared__ int unknown[components * nodes_per_component];
    const int lane = threadIdx.x;
    const Vector3I cell = cells[blockIdx.x];
    const CellResponse& block = blocks[blockIdx.x];
    if (lane < components * nodes_per_component) {
        const int component = lane / nodes_per_component;
        const int local = lane % nodes_per_component;
        const Vector3I node = cell + layout.offsets[component][local];
        bool stored = true;
        for (int axis = 0; axis < components; ++axis)
            stored = stored && node[axis] >= 0 && node[axis] < view.size[axis];
        unknown[lane] = -1;
        if (stored) {
            const int field_index = node.dot(view.strides) + component;
            unknown[lane] = view.unknowns[field_index];
            const double contribution = block.current[component][local];
            if (view.current != nullptr && contribution != 0.0)
                atomicAdd(view.current + field_index, contribution);
        }
    }
    __syncthreads();

    for (int entry = lane; entry < block_entries; entry += threads_per_cell) {
        const double contribution = block.matrix[entry];
        if (!(fabs(contribution) > 1e-16))
            continue;
        const int pair = entry / (nodes_per_component * nodes_per_component);
        const int row_node = entry / nodes_per_component % nodes_per_component;
        const int column_node = entry % nodes_per_component;
        const int row = unknown[pair / components * nodes_per_component + row_node];
        const int column = unknown[pair % components * nodes_per_component + column_node];
        if (row < 0 || column < 0)
            continue;
        int first = view.row_offsets[row];
        const int end = view.row_offsets[row + 1];
        int last = end;
        while (first < last) {
            const int middle = first + (last - first) / 2;
            if (view.columns[middle] < column)
                first = middle + 1;
            else
                last = middle;
        }
        if (first < end && view.columns[first] == column)
            atomicAdd(view.values + first, contribution);
        else
            atomicExch(view.outside_pattern, 1);
    }
}

__global__ void start_predictor(int count, const double* response, const char* mask, double tolerance,
                                double* predictor) {
    const std::size_t i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < count) {
        const double value = mask[i] ? response[i] : 0.0;
        predictor[i] = fabs(value) > tolerance ? value : 0.0;
    }
}

__global__ void add_fixed_operator(int count, const int* positions, const double* values, const double* response,
                                   const char* mask, double* predictor) {
    const std::size_t i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < count) {
        const int p = positions[i];
        predictor[p] = values[i] + (mask[p] ? response[p] : 0.0);
    }
}
}   // namespace

MagneticField::MagneticField(const double* values, std::size_t count, const Vector3I& strides)
    : count_(count), strides_(strides) {
    const std::size_t bytes = count * sizeof(double);
    check(cudaMalloc(&values_, bytes), "allocate CUDA magnetic field");
    const cudaError_t status = cudaMemcpy(values_, values, bytes, cudaMemcpyHostToDevice);
    if (status != cudaSuccess) {
        cudaFree(values_);
        check(status, "upload CUDA magnetic field");
    }
}

MagneticField::~MagneticField() {
    cudaFree(values_);
}

void MagneticField::upload(const double* values) {
    check(cudaMemcpy(values_, values, count_ * sizeof(double), cudaMemcpyHostToDevice), "upload CUDA magnetic field");
}

const double* MagneticField::values() const {
    return values_;
}

const Vector3I& MagneticField::strides() const {
    return strides_;
}

struct ResponseAssembly::Storage {
    Storage(const AssemblyInput& input, const SupportLayout& support_layout, bool wmma, const double* magnetic,
            const Vector3I& strides)
        : rows(input.rows),
          nonzeros(input.nonzeros),
          row_offsets(input.rows == 0 ? 0 : std::size_t(input.rows) + 1),
          columns(input.nonzeros),
          values(input.nonzeros),
          unknowns(input.storage_count),
          outside_pattern(1),
          field(magnetic, input.storage_count, strides),
          layout(support_layout),
          use_wmma(wmma),
          view{row_offsets.data(), columns.data(), unknowns.data(), values.data(), nullptr,
               outside_pattern.data(), input.storage_size, strides} {
        row_offsets.upload(input.row_offsets);
        columns.upload(input.columns);
        values.upload(input.values);
        unknowns.upload(input.unknowns);
        reset_current(input.deposit_current);
        const int zero = 0;
        outside_pattern.upload(&zero);
    }

    void reset_current(bool deposit_current) {
        view.current = nullptr;
        if (deposit_current) {
            current.reserve(unknowns.capacity());
            current.clear();
            view.current = current.data();
        }
    }

    int rows;
    int nonzeros;
    int fixed_count = 0;
    DeviceBuffer<int> row_offsets;
    DeviceBuffer<int> columns;
    DeviceBuffer<double> values;
    DeviceBuffer<int> unknowns;
    DeviceBuffer<double> current;
    DeviceBuffer<int> outside_pattern;
    DeviceBuffer<CellResponse> blocks;
    DeviceBuffer<ParticleInput> particles;
    DeviceBuffer<ParticleResponse> prepared;
    DeviceBuffer<std::size_t> offsets;
    DeviceBuffer<Vector3I> cells;
    DeviceBuffer<char> response_mask;
    DeviceBuffer<int> fixed_positions;
    DeviceBuffer<double> fixed_values;
    DeviceBuffer<double> predictor_values;
    MagneticField field;
    SupportLayout layout;
    bool use_wmma;
    StorageView view;
};

ResponseAssembly::ResponseAssembly(const AssemblyInput& input, const SupportLayout& layout, bool use_wmma,
                                   const double* magnetic, const Vector3I& strides)
    : storage_(std::make_unique<Storage>(input, layout, use_wmma, magnetic, strides)) {
    if (use_wmma) {
        int device = 0;
        cudaDeviceProp properties{};
        check(cudaGetDevice(&device), "get CUDA response device");
        check(cudaGetDeviceProperties(&properties, device), "query CUDA response device");
        if (properties.major < 8)
            throw std::runtime_error("FP64 WMMA response requires CUDA compute capability 8.0 or higher");
    }
}

ResponseAssembly::~ResponseAssembly() = default;

void ResponseAssembly::reset(const double* magnetic, bool deposit_current) {
    storage_->values.clear();
    storage_->reset_current(deposit_current);
    storage_->outside_pattern.clear();
    storage_->field.upload(magnetic);
}

void ResponseAssembly::add(const ParticleInput* particles, std::size_t particle_count, const std::size_t* offsets,
                           const Vector3I* cells, int cell_count, const ResponseScales& scales) {
    if (cell_count == 0 || particle_count == 0)
        return;
    storage_->blocks.reserve(cell_count);
    storage_->particles.reserve(particle_count);
    storage_->prepared.reserve(particle_count);
    storage_->offsets.reserve(std::size_t(cell_count) + 1);
    storage_->cells.reserve(cell_count);
    storage_->particles.upload(particles, particle_count);
    storage_->offsets.upload(offsets, std::size_t(cell_count) + 1);
    storage_->cells.upload(cells, cell_count);
    constexpr int prepare_threads = 128;
    const unsigned prepare_blocks = (particle_count + prepare_threads - 1) / prepare_threads;
    prepare_particles<<<prepare_blocks, prepare_threads>>>(storage_->particles.data(), particle_count,
                                                           storage_->field.values(), storage_->field.strides(),
                                                           storage_->layout, scales, storage_->prepared.data());
    check(cudaGetLastError(), "prepare CUDA response particles");
    if (storage_->use_wmma) {
        constexpr int wmma_threads = 32 * components * components;
        accumulate_cells_wmma<<<cell_count, wmma_threads>>>(storage_->prepared.data(), storage_->offsets.data(),
                                                            storage_->layout, storage_->blocks.data(),
                                                            storage_->outside_pattern.data());
    } else {
        accumulate_cells<<<cell_count, threads_per_cell>>>(storage_->prepared.data(), storage_->offsets.data(),
                                                           storage_->blocks.data());
    }
    check(cudaGetLastError(), "launch CUDA response");
    scatter_cells<<<cell_count, threads_per_cell>>>(storage_->blocks.data(), storage_->cells.data(), storage_->layout,
                                                    storage_->view, storage_->use_wmma);
    check(cudaGetLastError(), "scatter CUDA response");
}

void ResponseAssembly::download(double* values, double* current) {
    int outside_pattern = 0;
    storage_->outside_pattern.download(&outside_pattern);
    if (outside_pattern == 2)
        throw std::runtime_error("CUDA response binary lacks FP64 WMMA code for the selected device");
    if (outside_pattern != 0)
        throw std::runtime_error("CUDA response entry outside the fixed pattern");
    if (values != nullptr)
        storage_->values.download(values);
    if (current != nullptr && storage_->view.current != nullptr)
        storage_->current.download(current);
}

void ResponseAssembly::configure_predictor(const char* response_mask, const int* fixed_positions,
                                           const double* fixed_values, int fixed_count) {
    storage_->response_mask.reserve(storage_->nonzeros);
    storage_->response_mask.upload(response_mask);
    storage_->fixed_positions.reserve(fixed_count);
    storage_->fixed_positions.upload(fixed_positions, fixed_count);
    storage_->fixed_values.reserve(fixed_count);
    storage_->fixed_values.upload(fixed_values, fixed_count);
    storage_->predictor_values.reserve(storage_->nonzeros);
    storage_->fixed_count = fixed_count;
}

ecsim_cuda::DeviceCsr ResponseAssembly::predictor(double response_tolerance) {
    constexpr int threads = 256;
    if (storage_->nonzeros != 0) {
        const unsigned blocks = (std::size_t(storage_->nonzeros) + threads - 1) / threads;
        start_predictor<<<blocks, threads>>>(storage_->nonzeros, storage_->values.data(),
                                             storage_->response_mask.data(), response_tolerance,
                                             storage_->predictor_values.data());
        check(cudaGetLastError(), "apply CUDA predictor response mask");
    }
    if (storage_->fixed_count != 0) {
        const unsigned blocks = (std::size_t(storage_->fixed_count) + threads - 1) / threads;
        add_fixed_operator<<<blocks, threads>>>(storage_->fixed_count, storage_->fixed_positions.data(),
                                                storage_->fixed_values.data(), storage_->values.data(),
                                                storage_->response_mask.data(), storage_->predictor_values.data());
        check(cudaGetLastError(), "add CUDA predictor fixed operator");
    }
    return {storage_->rows, storage_->nonzeros, storage_->row_offsets.data(), storage_->columns.data(),
            storage_->predictor_values.data()};
}
}   // namespace ecsim_response::cuda
