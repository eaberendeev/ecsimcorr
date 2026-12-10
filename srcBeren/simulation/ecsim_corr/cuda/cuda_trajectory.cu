#include <cuda_runtime.h>

#include <algorithm>
#include <stdexcept>
#include <string>

#include "include/config.h"
#include "cuda_trajectory_kernel.h"

namespace ecsim_cuda {
namespace {
constexpr int entries_per_segment = trajectory_nodes * trajectory_nodes * trajectory_nodes * 3;

void check(cudaError_t status, const char* operation) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}

__device__ int wrap_periodic_node(int node, int size, int period) {
    if (period <= 0 || (node >= 0 && node < size))
        return node;
    int offset = (node - GHOST_CELLS) % period;
    if (offset < 0)
        offset += period;
    return GHOST_CELLS + offset;
}

__global__ void deposit_segments(const CurrentSegment* segments, Vector3I size, Vector3I strides, Vector3I periods,
                                 Vector3R scale, double* current) {
    const CurrentSegment& segment = segments[blockIdx.x];
    const int entry = threadIdx.x / 3;
    const int component = threadIdx.x % 3;
    const Vector3I local(entry / (trajectory_nodes * trajectory_nodes), entry / trajectory_nodes % trajectory_nodes,
                         entry % trajectory_nodes);
    if (local[component] == trajectory_nodes - 1)
        return;
    Vector3I node = segment.storage_origin + local;
    for (int axis = 0; axis < 3; ++axis) {
        node[axis] = wrap_periodic_node(node[axis], size[axis], periods[axis]);
        if (node[axis] < 0 || node[axis] >= size[axis])
            return;
    }

    const int a = (component + 1) % 3, b = (component + 2) % 3;
    const double start_a = segment.start[a][local[a]], start_b = segment.start[b][local[b]];
    const double end_a = segment.end[a][local[a]], end_b = segment.end[b][local[b]];
    const double transverse = end_a * (2.0 * end_b + start_b) + start_a * (2.0 * start_b + end_b);
    double value = 0.0;
    for (int i = 0; i <= local[component]; ++i)
        value -= scale[component] * (segment.end[component][i] - segment.start[component][i]) * transverse;
    if (value != 0.0)
        atomicAdd(current + strides.dot(node) + component, value);
}
}   // namespace

TrajectoryCurrent::TrajectoryCurrent(const Vector3I& size, const Vector3I& strides, const Vector3I& periods,
                                     const Vector3R& scale, const double* current, std::size_t count)
    : size_(size), strides_(strides), periods_(periods), scale_(scale), count_(count) {
    check(cudaMalloc(&current_, count * sizeof(double)), "allocate CUDA trajectory current");
    const cudaError_t status = cudaMemcpy(current_, current, count * sizeof(double), cudaMemcpyHostToDevice);
    if (status != cudaSuccess) {
        cudaFree(current_);
        check(status, "upload CUDA trajectory current");
    }
}

TrajectoryCurrent::~TrajectoryCurrent() {
    cudaFree(segments_);
    cudaFree(current_);
}

void TrajectoryCurrent::add(const CurrentSegment* segments, std::size_t count) {
    if (count == 0)
        return;
    if (count > capacity_) {
        const std::size_t capacity = std::max(count, 2 * capacity_);
        CurrentSegment* storage = nullptr;
        check(cudaMalloc(&storage, capacity * sizeof(CurrentSegment)), "allocate CUDA trajectory segments");
        cudaFree(segments_);
        segments_ = storage;
        capacity_ = capacity;
    }
    check(cudaMemcpy(segments_, segments, count * sizeof(CurrentSegment), cudaMemcpyHostToDevice),
          "upload CUDA trajectory segments");
    deposit_segments<<<static_cast<unsigned>(count), entries_per_segment>>>(segments_, size_, strides_, periods_,
                                                                            scale_, current_);
    check(cudaGetLastError(), "deposit CUDA trajectory segments");
}

void TrajectoryCurrent::download(double* current) {
    check(cudaMemcpy(current, current_, count_ * sizeof(double), cudaMemcpyDeviceToHost),
          "download CUDA trajectory current");
}
}   // namespace ecsim_cuda
