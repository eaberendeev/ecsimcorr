#pragma once

#include "cuda_field_solver.h"
#include "cuda_memory.cuh"

namespace ecsim_cuda {
inline constexpr int spmv_threads = 128;

// Warp sums of first . y and second . y for the solver; one pair per warp, so rows
// of unequal cost never wait for each other at a block barrier.
template <typename T>
struct DotPartials {
    const T* first;
    const T* second;
    T* sums;
};

inline constexpr int spmv_warps = spmv_threads / 32;

template <typename T>
__device__ void store_partials(const DotPartials<T>& dots, int row, int rows, T value) {
    const bool active = row < rows;
    T first = active ? dots.first[row] * value : T(0);
    T second = active && dots.second != nullptr ? dots.second[row] * value : T(0);
    for (int distance = 16; distance > 0; distance /= 2) {
        first += __shfl_down_sync(0xffffffffu, first, distance);
        second += __shfl_down_sync(0xffffffffu, second, distance);
    }
    if (threadIdx.x % 32 == 0) {
        const int warp = blockIdx.x * spmv_warps + threadIdx.x / 32;
        dots.sums[2 * warp] = first;
        dots.sums[2 * warp + 1] = second;
    }
}

// One thread per row: every slot load is coalesced over the warp and the regular
// neighbor offsets come from shared memory.
template <typename T, bool Dots>
__global__ void __launch_bounds__(spmv_threads) stencil_spmv(DeviceStencilPattern pattern, const T* values,
                                                             const T* x, T alpha, T beta, T* y, DotPartials<T> dots) {
    __shared__ int delta[3][response_stencil_slots];
    for (int i = threadIdx.x; i < 3 * response_stencil_slots; i += blockDim.x)
        (&delta[0][0])[i] = (&pattern.columns_by_component->delta[0][0])[i];
    __syncthreads();
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    T result = 0;
    if (row < pattern.rows) {
        const int layout = pattern.row_layout[row];
        const std::size_t rows = pattern.rows;
        T sum = 0;
        if (layout < 0) {
            const int* offsets = delta[-layout - 1];
#pragma unroll 8
            for (int s = 0; s < response_stencil_slots; ++s)
                sum += values[s * rows + row] * x[row + offsets[s]];
        } else {
            const std::size_t explicit_rows = pattern.explicit_rows;
            for (int s = 0; s < response_stencil_slots; ++s) {
                const int column = pattern.explicit_columns[s * explicit_rows + layout];
                if (column >= 0)
                    sum += values[s * rows + row] * x[column];
            }
        }
        result = beta == T(0) ? alpha * sum : alpha * sum + beta * y[row];
        y[row] = result;
    }
    if constexpr (Dots)
        store_partials(dots, row, pattern.rows, result);
}

template <typename T, bool Dots>
__global__ void __launch_bounds__(spmv_threads) csr_spmv(int rows, const int* offsets, const int* columns,
                                                         const T* values, const T* x, T* y, DotPartials<T> dots) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    T result = 0;
    if (row < rows) {
        for (int p = offsets[row]; p < offsets[row + 1]; ++p) result += values[p] * x[columns[p]];
        y[row] = result;
    }
    if constexpr (Dots)
        store_partials(dots, row, rows, result);
}

inline unsigned spmv_blocks(int rows) {
    return (std::size_t(rows) + spmv_threads - 1) / spmv_threads;
}

template <typename T>
void apply_stencil_matrix(DeviceStencilPattern pattern, const T* values, T alpha, const T* x, T beta, T* y,
                          cudaStream_t stream) {
    stencil_spmv<T, false><<<spmv_blocks(pattern.rows), spmv_threads, 0, stream>>>(pattern, values, x, alpha, beta, y,
                                                                                    DotPartials<T>{});
    check(cudaGetLastError(), "apply CUDA response stencil");
}
}   // namespace ecsim_cuda
