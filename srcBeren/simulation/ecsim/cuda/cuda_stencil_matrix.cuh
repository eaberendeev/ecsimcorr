#pragma once

#include <cuda_bf16.h>

#include "cuda_compact_yee.cuh"
#include "cuda_field_solver.h"
#include "cuda_memory.cuh"

namespace ecsim_cuda {
inline constexpr int spmv_threads = 256;

namespace bicgstab {
enum class Status { active, converged, breakdown };
}  // namespace bicgstab

// Block sums of first . y and second . y for the solver: one pair per block,
// cutting the single-block reducer traffic by 8x compared to 128-thread per-warp outputs.
template <typename T>
struct DotPartials {
    const T* first;
    const T* second;
    T* sums;
    const bicgstab::Status* status = nullptr;

    __device__ bool active() const {
        return status == nullptr || *status == bicgstab::Status::active;
    }
};

inline constexpr int spmv_warps = spmv_threads / 32;

template <typename T>
__device__ void store_partials(const DotPartials<T>& dots, int row, int rows, T value) {
    __shared__ T warp_first[spmv_warps];
    __shared__ T warp_second[spmv_warps];
    const bool active = row < rows;
    T first = active ? dots.first[row] * value : T(0);
    T second = active && dots.second != nullptr ? dots.second[row] * value : T(0);
    for (int distance = 16; distance > 0; distance /= 2) {
        first += __shfl_down_sync(0xffffffffu, first, distance);
        second += __shfl_down_sync(0xffffffffu, second, distance);
    }
    const int lane = threadIdx.x % 32;
    const int warp = threadIdx.x / 32;
    if (lane == 0) {
        warp_first[warp] = first;
        warp_second[warp] = second;
    }
    __syncthreads();
    if (warp == 0) {
        T bf = lane < spmv_warps ? warp_first[lane] : T(0);
        T bs = lane < spmv_warps ? warp_second[lane] : T(0);
        for (int distance = spmv_warps / 2; distance > 0; distance /= 2) {
            bf += __shfl_down_sync(0xffffffffu, bf, distance);
            bs += __shfl_down_sync(0xffffffffu, bs, distance);
        }
        if (lane == 0) {
            dots.sums[2 * blockIdx.x] = bf;
            dots.sums[2 * blockIdx.x + 1] = bs;
        }
    }
}

template <typename T, bool Dots>
__global__ void __launch_bounds__(spmv_threads)
    expand_padded_field(int padded_count, const int* __restrict__ padded_to_unknown, const T* __restrict__ x,
                        T* __restrict__ x_padded, const bicgstab::Status* status) {
    if constexpr (Dots)
        if (status != nullptr && *status != bicgstab::Status::active)
            return;
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index < padded_count) {
        const int unknown = padded_to_unknown[index];
        x_padded[index] = unknown >= 0 ? __ldg(x + unknown) : T(0);
    }
}

template <typename T, typename Coefficient>
__device__ inline T load_coeff(const Coefficient* __restrict__ values, std::size_t index) {
    if constexpr (std::is_same_v<Coefficient, __nv_bfloat16>)
        return static_cast<T>(__bfloat162float(values[index]));
    else
        return static_cast<T>(values[index]);
}

// One thread per row: every slot load is coalesced over the warp and the regular
// neighbor offsets come from shared memory. When Padded is true, implicit rows index
// x_padded[row_to_padded[row] + offsets[s]], removing explicit_columns on cylinders/open domains.
template <typename T, bool Dots, typename Coefficient = T, bool Fixed = false, bool Padded = false>
__global__ void __launch_bounds__(spmv_threads)
    stencil_spmv(DeviceStencilPattern pattern, const Coefficient* __restrict__ values, const T* __restrict__ x,
                 const T* __restrict__ x_padded, T alpha, T beta, T* __restrict__ y, DotPartials<T> dots,
                 CompactYeeOperator fixed) {
    if constexpr (Dots)
        if (!dots.active())
            return;
    __shared__ int delta[3][response_stencil_slots];
    for (int i = threadIdx.x; i < 3 * response_stencil_slots; i += blockDim.x)
        (&delta[0][0])[i] = (&pattern.columns_by_component->delta[0][0])[i];
    __syncthreads();
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    T result = 0;
    if (row < pattern.rows) {
        const int layout = pattern.row_layout[row];
        const int response_row = pattern.response_row_index == nullptr ? row : pattern.response_row_index[row];
        const std::size_t response_rows = pattern.response_row_index == nullptr ? pattern.rows : pattern.response_rows;
        T sum = 0;
        if (response_row >= 0) {
            const Coefficient* __restrict__ col_ptr = values + response_row;
            if (layout < 0) {
                const int* offsets = delta[-layout - 1];
                const int base = Padded ? pattern.row_to_padded[row] : row;
                const T* __restrict__ source = Padded ? x_padded : x;
#pragma unroll 8
                for (int s = 0; s < response_stencil_slots; ++s) {
                    sum += load_coeff<T>(col_ptr, 0) * __ldg(source + base + offsets[s]);
                    col_ptr += response_rows;
                }
            } else {
                const std::size_t explicit_rows = pattern.explicit_rows;
                const int* __restrict__ explicit_ptr = pattern.explicit_columns + layout;
                for (int s = 0; s < response_stencil_slots; ++s) {
                    const int column = explicit_ptr[0];
                    if (column >= 0)
                        sum += load_coeff<T>(col_ptr, 0) * __ldg(x + column);
                    col_ptr += response_rows;
                    explicit_ptr += explicit_rows;
                }
            }
        }
        if constexpr (Fixed)
            sum += static_cast<T>(fixed.apply(row, x));
        result = beta == T(0) ? alpha * sum : alpha * sum + beta * y[row];
        y[row] = result;
    }
    if constexpr (Dots)
        store_partials(dots, row, pattern.rows, result);
}

template <typename T, bool Dots>
__global__ void __launch_bounds__(spmv_threads)
    csr_spmv(int rows, const int* __restrict__ offsets, const int* __restrict__ columns, const T* __restrict__ values,
             const T* __restrict__ x, T* __restrict__ y, DotPartials<T> dots) {
    if constexpr (Dots)
        if (!dots.active())
            return;
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    T result = 0;
    if (row < rows) {
        for (int p = offsets[row]; p < offsets[row + 1]; ++p) result += values[p] * __ldg(x + columns[p]);
        y[row] = result;
    }
    if constexpr (Dots)
        store_partials(dots, row, rows, result);
}

template <typename T, bool Dots>
__global__ void __launch_bounds__(spmv_threads)
    yee_spmv(int rows, CompactYeeOperator matrix, const T* __restrict__ x, T alpha, T beta, T* __restrict__ y,
             DotPartials<T> dots) {
    if constexpr (Dots)
        if (!dots.active())
            return;
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    T result = 0;
    if (row < rows) {
        const T value = static_cast<T>(matrix.apply(row, x));
        result = beta == T(0) ? alpha * value : alpha * value + beta * y[row];
        y[row] = result;
    }
    if constexpr (Dots)
        store_partials(dots, row, rows, result);
}

inline unsigned spmv_blocks(int rows) {
    return (std::size_t(rows) + spmv_threads - 1) / spmv_threads;
}

template <typename T, bool Dots, typename Coefficient, bool Fixed>
void launch_stencil_spmv(DeviceStencilPattern pattern, const Coefficient* values, const T* x, T* x_padded,
                         const CompactYeeOperator& fixed, T alpha, T beta, T* y, DotPartials<T> dots,
                         cudaStream_t stream) {
    const unsigned blocks = spmv_blocks(pattern.rows);
    if (pattern.padded_count != 0 && x_padded != nullptr) {
        expand_padded_field<T, Dots><<<spmv_blocks(pattern.padded_count), spmv_threads, 0, stream>>>(
            pattern.padded_count, pattern.padded_to_unknown, x, x_padded, dots.status);
        stencil_spmv<T, Dots, Coefficient, Fixed, true><<<blocks, spmv_threads, 0, stream>>>(
            pattern, values, x, x_padded, alpha, beta, y, dots, fixed);
    } else {
        stencil_spmv<T, Dots, Coefficient, Fixed, false><<<blocks, spmv_threads, 0, stream>>>(
            pattern, values, x, nullptr, alpha, beta, y, dots, fixed);
    }
}

template <typename T, bool Dots>
void apply_stencil_matrix(DeviceStencilPattern pattern, const T* values, const float* response,
                          const __nv_bfloat16* response_bf16, const CompactYeeOperator& fixed, T alpha, const T* x,
                          T* x_padded, T beta, T* y, DotPartials<T> dots, cudaStream_t stream) {
    if (response_bf16 != nullptr) {
        if (fixed.owner == nullptr)
            launch_stencil_spmv<T, Dots, __nv_bfloat16, false>(pattern, response_bf16, x, x_padded, {}, alpha, beta, y,
                                                               dots, stream);
        else
            launch_stencil_spmv<T, Dots, __nv_bfloat16, true>(pattern, response_bf16, x, x_padded, fixed, alpha, beta,
                                                              y, dots, stream);
    } else if (response == nullptr) {
        launch_stencil_spmv<T, Dots, T, false>(pattern, values, x, x_padded, {}, alpha, beta, y, dots, stream);
    } else if (fixed.owner == nullptr) {
        launch_stencil_spmv<T, Dots, float, false>(pattern, response, x, x_padded, {}, alpha, beta, y, dots, stream);
    } else {
        launch_stencil_spmv<T, Dots, float, true>(pattern, response, x, x_padded, fixed, alpha, beta, y, dots, stream);
    }
    check(cudaGetLastError(), "apply CUDA response stencil");
}
template <typename T>
__device__ inline T safe_reciprocal(double diag) {
    const double abs_diag = fabs(diag);
    return abs_diag > 1e-30 && isfinite(diag) ? static_cast<T>(1.0 / diag) : T(1);
}

template <typename T, typename Coefficient, bool Fixed>
__global__ void __launch_bounds__(spmv_threads)
    extract_stencil_inv_diag(DeviceStencilPattern pattern, const Coefficient* __restrict__ values,
                             CompactYeeOperator fixed, T* __restrict__ inv_diag) {
    __shared__ int diag_slot[3];
    if (threadIdx.x < 3) {
        int found = -1;
        for (int s = 0; s < response_stencil_slots; ++s) {
            if (pattern.columns_by_component->delta[threadIdx.x][s] == 0) {
                found = s;
                break;
            }
        }
        diag_slot[threadIdx.x] = found;
    }
    __syncthreads();
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= pattern.rows)
        return;
    double diag = Fixed ? fixed.diagonal(row) : 0.0;
    const int response_row = pattern.response_row_index == nullptr ? row : pattern.response_row_index[row];
    if (response_row >= 0) {
        const std::size_t response_rows = pattern.response_row_index == nullptr ? pattern.rows : pattern.response_rows;
        const int layout = pattern.row_layout[row];
        if (layout < 0) {
            const int slot = diag_slot[-layout - 1];
            if (slot >= 0)
                diag += load_coeff<double>(values, std::size_t(slot) * response_rows + response_row);
        } else {
            const std::size_t explicit_rows = pattern.explicit_rows;
            for (int s = 0; s < response_stencil_slots; ++s) {
                if (pattern.explicit_columns[std::size_t(s) * explicit_rows + layout] == row) {
                    diag += load_coeff<double>(values, std::size_t(s) * response_rows + response_row);
                    break;
                }
            }
        }
    }
    inv_diag[row] = safe_reciprocal<T>(diag);
}

template <typename T>
__global__ void __launch_bounds__(spmv_threads)
    extract_yee_inv_diag(int rows, CompactYeeOperator fixed, T* __restrict__ inv_diag) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row < rows)
        inv_diag[row] = safe_reciprocal<T>(fixed.diagonal(row));
}

template <typename T>
__global__ void __launch_bounds__(spmv_threads)
    extract_csr_inv_diag(int rows, const int* __restrict__ offsets, const int* __restrict__ columns,
                         const T* __restrict__ values, T* __restrict__ inv_diag) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= rows)
        return;
    double diag = 0.0;
    for (int p = offsets[row]; p < offsets[row + 1]; ++p) {
        if (columns[p] == row) {
            diag = static_cast<double>(values[p]);
            break;
        }
    }
    inv_diag[row] = safe_reciprocal<T>(diag);
}

template <typename T>
void launch_extract_stencil_inv_diag(DeviceStencilPattern pattern, const T* values, const float* response,
                                     const __nv_bfloat16* response_bf16, const CompactYeeOperator& fixed,
                                     T* inv_diag, cudaStream_t stream) {
    const unsigned blocks = spmv_blocks(pattern.rows);
    if (response_bf16 != nullptr) {
        if (fixed.owner == nullptr)
            extract_stencil_inv_diag<T, __nv_bfloat16, false><<<blocks, spmv_threads, 0, stream>>>(
                pattern, response_bf16, {}, inv_diag);
        else
            extract_stencil_inv_diag<T, __nv_bfloat16, true><<<blocks, spmv_threads, 0, stream>>>(
                pattern, response_bf16, fixed, inv_diag);
    } else if (response == nullptr) {
        extract_stencil_inv_diag<T, T, false><<<blocks, spmv_threads, 0, stream>>>(pattern, values, {}, inv_diag);
    } else if (fixed.owner == nullptr) {
        extract_stencil_inv_diag<T, float, false><<<blocks, spmv_threads, 0, stream>>>(pattern, response, {}, inv_diag);
    } else {
        extract_stencil_inv_diag<T, float, true><<<blocks, spmv_threads, 0, stream>>>(pattern, response, fixed,
                                                                                      inv_diag);
    }
    check(cudaGetLastError(), "extract CUDA response stencil inverse diagonal");
}
}   // namespace ecsim_cuda
