#pragma once

#include <cmath>
#include <cub/block/block_reduce.cuh>

#include "cuda_compact_yee.cuh"
#include "include/config.h"

namespace ecsim_cuda {

// For eigenvalues in [1, upper], the residual starting at x = 0 is
// bounded by 1 / T_degree((upper + 1)/(upper - 1)), relative to the RHS.
struct ChebyshevSchedule {
    double center = 1.0, radius = 0.0;
    int degree = 0;
};

inline ChebyshevSchedule periodic_corrector_schedule(double dt, const Vector3R& spacing) {
    double radius = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        const double ratio = dt / spacing[axis];
        radius += 0.5 * ratio * ratio;
    }
    const double center = 1.0 + radius;
    const double degree =
        radius == 0.0 ? 1.0 : std::ceil(std::acosh(4.0 / SLE_SOLVER_TOLERANCE) / std::acosh(1.0 + 1.0 / radius));
    // Keep the existing Krylov path when the spectral interval is wide.
    return {center, radius, degree <= 64 ? static_cast<int>(degree) : 0};
}

__global__ void apply_periodic_corrector(int rows, CompactYeeOperator op, const double* input, double* output) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row < rows)
        output[row] = op.apply(row, input);
}

__global__ void start_chebyshev(int rows, const double* rhs, double inverse_center, double* first) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row < rows)
        first[row] = inverse_center * rhs[row];
}

__global__ void chebyshev_iteration(int rows, CompactYeeOperator op, const double* rhs, const double* current,
                                    double alpha, double beta, double* previous) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row < rows) {
        const double value = current[row];
        const double extrapolation = beta == 0.0 ? 0.0 : beta * (value - previous[row]);
        previous[row] = value + extrapolation + alpha * (rhs[row] - op.apply(row, current));
    }
}

struct CorrectorNorms {
    double rhs_square;
    double error_square;

    __device__ CorrectorNorms operator+(const CorrectorNorms& other) const {
        return {rhs_square + other.rhs_square, error_square + other.error_square};
    }
};

template <int Threads>
__global__ void periodic_corrector_residual(int rows, CompactYeeOperator op, const double* rhs, const double* values,
                                            CorrectorNorms* result) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    CorrectorNorms norms{};
    if (row < rows) {
        const double residual = rhs[row] - op.apply(row, values);
        norms = {rhs[row] * rhs[row], residual * residual};
    }
    __shared__ typename cub::BlockReduce<CorrectorNorms, Threads>::TempStorage scratch;
    const CorrectorNorms block = cub::BlockReduce<CorrectorNorms, Threads>(scratch).Sum(norms);
    if (threadIdx.x == 0) {
        atomicAdd(&result->rhs_square, block.rhs_square);
        atomicAdd(&result->error_square, block.error_square);
    }
}
}   // namespace ecsim_cuda
