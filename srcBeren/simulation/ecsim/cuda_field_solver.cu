#include "cuda_field_solver.h"

#define AMGCL_NO_BOOST
#include <thrust/transform.h>

#include <algorithm>
#include <amgcl/solver/bicgstab.hpp>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>

#include "cuda_csr_matrix.cuh"

namespace ecsim_cuda {
namespace {
template <typename T>
using Backend = amgcl::backend::cuda<T>;
template <typename T>
using Matrix = DeviceMatrix<T>;
template <typename T>
using Solver = amgcl::solver::bicgstab<Backend<T>>;

struct IdentityPreconditioner {
    template <typename T>
    void apply(const thrust::device_vector<T>& rhs, thrust::device_vector<T>& x) const {
        amgcl::backend::copy(rhs, x);
    }
};

class SparseHandle {
   public:
    SparseHandle() {
        const cusparseStatus_t status = cusparseCreate(&handle_);
        if (status != CUSPARSE_STATUS_SUCCESS)
            throw std::runtime_error(std::string("create cuSPARSE handle: ") + cusparseGetErrorString(status));
    }

    ~SparseHandle() {
        cusparseDestroy(handle_);
    }

    SparseHandle(const SparseHandle&) = delete;
    SparseHandle& operator=(const SparseHandle&) = delete;

    cusparseHandle_t get() const {
        return handle_;
    }

   private:
    cusparseHandle_t handle_ = nullptr;
};

template <typename T>
double norm(const thrust::device_vector<T>& vector) {
    return std::sqrt(amgcl::backend::inner_product(vector, vector));
}

struct ScaleResidual {
    double divisor;

    __host__ __device__ float operator()(double value) const {
        return static_cast<float>(value / divisor);
    }
};

struct AddCorrection {
    double scale;

    __host__ __device__ double operator()(double value, float correction) const {
        return value + scale * correction;
    }
};

std::size_t refine(int rows, cusparseHandle_t handle, const Matrix<double>& full, const Matrix<float>& lower,
                   const thrust::device_vector<double>& rhs, thrust::device_vector<double>& x,
                   thrust::device_vector<double>& residual, double target, std::size_t budget, double& residual_norm) {
    Solver<float>::params params;
    params.tol = 1e-2f;
    Solver<float> solver(rows, params, handle);
    thrust::device_vector<float> correction_rhs(rows);
    thrust::device_vector<float> correction(rows);
    thrust::device_vector<double> candidate(rows);

    std::size_t used = 0;
    while (used < budget && residual_norm > target) {
        const double previous_norm = residual_norm;
        thrust::transform(residual.begin(), residual.end(), correction_rhs.begin(), ScaleResidual{previous_norm});
        amgcl::backend::clear(correction);
        solver.prm.maxiter = budget - used;
        std::tuple<std::size_t, float> result;
        try {
            result = solver(lower, IdentityPreconditioner{}, correction_rhs, correction);
        } catch (const std::runtime_error& error) {
            const std::string message(error.what());
            if (message == "Zero rho in BiCGStab" || message == "Zero omega in BiCGStab")
                break;
            throw;
        }
        used += std::get<0>(result);
        if (std::get<0>(result) == 0 || !std::isfinite(std::get<1>(result)))
            break;
        thrust::transform(x.begin(), x.end(), correction.begin(), candidate.begin(), AddCorrection{previous_norm});
        amgcl::backend::residual(rhs, full, candidate, residual);
        const double candidate_norm = norm(residual);
        if (!std::isfinite(candidate_norm) || candidate_norm >= previous_norm)
            break;
        x.swap(candidate);
        residual_norm = candidate_norm;
        if (candidate_norm > 0.5 * previous_norm)
            break;
    }
    return used;
}
}   // namespace

struct FieldSolver::Storage {
    Storage(const DeviceCsr& csr, bool mixed_precision, bool device_backed)
        : rows(csr.rows), nonzeros(csr.nonzeros), b(rows), x(rows), residual(rows) {
        const int* row_offsets = csr.offsets;
        const int* column_indices = csr.columns;
        device_values = csr.values;
        if (!device_backed) {
            offsets.reserve(std::size_t(rows) + 1);
            columns.reserve(nonzeros);
            values.reserve(nonzeros);
            offsets.upload(csr.offsets);
            columns.upload(csr.columns);
            values.upload(csr.values);
            row_offsets = offsets.data();
            column_indices = columns.data();
            device_values = values.data();
        }
        full =
            std::make_unique<Matrix<double>>(rows, nonzeros, row_offsets, column_indices, device_values, sparse.get());
        if (mixed_precision) {
            lower_values.reserve(nonzeros);
            lower = std::make_unique<Matrix<float>>(rows, nonzeros, row_offsets, column_indices, lower_values.data(),
                                                    sparse.get());
            refresh();
        }
    }

    void refresh() {
        if (lower && nonzeros != 0) {
            const thrust::device_ptr<const double> first(device_values);
            const thrust::device_ptr<float> output(lower_values.data());
            thrust::copy(first, first + nonzeros, output);
        }
    }

    int rows;
    int nonzeros;
    SparseHandle sparse;
    DeviceBuffer<int> offsets;
    DeviceBuffer<int> columns;
    DeviceBuffer<double> values;
    DeviceBuffer<float> lower_values;
    const double* device_values = nullptr;
    std::unique_ptr<Matrix<double>> full;
    std::unique_ptr<Matrix<float>> lower;
    thrust::device_vector<double> b;
    thrust::device_vector<double> x;
    thrust::device_vector<double> residual;
};

FieldSolver::FieldSolver(int rows, const int* offsets, const int* columns, const double* values, bool mixed_precision) {
    if (rows > 0) {
        const DeviceCsr host_view{rows, offsets[rows], offsets, columns, values};
        storage_ = std::make_unique<Storage>(host_view, mixed_precision, false);
    }
}

FieldSolver::FieldSolver(const DeviceCsr& matrix, bool mixed_precision) {
    if (matrix.rows > 0)
        storage_ = std::make_unique<Storage>(matrix, mixed_precision, true);
}

FieldSolver::~FieldSolver() = default;

void FieldSolver::update_device_values() {
    if (storage_)
        storage_->refresh();
}

void FieldSolver::multiply_device(const double* input, double* output) {
    if (!storage_)
        return;
    const thrust::device_ptr<const double> first(input);
    thrust::copy(first, first + storage_->rows, storage_->b.begin());
    storage_->full->spmv(1.0, storage_->b, 0.0, storage_->x);
    thrust::copy(storage_->x.begin(), storage_->x.end(), thrust::device_ptr<double>(output));
}

double FieldSolver::solve(const double* rhs, double* solution, unsigned max_iterations, double tolerance) {
    return solve_impl(rhs, solution, max_iterations, tolerance, false);
}

double FieldSolver::solve_device(const double* rhs, double* solution, unsigned max_iterations, double tolerance) {
    return solve_impl(rhs, solution, max_iterations, tolerance, true);
}

double FieldSolver::solve_impl(const double* rhs, double* solution, unsigned max_iterations, double tolerance,
                               bool device) {
    if (!storage_)
        return 0.0;
    const int rows = storage_->rows;
    const Matrix<double>& full = *storage_->full;
    const cusparseHandle_t sparse = storage_->sparse.get();
    thrust::device_vector<double>& b = storage_->b;
    thrust::device_vector<double>& x = storage_->x;
    thrust::device_vector<double>& residual = storage_->residual;
    if (device) {
        const thrust::device_ptr<const double> device_rhs(rhs), device_solution(solution);
        thrust::copy(device_rhs, device_rhs + rows, b.begin());
        thrust::copy(device_solution, device_solution + rows, x.begin());
    } else {
        thrust::copy(rhs, rhs + rows, b.begin());
        thrust::copy(solution, solution + rows, x.begin());
    }
    const double rhs_norm = norm(b);
    if (!std::isfinite(rhs_norm))
        throw std::runtime_error("CUDA field solver right-hand side has a nonfinite norm");
    if (rhs_norm == 0.0) {
        if (device)
            check(cudaMemset(solution, 0, std::size_t(rows) * sizeof(double)), "clear CUDA field solution");
        else
            std::fill_n(solution, rows, 0.0);
        return 0.0;
    }

    // AMGCL treats exceptionally small right-hand sides as zero. Scale the
    // system before handing it to the library and undo the scaling on return.
    const bool scaled = rhs_norm < 2.0 * std::numeric_limits<double>::epsilon();
    if (scaled) {
        amgcl::backend::axpby(1.0 / rhs_norm, b, 0.0, b);
        amgcl::backend::axpby(1.0 / rhs_norm, x, 0.0, x);
    }
    const double working_norm = scaled ? 1.0 : rhs_norm;
    const double target = tolerance * working_norm;
    amgcl::backend::residual(b, full, x, residual);
    double residual_norm = norm(residual);
    std::size_t used = 0;
    if (storage_->lower && std::isfinite(residual_norm) && residual_norm > target) {
        // Reserve part of the iteration budget for a full-precision solve if
        // FP32 cannot resolve the system.
        used = refine(rows, sparse, full, *storage_->lower, b, x, residual, target, max_iterations / 2, residual_norm);
    }
    if (std::isfinite(residual_norm) && residual_norm > target && used < max_iterations) {
        Solver<double>::params params;
        params.maxiter = max_iterations - used;
        params.tol = 0.5 * tolerance;
        const Solver<double> solver(rows, params, sparse);
        const std::tuple<std::size_t, double> result = solver(full, IdentityPreconditioner{}, b, x);
        used += std::get<0>(result);
        amgcl::backend::residual(b, full, x, residual);
        residual_norm = norm(residual);
    }
    if (!std::isfinite(residual_norm) || residual_norm > target)
        throw std::runtime_error("CUDA field solver failed after " + std::to_string(used) +
                                 " iterations"
                                 " (relative residual " +
                                 std::to_string(residual_norm / working_norm) + ")");
    if (scaled)
        amgcl::backend::axpby(rhs_norm, x, 0.0, x);
    if (device)
        thrust::copy(x.begin(), x.end(), thrust::device_ptr<double>(solution));
    else
        thrust::copy(x.begin(), x.end(), solution);
    return scaled ? residual_norm * rhs_norm : residual_norm;
}
}   // namespace ecsim_cuda
