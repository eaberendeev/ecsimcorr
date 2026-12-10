#include "cuda_field_solver.h"

#define AMGCL_NO_BOOST
#include <cub/device/device_reduce.cuh>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/transform_iterator.h>
#include <thrust/transform.h>

#include <algorithm>
#include <amgcl/solver/bicgstab.hpp>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "cuda_bicgstab.cuh"
#include "runtime/env_options.h"

namespace ecsim_cuda {
namespace {
template <typename T>
using Backend = amgcl::backend::cuda<T>;
template <typename T>
using Matrix = DeviceMatrix<T>;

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
struct MultiplyElements {
    const T* left;
    const T* right;

    __host__ __device__ T operator()(int index) const {
        return left[index] * right[index];
    }
};

template <typename T>
class DotProduct {
   public:
    explicit DotProduct(int rows) : rows_(rows), result_(1) {
        std::size_t bytes = 0;
        reduce(nullptr, bytes, nullptr, nullptr);
        scratch_.reserve(bytes);
    }

    T operator()(const thrust::device_vector<T>& left, const thrust::device_vector<T>& right) const {
        std::size_t bytes = scratch_.capacity();
        reduce(scratch_.data(), bytes, thrust::raw_pointer_cast(left.data()), thrust::raw_pointer_cast(right.data()));
        T result;
        result_.download(&result);
        return result;
    }

    T norm(const thrust::device_vector<T>& vector) const {
        return std::sqrt((*this)(vector, vector));
    }

   private:
    void reduce(void* scratch, std::size_t& bytes, const T* left, const T* right) const {
        using Inputs = thrust::transform_iterator<MultiplyElements<T>, thrust::counting_iterator<int>>;
        const Inputs products(thrust::counting_iterator<int>(0), MultiplyElements<T>{left, right});
        check(cub::DeviceReduce::Sum(scratch, bytes, products, result_.data(), rows_), "reduce CUDA dot product");
    }

    int rows_;
    DeviceBuffer<T> result_;
    DeviceBuffer<unsigned char> scratch_;
};

template <typename T>
using Solver = amgcl::solver::bicgstab<Backend<T>, std::reference_wrapper<const DotProduct<T>>>;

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

constexpr int vector_threads = 256;

unsigned vector_blocks(std::size_t size) {
    return (size + vector_threads - 1) / vector_threads;
}

__global__ void prepare_refinement(int rows, const double* residual, double divisor, float* rhs, float* correction) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row < rows) {
        rhs[row] = static_cast<float>(residual[row] / divisor);
        correction[row] = 0.0f;
    }
}

__global__ void apply_refinement(int rows, const double* x, const float* correction, double scale, double* candidate) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row < rows)
        candidate[row] = x[row] + scale * correction[row];
}

__global__ void cast_matrix_values(std::size_t nonzeros, const double* input, float* output) {
    const std::size_t index = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (index < nonzeros)
        output[index] = static_cast<float>(input[index]);
}

__global__ void cast_matrix_bf16(std::size_t nonzeros, const float* input, __nv_bfloat16* output) {
    const std::size_t index = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (index < nonzeros)
        output[index] = __float2bfloat16(input[index]);
}

void residual_async(const Matrix<double>& matrix, const thrust::device_vector<double>& rhs,
                    const thrust::device_vector<double>& x, thrust::device_vector<double>& residual) {
    double* output = thrust::raw_pointer_cast(residual.data());
    check(cudaMemcpyAsync(output, thrust::raw_pointer_cast(rhs.data()), rhs.size() * sizeof(double),
                          cudaMemcpyDeviceToDevice), "copy CUDA field RHS for residual");
    matrix.spmv(-1.0, thrust::raw_pointer_cast(x.data()), 1.0, output);
}

struct RefinementWorkspace {
    RefinementWorkspace(int rows, cusparseHandle_t handle, bool batched, const float* inv_diag)
        : dot(rows), correction_rhs(rows), correction(rows), candidate(rows) {
        if (batched)
            device_solver = std::make_unique<bicgstab::DeviceIteration<float>>(rows, inv_diag);
        else {
            solver = std::make_unique<Solver<float>>(rows, Solver<float>::params{}, handle, std::cref(dot));
            solver->prm.tol = 1e-2f;
        }
    }

    DotProduct<float> dot;
    std::unique_ptr<Solver<float>> solver;
    std::unique_ptr<bicgstab::DeviceIteration<float>> device_solver;
    thrust::device_vector<float> correction_rhs;
    thrust::device_vector<float> correction;
    thrust::device_vector<double> candidate;
};

float refinement_inner_floor(bool bf16_lower) {
    if (bf16_lower)
        return 1e-2f;
    const char* raw = std::getenv("BEREN_CUDA_REFINEMENT_TOL");
    if (raw == nullptr || raw[0] == '\0')
        return 1e-2f;
    char* end = nullptr;
    const double parsed = std::strtod(raw, &end);
    if (end == raw || *end != '\0' || !std::isfinite(parsed) || parsed <= 0.0)
        throw std::invalid_argument(std::string("Environment variable BEREN_CUDA_REFINEMENT_TOL must be positive, got \"") +
                                    raw + "\"");
    return static_cast<float>(parsed);
}

std::size_t refine(RefinementWorkspace& workspace, const Matrix<double>& full, const Matrix<float>& lower,
                   const DotProduct<double>& dot, const thrust::device_vector<double>& rhs, thrust::device_vector<double>& x,
                   thrust::device_vector<double>& residual, double target, std::size_t budget, double& residual_norm,
                   bool asynchronous, bool bf16_lower) {
    std::size_t used = 0;
    const int rows = static_cast<int>(rhs.size());
    const float inner_floor = refinement_inner_floor(bf16_lower);
    while (used < budget && residual_norm > target) {
        const double previous_norm = residual_norm;
        if (asynchronous) {
            prepare_refinement<<<vector_blocks(rows), vector_threads>>>(rows, thrust::raw_pointer_cast(residual.data()),
                previous_norm, thrust::raw_pointer_cast(workspace.correction_rhs.data()),
                thrust::raw_pointer_cast(workspace.correction.data()));
            check(cudaGetLastError(), "prepare CUDA field refinement");
        } else {
            thrust::transform(residual.begin(), residual.end(), workspace.correction_rhs.begin(),
                              ScaleResidual{previous_norm});
            amgcl::backend::clear(workspace.correction);
        }
        std::tuple<std::size_t, float> result;
        if (workspace.device_solver) {
            const float desired = static_cast<float>(0.25 * target / previous_norm);
            const float rel_tol = std::clamp(desired, inner_floor, 1e-1f);
            const float threshold = asynchronous ? rel_tol : rel_tol * workspace.dot.norm(workspace.correction_rhs);
            const bicgstab::State<float> state = workspace.device_solver->solve(lower,
                thrust::raw_pointer_cast(workspace.correction_rhs.data()),
                thrust::raw_pointer_cast(workspace.correction.data()), static_cast<unsigned>(budget - used), threshold,
                asynchronous);
            if (state.status == bicgstab::Status::breakdown)
                break;
            result = {state.iterations, state.residual};
        } else {
            workspace.solver->prm.maxiter = budget - used;
            try {
                result = (*workspace.solver)(lower, IdentityPreconditioner{}, workspace.correction_rhs,
                                             workspace.correction);
            } catch (const std::runtime_error& error) {
                const std::string message(error.what());
                if (message == "Zero rho in BiCGStab" || message == "Zero omega in BiCGStab")
                    break;
                throw;
            }
        }
        used += std::get<0>(result);
        if (std::get<0>(result) == 0 || !std::isfinite(std::get<1>(result)))
            break;
        if (asynchronous) {
            apply_refinement<<<vector_blocks(rows), vector_threads>>>(rows, thrust::raw_pointer_cast(x.data()),
                thrust::raw_pointer_cast(workspace.correction.data()), previous_norm,
                thrust::raw_pointer_cast(workspace.candidate.data()));
            check(cudaGetLastError(), "apply CUDA field refinement");
            residual_async(full, rhs, workspace.candidate, residual);
        } else {
            thrust::transform(x.begin(), x.end(), workspace.correction.begin(), workspace.candidate.begin(),
                              AddCorrection{previous_norm});
            amgcl::backend::residual(rhs, full, workspace.candidate, residual);
        }
        const double candidate_norm = dot.norm(residual);
        if (!std::isfinite(candidate_norm) || candidate_norm >= previous_norm)
            break;
        x.swap(workspace.candidate);
        residual_norm = candidate_norm;
        if (candidate_norm > 0.5 * previous_norm)
            break;
    }
    return used;
}
}   // namespace

struct FieldSolver::Storage {
    Storage(int size, std::size_t entries) : rows(size), nonzeros(entries), b(rows), x(rows), residual(rows), dot(rows) {
    }

    Storage(const DeviceCsr& csr, bool mixed_precision, bool device_backed)
        : Storage(csr.rows, csr.nonzeros) {
#if CUDART_VERSION >= 12030
        if (!device_backed && envOptions::getenvParsed<bool>("BEREN_CUDA_STATIC_SELL", false) &&
            initialize_sell(csr, mixed_precision))
            return;
#endif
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
            std::make_unique<Matrix<double>>(rows, csr.nonzeros, row_offsets, column_indices, device_values, sparse.get());
        if (mixed_precision) {
            lower_values.reserve(nonzeros);
            lower = std::make_unique<Matrix<float>>(rows, csr.nonzeros, row_offsets, column_indices, lower_values.data(),
                                                    sparse.get());
            refresh();
        }
    }

    Storage(const DeviceStencilPattern& pattern, const double* coefficients, bool mixed_precision)
        : Storage(pattern.rows, std::size_t(pattern.rows) * response_stencil_slots) {
        device_values = coefficients;
        full = std::make_unique<Matrix<double>>(pattern, coefficients);
        if (mixed_precision) {
            lower_values.reserve(nonzeros);
            lower = std::make_unique<Matrix<float>>(pattern, lower_values.data());
            refresh();
        }
    }

    Storage(const DeviceStencilPattern& pattern, const float* response, bool mixed_precision,
            const CompactYeeOperator* fixed)
        : Storage(pattern.rows, 0) {
        const CompactYeeOperator op = fixed != nullptr ? *fixed : CompactYeeOperator{};
        full = std::make_unique<Matrix<double>>(pattern, response, op);
        if (mixed_precision) {
            const bool use_bf16 = envOptions::getenvParsed<bool>("BEREN_CUDA_BF16_REFINEMENT", false);
            int device = 0, major = 0;
            if (use_bf16 && cudaGetDevice(&device) == cudaSuccess &&
                cudaDeviceGetAttribute(&major, cudaDevAttrComputeCapabilityMajor, device) == cudaSuccess && major >= 8) {
                const int response_rows = pattern.response_row_index == nullptr ? pattern.rows : pattern.response_rows;
                bf16_entries = std::size_t(response_rows) * response_stencil_slots;
                device_float_values = response;
                lower_bf16_values.reserve(std::max<std::size_t>(1, bf16_entries));
                lower = std::make_unique<Matrix<float>>(pattern, lower_bf16_values.data(), op);
                refresh();
            } else {
                lower = std::make_unique<Matrix<float>>(pattern, response, op);
            }
        }
    }

    Storage(int rows, const CompactYeeOperator& fixed, bool mixed_precision) : Storage(rows, 0) {
        full = std::make_unique<Matrix<double>>(rows, fixed);
        if (mixed_precision)
            lower = std::make_unique<Matrix<float>>(rows, fixed);
    }

#if CUDART_VERSION >= 12030
    bool initialize_sell(const DeviceCsr& csr, bool mixed_precision) {
        constexpr int slice_rows = 32;
        const int slices = (std::size_t(rows) + slice_rows - 1) / slice_rows;
        std::vector<int> slice_offsets(slices + 1);
        std::size_t padded = 0;
        for (int slice = 0; slice < slices; ++slice) {
            const int begin = slice * slice_rows, end = begin + std::min(slice_rows, rows - begin);
            int longest = 0;
            for (int row = begin; row < end; ++row)
                longest = std::max(longest, csr.offsets[row + 1] - csr.offsets[row]);
            padded += std::size_t(longest) * slice_rows;
            if (padded > std::size_t(csr.nonzeros) * 2 || padded > std::numeric_limits<int>::max())
                return false;
            slice_offsets[slice + 1] = static_cast<int>(padded);
        }
        if (padded == 0)
            return false;
        std::vector<int> padded_columns(padded, -1);
        std::vector<double> padded_values(padded, 0.0);
        for (int row = 0; row < rows; ++row) {
            const int base = slice_offsets[row / slice_rows] + row % slice_rows;
            const int first = csr.offsets[row];
            for (int p = first; p < csr.offsets[row + 1]; ++p) {
                const int index = base + (p - first) * slice_rows;
                padded_columns[index] = csr.columns[p];
                padded_values[index] = csr.values[p];
            }
        }
        offsets.reserve(slice_offsets.size());
        offsets.upload(slice_offsets.data());
        columns.reserve(padded);
        columns.upload(padded_columns.data());
        values.reserve(padded);
        values.upload(padded_values.data());
        nonzeros = padded;
        device_values = values.data();
        full = std::make_unique<Matrix<double>>(rows, csr.nonzeros, static_cast<int>(padded), slice_rows, offsets.data(),
                                                columns.data(), device_values, sparse.get());
        if (mixed_precision) {
            lower_values.reserve(padded);
            lower = std::make_unique<Matrix<float>>(rows, csr.nonzeros, static_cast<int>(padded), slice_rows, offsets.data(),
                                                    columns.data(), lower_values.data(), sparse.get());
            refresh();
        }
        return true;
    }
#endif

    void refresh() {
        if (lower && nonzeros != 0) {
            cast_matrix_values<<<vector_blocks(nonzeros), vector_threads>>>(nonzeros, device_values, lower_values.data());
            check(cudaGetLastError(), "refresh CUDA field matrix precision");
        } else if (lower && bf16_entries != 0 && device_float_values != nullptr) {
            cast_matrix_bf16<<<vector_blocks(bf16_entries), vector_threads>>>(bf16_entries, device_float_values,
                                                                              lower_bf16_values.data());
            check(cudaGetLastError(), "refresh CUDA bf16 field matrix precision");
        }
        jacobi_lower_dirty = true;
        jacobi_full_dirty = true;
    }

    const float* ensure_lower_inv_diag() {
        if (!lower || !envOptions::getenvParsed<bool>("BEREN_CUDA_JACOBI_PRECOND", false))
            return nullptr;
        if (inv_diag_lower.capacity() == 0)
            inv_diag_lower.reserve(rows);
        if (jacobi_lower_dirty) {
            if (!lower->extract_inv_diagonal(inv_diag_lower.data()))
                return nullptr;
            jacobi_lower_dirty = false;
        }
        return inv_diag_lower.data();
    }

    const double* ensure_full_inv_diag() {
        if (!full || !envOptions::getenvParsed<bool>("BEREN_CUDA_JACOBI_PRECOND", false))
            return nullptr;
        if (inv_diag_full.capacity() == 0)
            inv_diag_full.reserve(rows);
        if (jacobi_full_dirty) {
            if (!full->extract_inv_diagonal(inv_diag_full.data()))
                return nullptr;
            jacobi_full_dirty = false;
        }
        return inv_diag_full.data();
    }

    int rows;
    // Stored matrix values: a slot-major stencil holds rows * slots, past the int range on large grids.
    std::size_t nonzeros;
    std::size_t bf16_entries = 0;
    SparseHandle sparse;
    DeviceBuffer<int> offsets;
    DeviceBuffer<int> columns;
    DeviceBuffer<double> values;
    DeviceBuffer<float> lower_values;
    DeviceBuffer<__nv_bfloat16> lower_bf16_values;
    DeviceBuffer<float> inv_diag_lower;
    DeviceBuffer<double> inv_diag_full;
    bool jacobi_lower_dirty = true;
    bool jacobi_full_dirty = true;
    const double* device_values = nullptr;
    const float* device_float_values = nullptr;
    std::unique_ptr<Matrix<double>> full;
    std::unique_ptr<Matrix<float>> lower;
    thrust::device_vector<double> b;
    thrust::device_vector<double> x;
    thrust::device_vector<double> residual;
    DotProduct<double> dot;
    std::unique_ptr<Solver<double>> solver;
    std::unique_ptr<bicgstab::DeviceIteration<double>> device_solver;
    std::unique_ptr<RefinementWorkspace> refinement;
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

FieldSolver::FieldSolver(const DeviceStencilPattern& pattern, const double* values, bool mixed_precision) {
    if (pattern.rows > 0)
        storage_ = std::make_unique<Storage>(pattern, values, mixed_precision);
}

FieldSolver::FieldSolver(const DeviceStencilPattern& pattern, const float* values, bool mixed_precision,
                         const CompactYeeOperator* fixed_operator)
    : storage_(std::make_unique<Storage>(pattern, values, mixed_precision, fixed_operator)) {
}

FieldSolver::FieldSolver(int rows, const CompactYeeOperator& fixed, bool mixed_precision)
    : storage_(std::make_unique<Storage>(rows, fixed, mixed_precision)) {
}

FieldSolver::~FieldSolver() = default;

void FieldSolver::update_device_values() {
    if (storage_)
        storage_->refresh();
}

void FieldSolver::multiply_device(const double* input, double* output) {
    if (!storage_)
        return;
    const std::uintptr_t source = reinterpret_cast<std::uintptr_t>(input);
    const std::uintptr_t destination = reinterpret_cast<std::uintptr_t>(output);
    const std::uintptr_t distance = source < destination ? destination - source : source - destination;
    if (distance >= std::size_t(storage_->rows) * sizeof(double)) {
        storage_->full->spmv(1.0, input, 0.0, output);
        return;
    }
    const thrust::device_ptr<const double> first(input);
    thrust::copy(first, first + storage_->rows, storage_->b.begin());
    storage_->full->spmv(1.0, storage_->b, 0.0, storage_->x);
    thrust::copy(storage_->x.begin(), storage_->x.end(), thrust::device_ptr<double>(output));
}

double FieldSolver::solve(const double* rhs, double* solution, unsigned max_iterations, double tolerance) {
    return solve_impl(rhs, solution, max_iterations, tolerance, false);
}

double FieldSolver::solve_device(const double* rhs, double* solution, unsigned max_iterations, double tolerance,
                                 std::size_t* iterations, bool zero_guess) {
    return solve_impl(rhs, solution, max_iterations, tolerance, true, iterations, zero_guess);
}

double FieldSolver::solve_impl(const double* rhs, double* solution, unsigned max_iterations, double tolerance,
                               bool device, std::size_t* iterations, bool zero_guess) {
    if (iterations != nullptr)
        *iterations = 0;
    if (!storage_)
        return 0.0;
    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("CUDA field solver tolerance must be finite and positive");
    const int rows = storage_->rows;
    const Matrix<double>& full = *storage_->full;
    const cusparseHandle_t sparse = storage_->sparse.get();
    thrust::device_vector<double>& b = storage_->b;
    thrust::device_vector<double>& x = storage_->x;
    thrust::device_vector<double>& residual = storage_->residual;
    const bool batched = device && envOptions::getenvParsed<bool>("BEREN_CUDA_BATCHED_BICGSTAB", true);
    const bool asynchronous = batched && envOptions::getenvParsed<bool>("BEREN_CUDA_ASYNC_REFINEMENT", true);
    if (asynchronous) {
        const std::size_t bytes = std::size_t(rows) * sizeof(double);
        check(cudaMemcpyAsync(thrust::raw_pointer_cast(b.data()), rhs, bytes, cudaMemcpyDeviceToDevice),
              "copy resident CUDA field RHS");
        if (zero_guess)
            check(cudaMemsetAsync(thrust::raw_pointer_cast(x.data()), 0, bytes), "zero resident CUDA field guess");
        else
            check(cudaMemcpyAsync(thrust::raw_pointer_cast(x.data()), solution, bytes, cudaMemcpyDeviceToDevice),
                  "copy resident CUDA field guess");
    } else if (device) {
        const thrust::device_ptr<const double> device_rhs(rhs), device_solution(solution);
        thrust::copy(device_rhs, device_rhs + rows, b.begin());
        if (zero_guess)
            amgcl::backend::clear(x);
        else
            thrust::copy(device_solution, device_solution + rows, x.begin());
    } else {
        thrust::copy(rhs, rhs + rows, b.begin());
        if (zero_guess)
            amgcl::backend::clear(x);
        else
            thrust::copy(solution, solution + rows, x.begin());
    }
    const DotProduct<double>& dot = storage_->dot;
    const double rhs_norm = dot.norm(b);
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
        if (!zero_guess)
            amgcl::backend::axpby(1.0 / rhs_norm, x, 0.0, x);
    }
    const double working_norm = scaled ? 1.0 : rhs_norm;
    const double target = tolerance * working_norm;
    double residual_norm = working_norm;
    if (zero_guess) {
        check(cudaMemcpyAsync(thrust::raw_pointer_cast(residual.data()), thrust::raw_pointer_cast(b.data()),
                              std::size_t(rows) * sizeof(double), cudaMemcpyDeviceToDevice),
              "initialize zero-guess CUDA residual");
    } else {
        if (asynchronous)
            residual_async(full, b, x, residual);
        else
            amgcl::backend::residual(b, full, x, residual);
        residual_norm = dot.norm(residual);
    }
    std::size_t used = 0;
    if (storage_->lower && max_iterations / 2 != 0 && std::isfinite(residual_norm) && residual_norm > target) {
        // Reserve part of the iteration budget for a full-precision solve if
        // FP32 cannot resolve the system.
        const float* inv_diag = batched ? storage_->ensure_lower_inv_diag() : nullptr;
        if (!storage_->refinement || bool(storage_->refinement->device_solver) != batched)
            storage_->refinement = std::make_unique<RefinementWorkspace>(rows, sparse, batched, inv_diag);
        used = refine(*storage_->refinement, full, *storage_->lower, dot, b, x, residual, target, max_iterations / 2,
                      residual_norm, asynchronous, storage_->bf16_entries != 0);
    }
    if (batched && std::isfinite(residual_norm) && residual_norm > target && used < max_iterations) {
        const double* inv_diag = storage_->ensure_full_inv_diag();
        if (!storage_->device_solver)
            storage_->device_solver = std::make_unique<bicgstab::DeviceIteration<double>>(rows, inv_diag);
        const bicgstab::State<double> state = storage_->device_solver->solve(full, thrust::raw_pointer_cast(b.data()),
            thrust::raw_pointer_cast(x.data()), static_cast<unsigned>(max_iterations - used), 0.5 * target);
        used += state.iterations;
        if (asynchronous)
            residual_async(full, b, x, residual);
        else
            amgcl::backend::residual(b, full, x, residual);
        residual_norm = dot.norm(residual);
    }
    if (std::isfinite(residual_norm) && residual_norm > target && used < max_iterations) {
        if (!storage_->solver)
            storage_->solver = std::make_unique<Solver<double>>(rows, Solver<double>::params{}, sparse, std::cref(dot));
        Solver<double>& solver = *storage_->solver;
        solver.prm.maxiter = max_iterations - used;
        solver.prm.tol = 0.5 * tolerance;
        const std::tuple<std::size_t, double> result = solver(full, IdentityPreconditioner{}, b, x);
        used += std::get<0>(result);
        amgcl::backend::residual(b, full, x, residual);
        residual_norm = dot.norm(residual);
    }
    if (!std::isfinite(residual_norm) || residual_norm > target)
        throw std::runtime_error("CUDA field solver failed after " + std::to_string(used) +
                                 " iterations"
                                 " (relative residual " +
                                 std::to_string(residual_norm / working_norm) + ")");
    if (scaled)
        amgcl::backend::axpby(rhs_norm, x, 0.0, x);
    if (device)
        check(cudaMemcpyAsync(solution, thrust::raw_pointer_cast(x.data()), std::size_t(rows) * sizeof(double),
                              cudaMemcpyDeviceToDevice),
              "copy CUDA field solution");
    else
        thrust::copy(x.begin(), x.end(), solution);
    if (iterations != nullptr)
        *iterations = used;
    return scaled ? residual_norm * rhs_norm : residual_norm;
}
}   // namespace ecsim_cuda
