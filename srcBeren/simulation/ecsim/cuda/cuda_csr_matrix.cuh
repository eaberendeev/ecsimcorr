#pragma once

#include <cusparse.h>

#include <amgcl/backend/cuda.hpp>

#include "cuda_memory.cuh"
#include "cuda_stencil_matrix.cuh"
#include "runtime/env_options.h"

namespace ecsim_cuda {
inline void check_sparse(cusparseStatus_t status, const char* operation) {
    if (status != CUSPARSE_STATUS_SUCCESS)
        throw std::runtime_error(std::string(operation) + ": " + cusparseGetErrorString(status));
}

template <typename T>
class DeviceMatrix {
   public:
    using value_type = T;
    using Vector = thrust::device_vector<T>;

    DeviceMatrix(int rows, int nonzeros, const int* offsets, const int* columns, const T* values,
                 cusparseHandle_t handle)
        : rows_(rows), handle_(handle), csr_offsets_(offsets), csr_columns_(columns), csr_values_(values) {
        check_sparse(cusparseCreateCsr(&matrix_, rows, rows, nonzeros, const_cast<int*>(offsets),
                                       const_cast<int*>(columns), const_cast<T*>(values), CUSPARSE_INDEX_32I,
                                       CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, data_type),
                     "create CUDA CSR matrix");
    }

    DeviceMatrix(const DeviceStencilPattern& stencil, const T* values)
        : rows_(stencil.rows), handle_(nullptr), stencil_(stencil), stencil_values_(values),
          x_padded_(stencil.padded_count) {
    }

    DeviceMatrix(const DeviceStencilPattern& stencil, const float* response, CompactYeeOperator fixed)
        : rows_(stencil.rows), handle_(nullptr), stencil_(stencil), response_(response), fixed_(fixed),
          x_padded_(stencil.padded_count) {
    }

    DeviceMatrix(const DeviceStencilPattern& stencil, const __nv_bfloat16* response_bf16, CompactYeeOperator fixed)
        : rows_(stencil.rows), handle_(nullptr), stencil_(stencil), response_bf16_(response_bf16), fixed_(fixed),
          x_padded_(stencil.padded_count) {
    }

    DeviceMatrix(int rows, CompactYeeOperator fixed) : rows_(rows), handle_(nullptr), fixed_(fixed) {}

#if CUDART_VERSION >= 12030
    DeviceMatrix(int rows, int nonzeros, int padded_entries, int slice_size, const int* offsets, const int* columns,
                 const T* values, cusparseHandle_t handle)
        : rows_(rows), handle_(handle), algorithm_(CUSPARSE_SPMV_SELL_ALG1) {
        check_sparse(cusparseCreateSlicedEll(&matrix_, rows, rows, nonzeros, padded_entries, slice_size,
                                            const_cast<int*>(offsets), const_cast<int*>(columns), const_cast<T*>(values),
                                            CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, data_type),
                     "create CUDA SELL matrix");
    }
#endif

    ~DeviceMatrix() {
        if (rhs_ != nullptr)
            cusparseDestroyDnVec(rhs_);
        if (result_ != nullptr)
            cusparseDestroyDnVec(result_);
        if (matrix_ != nullptr)
            cusparseDestroySpMat(matrix_);
    }

    DeviceMatrix(const DeviceMatrix&) = delete;
    DeviceMatrix& operator=(const DeviceMatrix&) = delete;

    void set_stream(cudaStream_t stream) const {
        if (handle_ != nullptr)
            check_sparse(cusparseSetStream(handle_, stream), "set CUDA SpMV stream");
        stream_ = stream;
    }

    // y = A x with block partial sums of first . y and second . y; false when this
    // storage has no fused kernel and the caller has to reduce separately.
    bool spmv_dot(const T* x, T* y, DotPartials<T> dots) const {
        if (stencil_.rows != 0) {
            apply_stencil_matrix<T, true>(stencil_, stencil_values_, response_, response_bf16_, fixed_, T(1), x,
                                          x_padded_.data(), T(0), y, dots, stream_);
        } else if (fixed_.owner != nullptr) {
            yee_spmv<T, true><<<spmv_blocks(rows_), spmv_threads, 0, stream_>>>(rows_, fixed_, x, T(1), T(0), y, dots);
        } else if (csr_offsets_ != nullptr) {
            csr_spmv<T, true><<<spmv_blocks(rows_), spmv_threads, 0, stream_>>>(rows_, csr_offsets_, csr_columns_,
                                                                              csr_values_, x, y, dots);
        } else {
            return false;
        }
        check(cudaGetLastError(), "apply CUDA matrix with dot products");
        return true;
    }

    int rows() const {
        return rows_;
    }

    bool extract_inv_diagonal(T* inv_diag) const {
        if (stencil_.rows != 0) {
            launch_extract_stencil_inv_diag<T>(stencil_, stencil_values_, response_, response_bf16_, fixed_, inv_diag,
                                               stream_);
            return true;
        }
        if (fixed_.owner != nullptr) {
            extract_yee_inv_diag<T><<<spmv_blocks(rows_), spmv_threads, 0, stream_>>>(rows_, fixed_, inv_diag);
            check(cudaGetLastError(), "extract CUDA compact Maxwell inverse diagonal");
            return true;
        }
        if (csr_offsets_ != nullptr) {
            extract_csr_inv_diag<T><<<spmv_blocks(rows_), spmv_threads, 0, stream_>>>(rows_, csr_offsets_, csr_columns_,
                                                                                      csr_values_, inv_diag);
            check(cudaGetLastError(), "extract CUDA CSR inverse diagonal");
            return true;
        }
        return false;
    }

    void spmv(T alpha, const Vector& x, T beta, Vector& y) const {
        spmv(alpha, thrust::raw_pointer_cast(x.data()), beta, thrust::raw_pointer_cast(y.data()));
    }

    void spmv(T alpha, const T* x, T beta, T* output) const {
        if (stencil_.rows != 0) {
            apply_stencil_matrix<T, false>(stencil_, stencil_values_, response_, response_bf16_, fixed_, alpha, x,
                                           x_padded_.data(), beta, output, {}, stream_);
            return;
        }
        if (fixed_.owner != nullptr) {
            yee_spmv<T, false><<<spmv_blocks(rows_), spmv_threads, 0, stream_>>>(rows_, fixed_, x, alpha, beta, output,
                                                                                {});
            check(cudaGetLastError(), "apply CUDA compact Maxwell operator");
            return;
        }
        T* input = const_cast<T*>(x);
        if (rhs_ == nullptr)
            check_sparse(cusparseCreateDnVec(&rhs_, rows_, input, data_type), "create CUDA SpMV input vector");
        else
            check_sparse(cusparseDnVecSetValues(rhs_, input), "set CUDA SpMV input vector");
        if (result_ == nullptr)
            check_sparse(cusparseCreateDnVec(&result_, rows_, output, data_type), "create CUDA SpMV output vector");
        else
            check_sparse(cusparseDnVecSetValues(result_, output), "set CUDA SpMV output vector");
        constexpr cusparseOperation_t op = CUSPARSE_OPERATION_NON_TRANSPOSE;
        if (!prepared_) {
            std::size_t bytes = 0;
            check_sparse(cusparseSpMV_bufferSize(handle_, op, &alpha, matrix_, rhs_, &beta, result_, data_type,
                                                 algorithm_, &bytes),
                         "size CUDA SpMV workspace");
            workspace_.reserve(bytes);
#if CUDART_VERSION >= 12040
            if (algorithm_ == CUSPARSE_SPMV_CSR_ALG1)
                check_sparse(cusparseSpMV_preprocess(handle_, op, &alpha, matrix_, rhs_, &beta, result_, data_type,
                                                     algorithm_, workspace_.data()),
                             "preprocess CUDA SpMV");
#endif
            prepared_ = true;
        }
        check_sparse(
            cusparseSpMV(handle_, op, &alpha, matrix_, rhs_, &beta, result_, data_type, algorithm_, workspace_.data()),
            "apply CUDA CSR matrix");
    }

   private:
    static constexpr cudaDataType data_type = std::is_same_v<T, double> ? CUDA_R_64F : CUDA_R_32F;
    const int rows_;
    const cusparseHandle_t handle_;
    const cusparseSpMVAlg_t algorithm_ = CUSPARSE_SPMV_CSR_ALG1;
    DeviceStencilPattern stencil_{};
    const T* stencil_values_ = nullptr;
    const float* response_ = nullptr;
    const __nv_bfloat16* response_bf16_ = nullptr;
    CompactYeeOperator fixed_{};
    mutable DeviceBuffer<T> x_padded_;
    const int* csr_offsets_ = nullptr;
    const int* csr_columns_ = nullptr;
    const T* csr_values_ = nullptr;
    cusparseSpMatDescr_t matrix_ = nullptr;
    mutable cusparseDnVecDescr_t rhs_ = nullptr;
    mutable cusparseDnVecDescr_t result_ = nullptr;
    mutable DeviceBuffer<unsigned char> workspace_;
    mutable bool prepared_ = false;
    mutable cudaStream_t stream_ = nullptr;
};
}   // namespace ecsim_cuda

namespace amgcl::backend {
template <class Alpha, class Beta, class T>
struct spmv_impl<Alpha, ecsim_cuda::DeviceMatrix<T>, thrust::device_vector<T>, Beta, thrust::device_vector<T>> {
    static void apply(Alpha alpha, const ecsim_cuda::DeviceMatrix<T>& matrix, const thrust::device_vector<T>& x,
                      Beta beta, thrust::device_vector<T>& y) {
        matrix.spmv(alpha, x, beta, y);
    }
};

template <class T>
struct residual_impl<ecsim_cuda::DeviceMatrix<T>, thrust::device_vector<T>, thrust::device_vector<T>,
                     thrust::device_vector<T>> {
    static void apply(const thrust::device_vector<T>& rhs, const ecsim_cuda::DeviceMatrix<T>& matrix,
                      const thrust::device_vector<T>& x, thrust::device_vector<T>& r) {
        amgcl::backend::copy(rhs, r);
        matrix.spmv(-1, x, 1, r);
    }
};
}   // namespace amgcl::backend
