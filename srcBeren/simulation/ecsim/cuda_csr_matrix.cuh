#pragma once

#include <cusparse.h>

#include <amgcl/backend/cuda.hpp>

#include "cuda_memory.cuh"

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
        : rows_(rows), handle_(handle) {
        check_sparse(cusparseCreateCsr(&matrix_, rows, rows, nonzeros, const_cast<int*>(offsets),
                                       const_cast<int*>(columns), const_cast<T*>(values), CUSPARSE_INDEX_32I,
                                       CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, data_type),
                     "create CUDA CSR matrix");
    }

    ~DeviceMatrix() {
        if (rhs_ != nullptr)
            cusparseDestroyDnVec(rhs_);
        if (result_ != nullptr)
            cusparseDestroyDnVec(result_);
        cusparseDestroySpMat(matrix_);
    }

    DeviceMatrix(const DeviceMatrix&) = delete;
    DeviceMatrix& operator=(const DeviceMatrix&) = delete;

    void spmv(T alpha, const Vector& x, T beta, Vector& y) const {
        T* input = const_cast<T*>(thrust::raw_pointer_cast(x.data()));
        T* output = thrust::raw_pointer_cast(y.data());
        if (rhs_ == nullptr)
            check_sparse(cusparseCreateDnVec(&rhs_, rows_, input, data_type), "create CUDA SpMV input vector");
        else
            check_sparse(cusparseDnVecSetValues(rhs_, input), "set CUDA SpMV input vector");
        if (result_ == nullptr)
            check_sparse(cusparseCreateDnVec(&result_, rows_, output, data_type), "create CUDA SpMV output vector");
        else
            check_sparse(cusparseDnVecSetValues(result_, output), "set CUDA SpMV output vector");
        constexpr cusparseOperation_t op = CUSPARSE_OPERATION_NON_TRANSPOSE;
        constexpr cusparseSpMVAlg_t algorithm = CUSPARSE_SPMV_CSR_ALG1;
        if (!prepared_) {
            std::size_t bytes = 0;
            check_sparse(cusparseSpMV_bufferSize(handle_, op, &alpha, matrix_, rhs_, &beta, result_, data_type,
                                                 algorithm, &bytes),
                         "size CUDA SpMV workspace");
            workspace_.reserve(bytes);
#if CUDART_VERSION >= 12040
            check_sparse(cusparseSpMV_preprocess(handle_, op, &alpha, matrix_, rhs_, &beta, result_, data_type,
                                                 algorithm, workspace_.data()),
                         "preprocess CUDA SpMV");
#endif
            prepared_ = true;
        }
        check_sparse(
            cusparseSpMV(handle_, op, &alpha, matrix_, rhs_, &beta, result_, data_type, algorithm, workspace_.data()),
            "apply CUDA CSR matrix");
    }

   private:
    static constexpr cudaDataType data_type = std::is_same_v<T, double> ? CUDA_R_64F : CUDA_R_32F;
    const int rows_;
    const cusparseHandle_t handle_;
    cusparseSpMatDescr_t matrix_ = nullptr;
    mutable cusparseDnVecDescr_t rhs_ = nullptr;
    mutable cusparseDnVecDescr_t result_ = nullptr;
    mutable DeviceBuffer<unsigned char> workspace_;
    mutable bool prepared_ = false;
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
