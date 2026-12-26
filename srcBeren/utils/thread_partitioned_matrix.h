#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <limits>
#include <vector>

#include "include/types.h"
#include "memory.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"
#include "util.h"

namespace thread_partitioned_mat_impl {

template <typename Vector>
inline auto* raw_data(Vector& v) {
    if constexpr (requires { v.data().data(); }) {
        return v.data().data();
    } else {
        return v.data();
    }
}

/* Used to find best partitions of thread-partitioned matrix */
template <typename T>
inline int findBestPos(const Eigen::SparseMatrix<T, MAJOR>& A, int blockId, int numBlocks) {
    RECORD_TIMER;
    if (blockId == 0) {
        return 0;
    }
    // Provides the exact end index even when trailing rows of A are empty.
    if (blockId == numBlocks) {
        return A.rows();
    }

    const int nnz = A.nonZeros();
    const int bestValue = static_cast<int>(static_cast<int64_t>(nnz) * blockId / numBlocks);

    const int* outer = A.outerIndexPtr();

    int step = 8 * 1024;
    int position = static_cast<int>(static_cast<int64_t>(A.rows()) * blockId / numBlocks);
    bool prevComp1 = outer[position] < bestValue;

    while (step > 0) {
        const bool comp1 = outer[position] <= bestValue;
        const bool comp2 = position == A.rows() || bestValue <= outer[position + 1];
        if (comp1 && comp2) {
            return position;
        } else if (!comp1 && !prevComp1) {
            position = std::max<int>(0, position - step);
        } else if (comp1 && prevComp1) {
            position = std::min<int>(A.rows(), position + step);
        } else {
            step /= 2;
        }
        prevComp1 = comp1;
    }

    return std::numeric_limits<int>::min();
}

}   // namespace thread_partitioned_mat_impl

/* NUMA-aware storage for sparse matrices: each thread touches its own
 * row-block so physical pages are allocated local to that thread.
 */
template <typename T>
struct ThreadPartitionedSparseMatrix {
   private:
    struct SparseSubMatrix;

   public:
    ThreadPartitionedSparseMatrix() = default;

    ThreadPartitionedSparseMatrix(const ThreadPartitionedSparseMatrix&) = delete;

    ThreadPartitionedSparseMatrix(ThreadPartitionedSparseMatrix&& other) noexcept
        : nthr(other.nthr),
          nnz(other.nnz),
          counts(std::move(other.counts)),
          displs(std::move(other.displs)),
          matrices(std::move(other.matrices)) {
        other.nthr = -1;
        other.nnz = -1;
    }

    template <typename other_t>
    explicit ThreadPartitionedSparseMatrix(const Eigen::SparseMatrix<other_t, MAJOR>& A)
        : nthr(omp_get_max_threads()), nnz(A.nonZeros()), matrices(nthr) {
        constexpr int64_t sizeofElem =
            (std::max(sizeof(T), sizeof(other_t)) + std::max(sizeof(int), sizeof(A.innerIndexPtr()[0])));
        (void) sizeofElem;
        RECORD_TIMER_PARAMS(A.nonZeros() * sizeofElem, timer::MeasureUnit::byte);
        const int nprocs = Mpi::num_procs();
        const int rank = Mpi::proc_rank();
        counts.resize(nprocs);
        displs.resize(nprocs);
        for (int r = 0; r < nprocs; ++r) {
            const int begin = thread_partitioned_mat_impl::findBestPos(A, nthr * r, nthr * nprocs);
            const int end = thread_partitioned_mat_impl::findBestPos(A, nthr * (r + 1), nthr * nprocs);
            displs[r] = begin;
            counts[r] = end - begin;
        }
#pragma omp parallel num_threads(nthr)
        {
            checkNumThreads(nthr);
            const int tid = omp_get_thread_num();
            matrices[tid].init(A, tid, nthr, rank, nprocs);
        }
    }

    ThreadPartitionedSparseMatrix& operator=(const ThreadPartitionedSparseMatrix&) = delete;

    ThreadPartitionedSparseMatrix& operator=(ThreadPartitionedSparseMatrix&& other) noexcept {
        if (this == &other) {
            return *this;
        }
        nthr = other.nthr;
        nnz = other.nnz;
        counts = std::move(other.counts);
        displs = std::move(other.displs);
        matrices = std::move(other.matrices);
        other.nthr = -1;
        other.nnz = -1;
        return *this;
    }

    template <typename VectorType>
    friend void spmv(const ThreadPartitionedSparseMatrix& A, const VectorType& v, VectorType& res) {
        constexpr int64_t sizeofElem = (sizeof(T) + sizeof(A.matrices[0].innerIndexes[0]));
        RECORD_TIMER_PARAMS(A.nnz * sizeofElem, timer::MeasureUnit::byte);

#pragma omp parallel num_threads(A.nthr)
        {
            checkNumThreads(A.nthr);

            const typename ThreadPartitionedSparseMatrix<T>::SparseSubMatrix& localMat =
                A.matrices[omp_get_thread_num()];

            timer::FlatTimer timerOMP(
                "OMP section",
                (localMat.outerIndexes[localMat.outerIndexes.size - 1] - localMat.outerIndexes[0]) * sizeofElem,
                timer::MeasureUnit::byte);

            for (int i = localMat.rowStart; i < localMat.rowEnd; ++i) {
                double sum = 0.0;
                const int localRow = i - localMat.rowStart;
                const int dataOffset = localMat.outerIndexes[0];
                const int start = localMat.outerIndexes[localRow] - dataOffset;
                const int end = localMat.outerIndexes[localRow + 1] - dataOffset;
#pragma omp simd
                for (int j = start; j < end; ++j) {
                    sum += static_cast<double>(localMat.data[j]) * static_cast<double>(v[localMat.innerIndexes[j]]);
                }
                res[i] = static_cast<T>(sum);
            }
        }
        Mpi::allgather_blocks(thread_partitioned_mat_impl::raw_data(res), A.counts, A.displs, Mpi::Tag::MatrixGather);
    }

    int nthr = 0;
    int nnz = 0;   // for timings only
    std::vector<int> counts;
    std::vector<int> displs;
    std::vector<SparseSubMatrix> matrices;

   private:
    struct SparseSubMatrix {
        template <typename other_t>
        void init(const Eigen::SparseMatrix<other_t, MAJOR>& A, int tid, int numThreads, int rank, int nprocs) {
            RECORD_TIMER;

            threadOwner = tid;
            rowsGlobal = A.rows();

            const other_t* val = A.valuePtr();
            const int* inner = A.innerIndexPtr();
            const int* outer = A.outerIndexPtr();

            rowStart = thread_partitioned_mat_impl::findBestPos(A, numThreads * rank + tid, numThreads * nprocs);
            rowEnd = thread_partitioned_mat_impl::findBestPos(A, numThreads * rank + tid + 1, numThreads * nprocs);

#pragma omp critical
            {
                outerIndexes = SmartPtr<int>(rowEnd - rowStart + 1);
                innerIndexes = SmartPtr<int>(outer[rowEnd] - outer[rowStart]);
                data = SmartPtr<T>(outer[rowEnd] - outer[rowStart]);
            }

            for (int i = rowStart; i < rowEnd + 1; ++i) {
                outerIndexes[i - rowStart] = outer[i];
            }

            constexpr int64_t sizeofElem =
                (std::max(sizeof(T), sizeof(other_t)) + std::max(sizeof(int), sizeof(A.innerIndexPtr()[0])));
            timer::commonTimer timerCopying("copy row-block", (outer[rowEnd] - outer[rowStart]) * sizeofElem,
                                            timer::MeasureUnit::byte);
            const int dataOffset = outer[rowStart];
            for (int i = rowStart; i < rowEnd; ++i) {
                for (int j = outer[i]; j < outer[i + 1]; ++j) {
                    data[j - dataOffset] = static_cast<T>(val[j]);
                    innerIndexes[j - dataOffset] = inner[j];
                }
            }
        }

        int rowsGlobal = 0;
        int rowStart = 0;
        int rowEnd = 0;
        int threadOwner = 0;

        SmartPtr<int> innerIndexes;
        SmartPtr<int> outerIndexes;
        SmartPtr<T> data;
    };
};
