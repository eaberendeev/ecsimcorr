
#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <cassert>
#include <memory>
#include <sstream>
#include <type_traits>

#include "include/types.h"
#include "memory.h"
#include "runtime/profiler.h"
#include "util.h"
#include "utils/mpi_comm.h"

namespace mpi_matrix_detail {
template <typename Vector>
inline auto* raw_data(Vector& v) {
    if constexpr (requires { v.data().data(); }) {
        return v.data().data();
    } else {
        return v.data();
    }
}

template <typename T>
inline MPI_Datatype datatype() {
    if constexpr (std::is_same_v<T, float>) {
        return MPI_FLOAT;
    } else {
        return MPI_DOUBLE;
    }
}

template <typename Vector>
inline void allgather_rows(Vector& res, const std::vector<int>& counts, const std::vector<int>& displs,
                           int rank) {
    if (counts.size() <= 1) {
        return;
    }
    using T = std::remove_reference_t<decltype(res[0])>;
    T* data = raw_data(res);
    const int nprocs = static_cast<int>(counts.size());
    const int count = counts[rank];
    // Exchange each row block directly into the destination vector. This avoids
    // the extra full-vector reduction/copy of Allreduce/Allgatherv.
    std::vector<MPI_Request> requests;
    requests.reserve(2 * (nprocs - 1));
    for (int r = 0; r < nprocs; ++r) {
        if (r == rank || counts[r] == 0) {
            continue;
        }
        MPI_Request req;
        MPI_Irecv(data + displs[r], counts[r], datatype<T>(), r, 101, MPI_COMM_WORLD, &req);
        requests.push_back(req);
    }
    for (int r = 0; r < nprocs; ++r) {
        if (r == rank || count == 0) {
            continue;
        }
        MPI_Request req;
        MPI_Isend(data + displs[rank], count, datatype<T>(), r, 101, MPI_COMM_WORLD, &req);
        requests.push_back(req);
    }
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
}
}   // namespace mpi_matrix_detail

namespace thread_partitioned_mat_impl {
/* Used to find best partitions of thread-partitioned matrix
 */
template <typename T>
inline int findBestPos(const Eigen::SparseMatrix<T, MAJOR>& A, int blockId, int numBlocks) {
    RECORD_TIMER;
    if (blockId == 0) {
        return 0;
    }
    // this check is crucial, since provides correct index of the last block, for case when last rows of matrix
    // A are empty
    if (blockId == numBlocks) {
        return A.rows();
    }

    const int nnz = A.nonZeros();
    const int bestValue = static_cast<int64_t>(nnz) * blockId / numBlocks;

    const int* outer = A.outerIndexPtr();

    int step = 8 * 1024;
    int position = static_cast<int64_t>(A.rows()) * blockId / numBlocks;
    bool prevComp1 = outer[position] < bestValue;

    while (step > 0) {
        const bool comp1 = outer[position] <= bestValue;
        const bool comp2 = position == A.rows() || bestValue <= outer[position + 1];
        if (comp1 && comp2) {
            return position;
        } else if (!comp1 && !prevComp1) {
            position = std::max<int64_t>(0, position - step);
        } else if (comp1 && prevComp1) {
            position = std::min<int64_t>(A.rows(), position + step);
        } else {
            step /= 2;
        }
        prevComp1 = comp1;
    }

    return std::numeric_limits<int>::min();
}

inline int mergeSorted(const std::vector<std::array<int, 256>>& inArrays, std::vector<int> sizes,
                       std::array<int, 256>& res) {
    RECORD_TIMER;
    std::vector<int> offsets(sizes.size(), 0);

    int pos = 0;
    while (true) {
        int minVal = std::numeric_limits<int>::max();
        for (int i = 0; i < std::ssize(inArrays); ++i) {
            if (offsets[i] < sizes[i]) {
                minVal = std::min(minVal, inArrays[i][offsets[i]]);
            }
        }

        if (minVal == std::numeric_limits<int>::max()) {
            break;
        }

        assert(pos < 256);
        res[pos] = minVal;
        pos += 1;

        for (int i = 0; i < std::ssize(inArrays); ++i) {
            if (offsets[i] < sizes[i] && minVal == inArrays[i][offsets[i]]) {
                offsets[i] += 1;
            }
        }
    }

    return pos;
}

/* Used for greedy matrix representation
 */
inline int SetOffsets(const Eigen::SparseMatrix<double, MAJOR>& A, std::array<int, 256>& colOffsets) {
    constexpr int64_t sizeofElem = sizeof(A.innerIndexPtr()[0]);
    (void) sizeofElem;
    RECORD_TIMER_PARAMS(A.nonZeros() * sizeofElem, timer::MeasureUnit::byte);

    const int rows = A.rows();
    const int* inner = A.innerIndexPtr();
    const int* outer = A.outerIndexPtr();

    std::vector<std::array<int, 256>> localOffsets(omp_get_max_threads());
    std::vector<int> offsetsCountGlobal(omp_get_max_threads());

#pragma omp parallel
    {
        timer::commonTimer timerOmp("OMP section 1");
        int offsetsCount = 0;
        std::array<int, 256>& offsets = localOffsets[omp_get_thread_num()];

#pragma omp for schedule(dynamic, 16 * 1024)
        for (int i = 0; i < rows; ++i) {
            for (int j = outer[i]; j < outer[i + 1]; ++j) {
                const int diff = inner[j] - i;
                if (std::find(offsets.begin(), offsets.begin() + offsetsCount, diff) ==
                    offsets.begin() + offsetsCount) {
                    if (offsetsCount >= 256) {
                        throw std::runtime_error("can't handle more than 256 offsets due to byte limit");
                    }
                    offsets[offsetsCount] = diff;
                    offsetsCount += 1;
                }
            }
        }
        std::sort(offsets.begin(), offsets.begin() + offsetsCount);
#pragma omp atomic write
        offsetsCountGlobal[omp_get_thread_num()] = offsetsCount;
    }

    const int offsetsCount = thread_partitioned_mat_impl::mergeSorted(localOffsets, offsetsCountGlobal, colOffsets);
    return offsetsCount;
}

}   // namespace thread_partitioned_mat_impl

/* Utilizes numa-aware storage for sparse matrices: we suppose, what newly allocated memory when in touched goes into
 * physical memory, local to writing thread. So, we re-store original sparse matrix in such way, that in smpv each
 * thread will access only data, which is located at his num node
 */
template <typename T>
struct ThreadPartitionedSparseMatrix {
   private:
    struct SparseSubMatrix;

   public:
    ThreadPartitionedSparseMatrix() {
    }

    ThreadPartitionedSparseMatrix(const ThreadPartitionedSparseMatrix& other) = delete;

    ThreadPartitionedSparseMatrix(ThreadPartitionedSparseMatrix&& other) noexcept
        : nprocs(other.nprocs),
          rank(other.rank),
          nthr(other.nthr),
          nnz(other.nnz),
          counts(std::move(other.counts)),
          displs(std::move(other.displs)),
          matrices(std::move(other.matrices)) {
        other.nthr = -1;
        other.nnz = -1;
    }

    template <typename other_t>
    ThreadPartitionedSparseMatrix(const Eigen::SparseMatrix<other_t, MAJOR>& A)
        : nprocs(Mpi::num_procs()), rank(Mpi::proc_rank()), nthr(omp_get_max_threads()),
          nnz(A.nonZeros()), matrices(nthr) {
        constexpr int64_t sizeofElem =
            (std::max(sizeof(T), sizeof(other_t)) + std::max(sizeof(int), sizeof(A.innerIndexPtr()[0])));
        (void) sizeofElem;
        RECORD_TIMER_PARAMS(A.nonZeros() * sizeofElem, timer::MeasureUnit::byte);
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

    ThreadPartitionedSparseMatrix& operator=(const ThreadPartitionedSparseMatrix& other) = delete;

    ThreadPartitionedSparseMatrix& operator=(ThreadPartitionedSparseMatrix&& other) noexcept {
        if (this == &other) {
            return *this;
        }
        nprocs = other.nprocs;
        rank = other.rank;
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
        mpi_matrix_detail::allgather_rows(res, A.counts, A.displs, A.rank);
    }

    int nprocs = 1;
    int rank = 0;
    int nthr;
    int nnz;   // for timings only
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

        int rowsGlobal;
        int rowStart;
        int rowEnd;
        int threadOwner;

        SmartPtr<int> innerIndexes;
        SmartPtr<int> outerIndexes;
        SmartPtr<T> data;
    };
};

/* The same like ThreadPartitionedSparseMatrix, but uses lower integer types for the inner indexes
 */
template <typename T>
struct GreedyThreadPartitionedSparseMatrix {
   private:
    struct GreedySparseSubMatrix;

   public:
    template <typename other_t>
    GreedyThreadPartitionedSparseMatrix(const Eigen::SparseMatrix<other_t, MAJOR>& A)
        : nthr(omp_get_max_threads()), nnz(A.nonZeros()), matrices(nthr) {
        constexpr int64_t sizeofElem =
            (std::max(sizeof(T), sizeof(other_t)) + std::max(sizeof(int), sizeof(A.innerIndexPtr()[0])));
        (void) sizeofElem;
        RECORD_TIMER_PARAMS(A.nonZeros() * sizeofElem, timer::MeasureUnit::byte);

        const int offsetsCount = thread_partitioned_mat_impl::SetOffsets(A, colOffsets);

#pragma omp parallel num_threads(nthr)
        {
            checkNumThreads(nthr);

            timer::commonTimer timerOmp("OMP section 2");
            matrices[omp_get_thread_num()].init(A, colOffsets, offsetsCount);
        }
    }

    template <typename VectorType>
    friend void spmv(const GreedyThreadPartitionedSparseMatrix& A, const VectorType& v, VectorType& res) {
        constexpr int64_t sizeofElem = (sizeof(T) + sizeof(A.matrices[0].offsetInnerIndexes[0]));
        RECORD_TIMER_PARAMS(A.nnz * sizeofElem, timer::MeasureUnit::byte);
#pragma omp parallel num_threads(A.nthr)
        {
            checkNumThreads(A.nthr);

            const typename GreedyThreadPartitionedSparseMatrix<T>::GreedySparseSubMatrix& localMat =
                A.matrices[omp_get_thread_num()];

            timer::FlatTimer timerOMP("OMP section",
                                      (localMat.outerIndexes.back() - localMat.outerIndexes.front()) * sizeofElem,
                                      timer::MeasureUnit::byte);

            for (int i = localMat.rowStart; i < localMat.rowEnd; ++i) {
                double sum = 0.0;
                const int localRow = i - localMat.rowStart;
                const int dataOffset = localMat.outerIndexes[0];
                const int start = localMat.outerIndexes[localRow] - dataOffset;
                const int end = localMat.outerIndexes[localRow + 1] - dataOffset;
#pragma omp simd
                for (int j = start; j < end; ++j) {
                    const int offset = A.colOffsets[localMat.offsetInnerIndexes[j]];
                    const int col = i + offset;
                    sum += static_cast<double>(localMat.data[j]) * static_cast<double>(v[col]);
                }
                res[i] = static_cast<T>(sum);
            }
        }
    }

    std::array<int, 256> colOffsets;
    int offsetsCount;
    const int nthr;
    const int nnz;   // for timings only
    std::vector<GreedySparseSubMatrix> matrices;

   private:
    struct GreedySparseSubMatrix {
        template <typename other_t>
        void init(const Eigen::SparseMatrix<other_t, MAJOR>& A, const std::array<int, 256>& offsets, int offsetsCount) {
            RECORD_TIMER;
            const int numThreads = omp_get_num_threads();
            const int tid = omp_get_thread_num();

            threadOwner = tid;
            rowsGlobal = A.rows();

            const other_t* val = A.valuePtr();
            const int* inner = A.innerIndexPtr();
            const int* outer = A.outerIndexPtr();

            rowStart = thread_partitioned_mat_impl::findBestPos(A, tid, numThreads);
            rowEnd = thread_partitioned_mat_impl::findBestPos(A, tid + 1, numThreads);

            outerIndexes.resize(rowEnd - rowStart + 1);
            offsetInnerIndexes.resize(outer[rowEnd] - outer[rowStart]);
            data.resize(outer[rowEnd] - outer[rowStart]);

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
                    const int offset = inner[j] - i;
                    const int* pos = std::find(offsets.data(), offsets.data() + offsetsCount, offset);
                    const int offsetIndex = (pos - offsets.data());
                    assert(offsetIndex < offsetsCount);
                    offsetInnerIndexes[j - dataOffset] = offsetIndex;
                }
            }
        }

        int rowsGlobal;
        int rowStart;
        int rowEnd;
        int threadOwner;

        std::vector<uint8_t> offsetInnerIndexes;
        std::vector<int> outerIndexes;
        std::vector<T> data;
    };
};

template <typename T>
struct ThreadPartitionedSparseMatrixView {
    ThreadPartitionedSparseMatrixView(const VectorView<int>& rowStartsIn, const VectorView<int>& rowEndsIn,
                                      const std::vector<VectorView<int>>& innerIndexesGlobIn,
                                      const std::vector<VectorView<int>>& outerIndexesGlobIn,
                                      const std::vector<VectorView<T>>& dataGlobIn, int nnzIn, int nthrIn,
                                      const std::vector<int>& countsIn, const std::vector<int>& displsIn, int rankIn)
        : rowStarts(rowStartsIn),
          rowEnds(rowEndsIn),
          innerIndexesGlob(innerIndexesGlobIn),
          outerIndexesGlob(outerIndexesGlobIn),
          dataGlob(dataGlobIn),
          nnz(nnzIn),
          nthr(nthrIn),
          counts(countsIn),
          displs(displsIn),
          rank(rankIn) {
    }

    template <typename VectorTypeV, typename VectorTypeR>
    friend void spmv(const ThreadPartitionedSparseMatrixView& A, const VectorTypeV& v, VectorTypeR& res) {
        constexpr int64_t sizeofElem = (sizeof(T) + sizeof(A.innerIndexesGlob[0][0]));
        RECORD_TIMER_PARAMS(A.nnz * sizeofElem, timer::MeasureUnit::byte);
#pragma omp parallel num_threads(A.nthr)
        {
            checkNumThreads(A.nthr);

            const int tid = omp_get_thread_num();
            const VectorView<int>& innerIndexes = A.innerIndexesGlob[tid];
            const VectorView<int>& outerIndexes = A.outerIndexesGlob[tid];
            const VectorView<T>& data = A.dataGlob[tid];
            const int rowStart = A.rowStarts[tid];
            const int rowEnd = A.rowEnds[tid];

            timer::FlatTimer timerOMP("OMP section", (outerIndexes.back() - outerIndexes.front()) * sizeofElem,
                                      timer::MeasureUnit::byte);

            for (int i = rowStart; i < rowEnd; ++i) {
                double sum = 0.0;
                const int localRow = i - rowStart;
                const int dataOffset = outerIndexes[0];
                const int start = outerIndexes[localRow] - dataOffset;
                const int end = outerIndexes[localRow + 1] - dataOffset;
#pragma omp simd
                for (int j = start; j < end; ++j) {
                    sum += static_cast<double>(data[j]) * static_cast<double>(v[innerIndexes[j]]);
                }
                res[i] = static_cast<T>(sum);
            }
        }
        mpi_matrix_detail::allgather_rows(res, A.counts, A.displs, A.rank);
    }

    const VectorView<int>& rowStarts;
    const VectorView<int>& rowEnds;
    const std::vector<VectorView<int>>& innerIndexesGlob;
    const std::vector<VectorView<int>>& outerIndexesGlob;
    const std::vector<VectorView<T>>& dataGlob;
    int nnz;
    int nthr;
    const std::vector<int>& counts;
    const std::vector<int>& displs;
    int rank;
};

template <typename T1, typename T2>
struct ThreadPartitionedSparseMatrixArray {
   private:
    struct SparseSubMatrix;

   public:
    template <typename other_t>
    ThreadPartitionedSparseMatrixArray(const Eigen::SparseMatrix<other_t, MAJOR>& A) {
        constexpr int64_t sizeofElem =
            (std::max(sizeof(T1) + sizeof(T2), sizeof(other_t)) + std::max(sizeof(int), sizeof(A.innerIndexPtr()[0])));

        RECORD_TIMER_PARAMS(A.nonZeros() * sizeofElem, timer::MeasureUnit::byte);
        nnz = A.nonZeros();

        const int nprocs = Mpi::num_procs();
        myproc = Mpi::proc_rank();

        nthr = omp_get_max_threads();
        counts.resize(nprocs);
        displs.resize(nprocs);
        for (int r = 0; r < nprocs; ++r) {
            const int begin = thread_partitioned_mat_impl::findBestPos(A, nthr * r, nthr * nprocs);
            const int end = thread_partitioned_mat_impl::findBestPos(A, nthr * (r + 1), nthr * nprocs);
            displs[r] = begin;
            counts[r] = end - begin;
        }
        innerIndexesGlob.resize(nthr);
        outerIndexesGlob.resize(nthr);
        dataGlob1.resize(nthr);
        dataGlob2.resize(nthr);

        rowStartsPtr = SmartPtr<int>(nthr);
        rowEndsPtr = SmartPtr<int>(nthr);
        innerIndexesGlobPtr.resize(nthr);
        outerIndexesGlobPtr.resize(nthr);
        dataGlob1Ptr.resize(nthr);
        dataGlob2Ptr.resize(nthr);

        rowStarts = VectorView<int>(rowStartsPtr.get(), nthr);
        rowEnds = VectorView<int>(rowEndsPtr.get(), nthr);

#pragma omp parallel num_threads(nthr)
        {
            checkNumThreads(nthr);

            int tid = omp_get_thread_num();
            VectorView<int>& innerIndexes = innerIndexesGlob[tid];
            VectorView<int>& outerIndexes = outerIndexesGlob[tid];
            VectorView<T1>& data1 = dataGlob1[tid];
            VectorView<T2>& data2 = dataGlob2[tid];

            const other_t* val = A.valuePtr();
            const int* inner = A.innerIndexPtr();
            const int* outer = A.outerIndexPtr();

            const int rowStart = thread_partitioned_mat_impl::findBestPos(A, nthr * myproc + tid, nthr * nprocs);
            const int rowEnd = thread_partitioned_mat_impl::findBestPos(A, nthr * myproc + tid + 1, nthr * nprocs);
            rowStarts[tid] = rowStart;
            rowEnds[tid] = rowEnd;

            timer::FlatTimer timerMemory("memory allocations");

            innerIndexesGlobPtr[tid] = SmartPtr<int>(outer[rowEnd] - outer[rowStart]);
            outerIndexesGlobPtr[tid] = SmartPtr<int>(rowEnd - rowStart + 1);
            dataGlob1Ptr[tid] = SmartPtr<T1>(outer[rowEnd] - outer[rowStart]);
            dataGlob2Ptr[tid] = SmartPtr<T2>(outer[rowEnd] - outer[rowStart]);

            innerIndexes = VectorView<int>(innerIndexesGlobPtr[tid].get(), outer[rowEnd] - outer[rowStart]);
            outerIndexes = VectorView<int>(outerIndexesGlobPtr[tid].get(), rowEnd - rowStart + 1);
            data1 = VectorView<T1>(dataGlob1Ptr[tid].get(), outer[rowEnd] - outer[rowStart]);
            data2 = VectorView<T2>(dataGlob2Ptr[tid].get(), outer[rowEnd] - outer[rowStart]);

            timerMemory.finish();

            timer::commonTimer timerOuter("fill outer indexes", (rowEnd + 1 - rowStart) * sizeof(outer[0]),
                                          timer::MeasureUnit::byte);
            for (int i = rowStart; i < rowEnd + 1; ++i) {
                outerIndexes[i - rowStart] = outer[i];
            }
            timerOuter.finish();

            timer::commonTimer timerCopying("copy row-block", (outer[rowEnd] - outer[rowStart]) * sizeofElem,
                                            timer::MeasureUnit::byte);
            const int dataOffset = outer[rowStart];
            for (int i = rowStart; i < rowEnd; ++i) {
                for (int j = outer[i]; j < outer[i + 1]; ++j) {
                    const other_t readVal = val[j];
                    data1[j - dataOffset] = static_cast<T1>(readVal);
                    data2[j - dataOffset] = static_cast<T2>(readVal);
                    innerIndexes[j - dataOffset] = inner[j];
                }
            }
        }
    }

    template <typename T>
    using view_t = ThreadPartitionedSparseMatrixView<T>;

    template <typename T>
    ThreadPartitionedSparseMatrixView<T> get() const {
        static_assert(std::is_same_v<T, T1> || std::is_same_v<T, T2>);
        if constexpr (std::is_same_v<T, T1>) {
            return ThreadPartitionedSparseMatrixView<T>(rowStarts, rowEnds, innerIndexesGlob, outerIndexesGlob,
                                                        dataGlob1, nnz, nthr, counts, displs, myproc);
        } else if constexpr (std::is_same_v<T, T2>) {
            return ThreadPartitionedSparseMatrixView<T>(rowStarts, rowEnds, innerIndexesGlob, outerIndexesGlob,
                                                        dataGlob2, nnz, nthr, counts, displs, myproc);
        }
    }

    SmartPtr<int> rowStartsPtr;
    SmartPtr<int> rowEndsPtr;

    std::vector<SmartPtr<int>> innerIndexesGlobPtr;
    std::vector<SmartPtr<int>> outerIndexesGlobPtr;
    std::vector<SmartPtr<T1>> dataGlob1Ptr;
    std::vector<SmartPtr<T2>> dataGlob2Ptr;

    VectorView<int> rowStarts;
    VectorView<int> rowEnds;
    std::vector<VectorView<int>> innerIndexesGlob;
    std::vector<VectorView<int>> outerIndexesGlob;
    std::vector<VectorView<T1>> dataGlob1;
    std::vector<VectorView<T2>> dataGlob2;
    std::vector<int> counts;
    std::vector<int> displs;
    int myproc = 0;
    int nnz;
    int nthr;
};

template <typename T>
struct GreedyThreadPartitionedSparseMatrixView {
    GreedyThreadPartitionedSparseMatrixView(const std::vector<int>& rowStartsIn, const std::vector<int>& rowEndsIn,
                                            const std::vector<std::vector<uint8_t>>& offsetInnerIndexesGlobIn,
                                            const std::vector<std::vector<int>>& outerIndexesGlobIn,
                                            const std::vector<std::vector<T>>& dataGlobIn,
                                            const std::array<int, 256>& colOffsetsIn, int nnzIn, int nthrIn)
        : rowStarts(rowStartsIn),
          rowEnds(rowEndsIn),
          offsetInnerIndexesGlob(offsetInnerIndexesGlobIn),
          outerIndexesGlob(outerIndexesGlobIn),
          dataGlob(dataGlobIn),
          colOffsets(colOffsetsIn),
          nnz(nnzIn),
          nthr(nthrIn) {
    }

    template <typename VectorType>
    friend void spmv(const GreedyThreadPartitionedSparseMatrixView& A, const VectorType& v, VectorType& res) {
        constexpr int64_t sizeofElem = (sizeof(T) + sizeof(A.offsetInnerIndexesGlob[0][0]));
        RECORD_TIMER_PARAMS(A.nnz * sizeofElem, timer::MeasureUnit::byte);
#pragma omp parallel num_threads(A.nthr)
        {
            checkNumThreads(A.nthr);

            const int tid = omp_get_thread_num();
            const std::vector<uint8_t>& offsetInnerIndexes = A.offsetInnerIndexesGlob[tid];
            const std::vector<int>& outerIndexes = A.outerIndexesGlob[tid];
            const std::vector<T>& data = A.dataGlob[tid];
            const int rowStart = A.rowStarts[tid];
            const int rowEnd = A.rowEnds[tid];

            timer::FlatTimer timerOMP("OMP section", (outerIndexes.back() - outerIndexes.front()) * sizeofElem,
                                      timer::MeasureUnit::byte);

            for (int i = rowStart; i < rowEnd; ++i) {
                double sum = 0.0;
                const int localRow = i - rowStart;
                const int dataOffset = outerIndexes[0];
                const int start = outerIndexes[localRow] - dataOffset;
                const int end = outerIndexes[localRow + 1] - dataOffset;
#pragma omp simd
                for (int j = start; j < end; ++j) {
                    const int offset = A.colOffsets[offsetInnerIndexes[j]];
                    const int col = i + offset;
                    sum += static_cast<double>(data[j]) * static_cast<double>(v[col]);
                }
                res[i] = static_cast<T>(sum);
            }
        }
    }

    const std::vector<int>& rowStarts;
    const std::vector<int>& rowEnds;
    const std::vector<std::vector<uint8_t>>& offsetInnerIndexesGlob;
    const std::vector<std::vector<int>>& outerIndexesGlob;
    const std::vector<std::vector<T>>& dataGlob;
    const std::array<int, 256>& colOffsets;
    int nnz;
    int nthr;
};

template <typename T1, typename T2>
struct GreedyThreadPartitionedSparseMatrixArray {
   public:
    template <typename other_t>
    GreedyThreadPartitionedSparseMatrixArray(const Eigen::SparseMatrix<other_t, MAJOR>& A) {
        constexpr int64_t sizeofElem =
            (std::max(sizeof(T1) + sizeof(T2), sizeof(other_t)) + std::max(sizeof(int), sizeof(A.innerIndexPtr()[0])));
        RECORD_TIMER_PARAMS(A.nonZeros() * sizeofElem, timer::MeasureUnit::byte);
        nnz = A.nonZeros();

        const int offsetsCount = thread_partitioned_mat_impl::SetOffsets(A, colOffsets);
        nthr = omp_get_max_threads();
        rowStarts.resize(nthr);
        rowEnds.resize(nthr);
        offsetInnerIndexesGlob.resize(nthr);
        outerIndexesGlob.resize(nthr);
        dataGlob1.resize(nthr);
        dataGlob2.resize(nthr);

#pragma omp parallel num_threads(nthr)
        {
            checkNumThreads(nthr);

            int tid = omp_get_thread_num();
            std::vector<uint8_t>& offsetInnerIndexes = offsetInnerIndexesGlob[tid];
            std::vector<int>& outerIndexes = outerIndexesGlob[tid];
            std::vector<T1>& data1 = dataGlob1[tid];
            std::vector<T2>& data2 = dataGlob2[tid];

            const other_t* val = A.valuePtr();
            const int* inner = A.innerIndexPtr();
            const int* outer = A.outerIndexPtr();

            const int rowStart = thread_partitioned_mat_impl::findBestPos(A, tid, nthr);
            const int rowEnd = thread_partitioned_mat_impl::findBestPos(A, tid + 1, nthr);
            rowStarts[tid] = rowStart;
            rowEnds[tid] = rowEnd;

            outerIndexes.resize(rowEnd - rowStart + 1);
            offsetInnerIndexes.resize(outer[rowEnd] - outer[rowStart]);
            data1.resize(outer[rowEnd] - outer[rowStart]);
            data2.resize(outer[rowEnd] - outer[rowStart]);

            for (int i = rowStart; i < rowEnd + 1; ++i) {
                outerIndexes[i - rowStart] = outer[i];
            }

            timer::commonTimer timerCopying("copy row-block", (outer[rowEnd] - outer[rowStart]) * sizeofElem,
                                            timer::MeasureUnit::byte);
            const int dataOffset = outer[rowStart];
            for (int i = rowStart; i < rowEnd; ++i) {
                for (int j = outer[i]; j < outer[i + 1]; ++j) {
                    const other_t readVal = val[j];
                    data1[j - dataOffset] = static_cast<T1>(readVal);
                    data2[j - dataOffset] = static_cast<T2>(readVal);

                    const int offset = inner[j] - i;
                    const int* pos = std::find(colOffsets.data(), colOffsets.data() + offsetsCount, offset);
                    const int offsetIndex = (pos - colOffsets.data());
                    assert(offsetIndex < offsetsCount);
                    offsetInnerIndexes[j - dataOffset] = offsetIndex;
                }
            }
        }
    }

    template <typename T>
    using view_t = GreedyThreadPartitionedSparseMatrixView<T>;

    template <typename T>
    GreedyThreadPartitionedSparseMatrixView<T> get() const {
        static_assert(std::is_same_v<T, T1> || std::is_same_v<T, T2>);
        if constexpr (std::is_same_v<T, T1>) {
            return GreedyThreadPartitionedSparseMatrixView<T>(rowStarts, rowEnds, offsetInnerIndexesGlob,
                                                              outerIndexesGlob, dataGlob1, colOffsets, nnz, nthr);
        } else if constexpr (std::is_same_v<T, T2>) {
            return GreedyThreadPartitionedSparseMatrixView<T>(rowStarts, rowEnds, offsetInnerIndexesGlob,
                                                              outerIndexesGlob, dataGlob2, colOffsets, nnz, nthr);
        }
    }

    std::array<int, 256> colOffsets;
    std::vector<int> rowStarts;
    std::vector<int> rowEnds;
    std::vector<std::vector<uint8_t>> offsetInnerIndexesGlob;
    std::vector<std::vector<int>> outerIndexesGlob;
    std::vector<std::vector<T1>> dataGlob1;
    std::vector<std::vector<T2>> dataGlob2;
    int nnz;
    int nthr;
};
