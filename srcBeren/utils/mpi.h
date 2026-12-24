#pragma once

#include <mpi.h>

namespace Mpi {
inline int num_procs() {
    int res;
    MPI_Comm_size(MPI_COMM_WORLD, &res);
    return res;
}

inline int proc_rank() {
    int res;
    MPI_Comm_rank(MPI_COMM_WORLD, &res);
    return res;
}

// template <typename T>
// struct MpiAllocator {
//     MpiAllocator(int64_t size) {
//         const int rank = proc_rank();

//         const int64_t local_bytes = rank == 0 ? size * sizeof(T) : 0;

//         MPI_Win_allocate_shared(local_bytes, 128, MPI_INFO_NULL, MPI_COMM_WORLD, &data, &win);

//         MPI_Aint query_size;
//         int disp_unit;
//         double* rank0_data = NULL;
//         MPI_Win_shared_query(win, 0, &query_size, &disp_unit, &data);
//     }

//     ~MpiAllocator() {
//         MPI_Win_free(&win);
//     }

//     operator T*() {
//         return data;
//     }

//     T* data;
//     MPI_Win win;
// };

inline void empty_free(void*) noexcept {};

template <typename T>
struct SmartPtrMpi : public std::unique_ptr<T[], decltype(&std::free)> {
    static constexpr int64_t memoryAlign = 128;

    static int64_t adjustAllocSize(int64_t minSize) {
        return (minSize + memoryAlign - 1) / memoryAlign * memoryAlign;
    }

    using basePtr = std::unique_ptr<T[], decltype(&std::free)>;

    SmartPtrMpi() : basePtr(nullptr, empty_free), size(0) {
    }

    SmartPtrMpi(SmartPtrMpi&& other) : basePtr(std::move(other)), size(other.size) {
        MPI_Win_free(&win);
        std::swap(win, other.win);

        other.size = 0;
    }

    SmartPtrMpi(int64_t sizeIn) : basePtr(nullptr, empty_free), size(sizeIn) {
        const int64_t requestedSize = adjustAllocSize(sizeof(T) * sizeIn);
        const int rank = proc_rank();

        const int64_t local_bytes = rank == 0 ? requestedSize : 0;

        T* data;
        MPI_Win_allocate_shared(local_bytes, 128, MPI_INFO_NULL, MPI_COMM_WORLD, &data, &win);

        MPI_Aint query_size;
        int disp_unit;
        MPI_Win_shared_query(win, 0, &query_size, &disp_unit, &data);

        basePtr::operator=(basePtr(data, empty_free));
    }

    T& operator()(int64_t ix) {
        assert(ix >= 0 && ix < size);
        return get()[ix];
    }

    T& operator[](int64_t ix) {
        assert(ix >= 0 && ix < size);
        return get()[ix];
    }

    const T& operator()(int64_t ix) const {
        assert(ix >= 0 && ix < size);
        return get()[ix];
    }

    const T& operator[](int64_t ix) const {
        assert(ix >= 0 && ix < size);
        return get()[ix];
    }

    SmartPtrMpi& operator=(SmartPtrMpi&& other) {
        basePtr::operator=(std::move(other));
        size = other.size;
        MPI_Win_free(&win);
        std::swap(win, other.win);
        other.size = 0;
        return *this;
    }

    T* get() {
        return basePtr::get();
    }

    const T* get() const {
        return basePtr::get();
    }

    ~SmartPtrMpi() {
        MPI_Win_free(&win);
    }

    int64_t rows() const {
        return size;
    }

    int64_t size;
    MPI_Win win = MPI_WIN_NULL;
};

}   // namespace Mpi
