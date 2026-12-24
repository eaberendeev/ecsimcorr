#include "solverSLE.h"

#include <omp.h>

#include <algorithm>
#include <cstring>
#include <optional>
#include <vector>

#include "utils/containers.h"
#include "utils/mpi_comm.h"
#include "utils/sparse.h"
#include "utils/thread_partitioned_matrix.h"

namespace mpi_solver {

template <typename T>
struct DistVector {
    using value_type = T;
    size_t n = 0;
    size_t halo = 0;
    std::vector<T> data;

    DistVector() = default;
    explicit DistVector(size_t n_, size_t halo_ = 0) : n(n_), halo(halo_), data(n_ + halo_) {
    }

    size_t size() const noexcept {
        return n;
    }
    size_t rows() const noexcept {
        return n;
    }
    void resize_local(size_t n_, size_t halo_ = 0) {
        n = n_;
        halo = halo_;
        data.resize(n_ + halo_);
    }
    T& operator[](size_t i) noexcept {
        return data[i];
    }
    const T& operator[](size_t i) const noexcept {
        return data[i];
    }
    T& operator()(int i) noexcept {
        return data[i];
    }
    const T& operator()(int i) const noexcept {
        return data[i];
    }
};

template <typename V>
struct is_dist_vector : std::false_type {};
template <typename T>
struct is_dist_vector<DistVector<T>> : std::true_type {};

template <class V>
struct KrylovWorkspace {
    V r, r0, v, p, y, z, s, t;

    explicit KrylovWorkspace(size_t n) : r(n), r0(n), v(n), p(n), y(n), z(n), s(n), t(n) {
    }

    KrylovWorkspace(size_t n, size_t halo)
        : r(n, halo), r0(n, halo), v(n, halo), p(n, halo), y(n, halo), z(n, halo), s(n, halo), t(n, halo) {
    }
};

struct MpiMatrixLayout {
    const Operator* A = nullptr;
    int rank = 0;
    int nprocs = 1;
    int n = 0;          // global number of columns / unknowns
    int start = 0;      // global unknown offset of this rank
    int end = 0;
    int local_n = 0;
    int row_base = 0;   // 0 when matrix stores only owned rows [0..local_n), else `start`
    bool local_rows = false;
    int halo_size = 0;
    int serve_total = 0;
    std::vector<int> counts;
    std::vector<int> displs;
    std::vector<int> halo_map;   // global col -> halo slot [0, halo_size), or -1
    std::vector<int> inner;      // local remapped columns: [0, local_n) or local_n + halo slot
    std::vector<int> req_counts;
    std::vector<int> req_displs;
    std::vector<int> serve_counts;
    std::vector<int> serve_displs;
    std::vector<int> serve_local;
    std::vector<float> float_values;

    // Reusable solver scratch vectors to avoid per-solve allocations & page faults.
    mutable DistVector<double> scratch_rhs;
    mutable DistVector<double> scratch_x;
    mutable DistVector<double> scratch_res;
    mutable DistVector<float> scratch_corr_rhs;
    mutable DistVector<float> scratch_corr;
    mutable std::optional<KrylovWorkspace<DistVector<float>>> scratch_work_f;
    mutable std::optional<KrylovWorkspace<DistVector<double>>> scratch_work_d;
    mutable std::vector<double> scratch_send_d;
    mutable std::vector<float> scratch_send_f;

    template <typename T>
    std::vector<T>& send_scratch() const {
        if constexpr (std::is_same_v<T, float>) {
            return scratch_send_f;
        } else {
            return scratch_send_d;
        }
    }

    KrylovWorkspace<DistVector<double>>& ensure_work_d() const {
        const size_t ln = static_cast<size_t>(local_n);
        const size_t hn = static_cast<size_t>(halo_size);
        if (!scratch_work_d || scratch_work_d->r.size() != ln || scratch_work_d->r.halo != hn) {
            scratch_work_d.emplace(ln, hn);
        }
        return *scratch_work_d;
    }

    void ensure_scratch(bool mixed) const {
        const size_t ln = static_cast<size_t>(local_n);
        const size_t hn = static_cast<size_t>(halo_size);
        if (scratch_rhs.size() != ln || scratch_rhs.halo != hn) {
            scratch_rhs.resize_local(ln, hn);
            scratch_x.resize_local(ln, hn);
            scratch_res.resize_local(ln, hn);
        }
        if (scratch_send_d.size() != static_cast<size_t>(serve_total)) {
            scratch_send_d.resize(static_cast<size_t>(serve_total));
        }
        if (mixed) {
            if (scratch_corr_rhs.size() != ln || scratch_corr_rhs.halo != hn) {
                scratch_corr_rhs.resize_local(ln, hn);
                scratch_corr.resize_local(ln, hn);
            }
            if (!scratch_work_f || scratch_work_f->r.size() != ln || scratch_work_f->r.halo != hn) {
                scratch_work_f.emplace(ln, hn);
            }
            if (scratch_send_f.size() != static_cast<size_t>(serve_total)) {
                scratch_send_f.resize(static_cast<size_t>(serve_total));
            }
        }
    }

    MpiMatrixLayout(const Operator& matrix, bool mixed, const std::vector<int>& cuts = {},
                    bool is_local_rows = false)
        : A(&matrix), local_rows(is_local_rows) {
        rank = Mpi::proc_rank();
        nprocs = Mpi::num_procs();
        n = A->cols();
        counts.resize(nprocs);
        displs.resize(nprocs);
        for (int r = 0; r < nprocs; ++r) {
            const int begin = cuts.empty() ? thread_partitioned_mat_impl::findBestPos(*A, r, nprocs) : cuts[r];
            const int finish = cuts.empty() ? thread_partitioned_mat_impl::findBestPos(*A, r + 1, nprocs) : cuts[r + 1];
            displs[r] = begin;
            counts[r] = finish - begin;
        }
        start = displs[rank];
        end = start + counts[rank];
        local_n = end - start;
        row_base = local_rows ? 0 : start;
        assert(row_base + local_n <= A->rows() && "matrix must contain all owned rows for this rank");
        const int* outer = A->outerIndexPtr();
        const int* global_inner = A->innerIndexPtr();

        req_counts.resize(nprocs, 0);
        req_displs.resize(nprocs + 1, 0);
        serve_counts.resize(nprocs, 0);
        serve_displs.resize(nprocs + 1, 0);

        if (nprocs > 1) {
            std::vector<int> off_cols;
            {
                const int nthr = omp_get_max_threads();
                std::vector<std::vector<int>> thread_cols(nthr);
                std::vector<uint8_t> seen(static_cast<size_t>(n), 0);
#pragma omp parallel num_threads(nthr)
                {
                    const int tid = omp_get_thread_num();
                    auto& cols = thread_cols[tid];
                    cols.reserve(1024);
#pragma omp for schedule(dynamic, 2048)
                    for (int r = 0; r < local_n; ++r) {
                        const int mat_row = row_base + r;
                        for (int j = outer[mat_row]; j < outer[mat_row + 1]; ++j) {
                            const int col = global_inner[j];
                            if (col < start || col >= end) {
                                if (__atomic_exchange_n(&seen[col], static_cast<uint8_t>(1), __ATOMIC_RELAXED) == 0) {
                                    cols.push_back(col);
                                }
                            }
                        }
                    }
                }
                size_t total_off = 0;
                for (const auto& cols : thread_cols) {
                    total_off += cols.size();
                }
                off_cols.reserve(total_off);
                for (const auto& cols : thread_cols) {
                    off_cols.insert(off_cols.end(), cols.begin(), cols.end());
                }
                std::sort(off_cols.begin(), off_cols.end());
            }
            std::vector<std::vector<int>> requested(nprocs);
            for (int col : off_cols) {
                const int owner =
                    static_cast<int>(std::upper_bound(displs.begin(), displs.end(), col) - displs.begin()) - 1;
                assert(owner >= 0 && owner < nprocs && owner != rank);
                requested[owner].push_back(col);
            }
            halo_map.assign(static_cast<size_t>(n), -1);
            std::vector<int> halo_cols;
            halo_cols.reserve(off_cols.size());
            int halo_count = 0;
            for (int owner = 0; owner < nprocs; ++owner) {
                const auto& cols = requested[owner];
                req_counts[owner] = static_cast<int>(cols.size());
                for (int col : cols) {
                    halo_map[col] = halo_count++;
                    halo_cols.push_back(col);
                }
            }
            halo_size = halo_count;
            for (int r = 0; r < nprocs; ++r) {
                req_displs[r + 1] = req_displs[r] + req_counts[r];
            }
            MPI_Alltoall(req_counts.data(), 1, MPI_INT, serve_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
            for (int r = 0; r < nprocs; ++r) {
                serve_displs[r + 1] = serve_displs[r] + serve_counts[r];
            }
            serve_total = serve_displs[nprocs];
            std::vector<int> incoming(static_cast<size_t>(serve_total));
            MPI_Alltoallv(halo_cols.data(), req_counts.data(), req_displs.data(), MPI_INT, incoming.data(),
                          serve_counts.data(), serve_displs.data(), MPI_INT, MPI_COMM_WORLD);
            serve_local.resize(static_cast<size_t>(serve_total));
            for (int i = 0; i < serve_total; ++i) {
                assert(incoming[i] >= start && incoming[i] < end);
                serve_local[i] = incoming[i] - start;
            }
        }

        bind_subpattern(matrix, mixed);
    }

    // Bind a matrix whose sparsity pattern on owned rows is a subset of the
    // superset pattern used to construct this layout (no MPI communication needed).
    void bind_subpattern(const Operator& matrix, bool mixed) {
        A = &matrix;
        assert(A->cols() == n && row_base + local_n <= A->rows());
        const int* outer = A->outerIndexPtr();
        const int* global_inner = A->innerIndexPtr();
        const double* global_values = A->valuePtr();
        const int inner_start = outer[row_base];
        const int local_nnz = outer[row_base + local_n] - inner_start;

        inner.resize(static_cast<size_t>(local_nnz));
        if (mixed) {
            float_values.resize(static_cast<size_t>(local_nnz));
        }
        int* __restrict__ innerp = inner.data();
        const int* __restrict__ hmap = halo_map.data();
        const int ln = local_n;
        float* __restrict__ fvals = float_values.data();

        if (nprocs == 1) {
#pragma omp parallel for schedule(static)
            for (int idx = 0; idx < local_nnz; ++idx) {
                innerp[idx] = global_inner[inner_start + idx];
                if (mixed) {
                    fvals[idx] = static_cast<float>(global_values[inner_start + idx]);
                }
            }
        } else {
#pragma omp parallel for schedule(static)
            for (int idx = 0; idx < local_nnz; ++idx) {
                const int col = global_inner[inner_start + idx];
                if (col >= start && col < end) {
                    innerp[idx] = col - start;
                } else {
                    assert(hmap[col] >= 0 && "subpattern column missing from cached halo map");
                    innerp[idx] = ln + hmap[col];
                }
                if (mixed) {
                    fvals[idx] = static_cast<float>(global_values[inner_start + idx]);
                }
            }
        }
    }

    void copy_to_local(const Field3d& full, DistVector<double>& local) const {
        if (local.size() != static_cast<size_t>(local_n) || local.halo != static_cast<size_t>(halo_size)) {
            local.resize_local(static_cast<size_t>(local_n), static_cast<size_t>(halo_size));
        }
        const bool already_local = (full.rows() == local_n && local_n != n);
        const double* __restrict__ src = full.data().data() + (already_local ? 0 : start);
        double* __restrict__ dst = local.data.data();
#pragma omp parallel for schedule(static) if (local_n >= 16384)
        for (int i = 0; i < local_n; ++i) {
            dst[i] = src[i];
        }
    }

    void copy_from_local(const DistVector<double>& local, Field3d& full) const {
        double* __restrict__ data = full.data().data();
        const double* __restrict__ src = local.data.data();
        const bool already_local = (full.rows() == local_n && local_n != n);
        const int offset = already_local ? 0 : start;
#pragma omp parallel for schedule(static) if (local_n >= 16384)
        for (int i = 0; i < local_n; ++i) {
            data[offset + i] = src[i];
        }
        if (nprocs == 1 || already_local) {
            return;
        }
        std::vector<MPI_Request> requests;
        requests.reserve(2 * (nprocs - 1));
        for (int r = 0; r < nprocs; ++r) {
            if (r == rank || counts[r] == 0) {
                continue;
            }
            MPI_Request req;
            MPI_Irecv(data + displs[r], counts[r], MPI_DOUBLE, r, 201, MPI_COMM_WORLD, &req);
            requests.push_back(req);
        }
        for (int r = 0; r < nprocs; ++r) {
            if (r == rank || local_n == 0) {
                continue;
            }
            MPI_Request req;
            MPI_Isend(data + start, local_n, MPI_DOUBLE, r, 201, MPI_COMM_WORLD, &req);
            requests.push_back(req);
        }
        MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
    }
};

template <typename T>
struct MpiMatrixView {
    const MpiMatrixLayout* L;
    std::vector<T>& send_buf;

    explicit MpiMatrixView(const MpiMatrixLayout& layout)
        : L(&layout), send_buf(layout.template send_scratch<T>()) {
    }

    void spmv(const DistVector<T>& v, DistVector<T>& res) const {
        const int* outer = L->A->outerIndexPtr();
        const int row_base = L->row_base;
        const int inner_start = outer[row_base];
        const double* dvals = L->A->valuePtr();
        const float* fvals = L->float_values.data();
        T* xp = const_cast<T*>(v.data.data());
        if (L->nprocs > 1) {
#pragma omp parallel for schedule(static) if (L->serve_total >= 16384)
            for (int i = 0; i < L->serve_total; ++i) {
                send_buf[i] = v.data[L->serve_local[i]];
            }
            const int nprocs = L->nprocs;
            const int rank = L->rank;
            std::vector<MPI_Request> requests;
            requests.reserve(2 * (nprocs - 1));
            for (int r = 0; r < nprocs; ++r) {
                if (r == rank || L->req_counts[r] == 0) {
                    continue;
                }
                MPI_Request req;
                MPI_Irecv(xp + L->local_n + L->req_displs[r], L->req_counts[r], Mpi::datatype<T>(), r, 301,
                          MPI_COMM_WORLD, &req);
                requests.push_back(req);
            }
            for (int r = 0; r < nprocs; ++r) {
                if (r == rank || L->serve_counts[r] == 0) {
                    continue;
                }
                MPI_Request req;
                MPI_Isend(send_buf.data() + L->serve_displs[r], L->serve_counts[r], Mpi::datatype<T>(), r, 301,
                          MPI_COMM_WORLD, &req);
                requests.push_back(req);
            }
            if (!requests.empty()) {
                MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
            }
        }
        if (res.size() != static_cast<size_t>(L->local_n)) {
            res.resize_local(static_cast<size_t>(L->local_n), static_cast<size_t>(L->halo_size));
        }
        const T* vals;
        if constexpr (std::is_same_v<T, float>) {
            vals = fvals;
        } else {
            vals = dvals + inner_start;
        }
        const T* xconst = xp;
        const int* innerp = L->inner.data();
        T* resp = res.data.data();
        const int local_n = L->local_n;
        const int nthr = omp_get_max_threads();
#pragma omp parallel num_threads(nthr)
        {
            const int tid = omp_get_thread_num();
            // Plasma rows can be much wider than vacuum rows; balance by nnz.
            const int team = omp_get_num_threads();
            const auto split = [&](int part) {
                if (part == 0 || part == team) {
                    return part == 0 ? 0 : local_n;
                }
                const int target = inner_start + int64_t(outer[row_base + local_n] - inner_start) * part / team;
                return int(std::lower_bound(outer + row_base, outer + row_base + local_n, target) - (outer + row_base));
            };
            const int r0 = split(tid);
            const int r1 = split(tid + 1);
            for (int r = r0; r < r1; ++r) {
                const int row = row_base + r;
                const int begin = outer[row] - inner_start;
                const int finish = outer[row + 1] - inner_start;
                double sum = 0.0;
#pragma omp simd
                for (int j = begin; j < finish; ++j) {
                    sum += static_cast<double>(vals[j]) * static_cast<double>(xconst[innerp[j]]);
                }
                resp[r] = static_cast<T>(sum);
            }
        }
    }
};

template <typename T>
void spmv(const MpiMatrixView<T>& A, const DistVector<T>& v, DistVector<T>& res) {
    RECORD_TIMER;
    A.spmv(v, res);
}

template <typename V, typename T>
inline void vec_fill(V& x, T value) {
    if constexpr (is_dist_vector<V>::value) {
        const int n = static_cast<int>(x.size());
        if (n >= 16 * 1024) {
#pragma omp parallel for simd schedule(static)
            for (int i = 0; i < n; ++i) {
                x.data[i] = value;
            }
        } else {
#pragma omp simd
            for (int i = 0; i < n; ++i) {
                x.data[i] = value;
            }
        }
    } else {
        blas::fill(x, value);
    }
}

template <typename VX, typename VY>
inline void vec_copy(const VX& x, VY& y) {
    if constexpr (is_dist_vector<VX>::value && is_dist_vector<VY>::value) {
        assert(x.size() == y.size());
        const int n = static_cast<int>(x.size());
        if (n >= 16 * 1024) {
#pragma omp parallel for simd schedule(static)
            for (int i = 0; i < n; ++i) {
                y.data[i] = static_cast<typename VY::value_type>(x.data[i]);
            }
        } else {
#pragma omp simd
            for (int i = 0; i < n; ++i) {
                y.data[i] = static_cast<typename VY::value_type>(x.data[i]);
            }
        }
    } else {
        blas::copy(x, y);
    }
}

template <typename V, typename T>
inline void vec_scale(V& x, T coeff) {
    if constexpr (is_dist_vector<V>::value) {
        const int n = static_cast<int>(x.size());
        if (n >= 16 * 1024) {
#pragma omp parallel for simd schedule(static)
            for (int i = 0; i < n; ++i) {
                x.data[i] *= coeff;
            }
        } else {
#pragma omp simd
            for (int i = 0; i < n; ++i) {
                x.data[i] *= coeff;
            }
        }
    } else {
        blas::scale(x, coeff);
    }
}

template <typename T, typename VX, typename VY>
inline void vec_axpby(T alpha, const VX& x, T beta, VY& y) {
    if constexpr (is_dist_vector<VX>::value && is_dist_vector<VY>::value) {
        assert(x.size() == y.size());
        const int n = static_cast<int>(x.size());
        const double a = static_cast<double>(alpha);
        const double b = static_cast<double>(beta);
        if (n >= 16 * 1024) {
#pragma omp parallel for simd schedule(static)
            for (int i = 0; i < n; ++i) {
                y.data[i] = static_cast<typename VY::value_type>(a * x.data[i] + b * y.data[i]);
            }
        } else {
#pragma omp simd
            for (int i = 0; i < n; ++i) {
                y.data[i] = static_cast<typename VY::value_type>(a * x.data[i] + b * y.data[i]);
            }
        }
    } else {
        blas::axpby(alpha, x, beta, y);
    }
}

template <typename V>
inline double vec_squaredNorm(const V& x) {
    if constexpr (is_dist_vector<V>::value) {
        double sum = 0.0;
        const int n = static_cast<int>(x.size());
        if (n >= 16 * 1024) {
#pragma omp parallel for simd reduction(+ : sum) schedule(static)
            for (int i = 0; i < n; ++i) {
                const double v = static_cast<double>(x.data[i]);
                sum += v * v;
            }
        } else {
#pragma omp simd reduction(+ : sum)
            for (int i = 0; i < n; ++i) {
                const double v = static_cast<double>(x.data[i]);
                sum += v * v;
            }
        }
        Mpi::allreduce_sum(sum);
        return sum;
    } else {
        return blas::squaredNorm(x);
    }
}

template <typename VX, typename VY>
inline double vec_dot(const VX& x, const VY& y) {
    if constexpr (is_dist_vector<VX>::value && is_dist_vector<VY>::value) {
        assert(x.size() == y.size());
        double sum = 0.0;
        const int n = static_cast<int>(x.size());
        if (n >= 16 * 1024) {
#pragma omp parallel for simd reduction(+ : sum) schedule(static)
            for (int i = 0; i < n; ++i) {
                sum += static_cast<double>(x.data[i]) * static_cast<double>(y.data[i]);
            }
        } else {
#pragma omp simd reduction(+ : sum)
            for (int i = 0; i < n; ++i) {
                sum += static_cast<double>(x.data[i]) * static_cast<double>(y.data[i]);
            }
        }
        Mpi::allreduce_sum(sum);
        return sum;
    } else {
        return blas::dot(x, y);
    }
}

template <typename VX, typename VY>
inline double vec_normalizedDot(const VX& x, const VY& y) {
    if constexpr (is_dist_vector<VX>::value && is_dist_vector<VY>::value) {
        assert(x.size() == y.size());
        double dot = 0.0, norm = 0.0;
        const int n = static_cast<int>(x.size());
        if (n >= 16 * 1024) {
#pragma omp parallel for simd reduction(+ : dot, norm) schedule(static)
            for (int i = 0; i < n; ++i) {
                const double a = static_cast<double>(x.data[i]);
                const double b = static_cast<double>(y.data[i]);
                dot += a * b;
                norm += a * a;
            }
        } else {
#pragma omp simd reduction(+ : dot, norm)
            for (int i = 0; i < n; ++i) {
                const double a = static_cast<double>(x.data[i]);
                const double b = static_cast<double>(y.data[i]);
                dot += a * b;
                norm += a * a;
            }
        }
        double values[2] = {dot, norm};
        Mpi::allreduce_sum(values, 2);
        return values[1] == 0.0 ? 0.0 : values[0] / values[1];
    } else {
        return blas::normalizedDot(x, y);
    }
}

}   // namespace mpi_solver

using mpi_solver::DistVector;
using mpi_solver::KrylovWorkspace;
using mpi_solver::MpiMatrixLayout;
using mpi_solver::MpiMatrixView;
using mpi_solver::vec_axpby;
using mpi_solver::vec_copy;
using mpi_solver::vec_dot;
using mpi_solver::vec_fill;
using mpi_solver::vec_normalizedDot;
using mpi_solver::vec_scale;
using mpi_solver::vec_squaredNorm;

template <bool zero_guess = false, bool unit_diag = false, typename OperatorType, typename VectorType>
bool bicgstab_iteration_impl(const OperatorType& A, const VectorType& rhs, VectorType& x,
                             const VectorType* diagonal, size_t& iters, double& tol_error, double& divergenceNorm,
                             KrylovWorkspace<VectorType>* work = nullptr) {
    RECORD_TIMER;

    using std::abs;
    using std::sqrt;
    const double tol = tol_error;
    const int maxIters = iters;
    const int n = static_cast<int>(x.size());

    using base_t = std::remove_reference_t<decltype(x[0])>;

    std::optional<KrylovWorkspace<VectorType>> own;
    if (!work) {
        if constexpr (mpi_solver::is_dist_vector<VectorType>::value) {
            work = &own.emplace(x.size(), x.halo);
        } else {
            work = &own.emplace(x.size());
        }
    }
    auto& [r, r0, v, p, y, z, s, t] = *work;
    if constexpr (zero_guess) {
        vec_copy(rhs, r);
    } else {
        spmv(A, x, r);
        vec_axpby(base_t{1}, rhs, base_t{-1}, r);
    }

    vec_copy(r, r0);
    double r0_sqnorm = vec_squaredNorm(r0);
    const double rhs_sqnorm = zero_guess ? r0_sqnorm : vec_squaredNorm(rhs);
    if (rhs_sqnorm == 0) {
        vec_fill(x, base_t{0});
        iters = 0;
        tol_error = 0.0;
        divergenceNorm = 0.0;
        return true;
    }
    double rho = 1;
    double alpha = 1;
    double w = 1;
    vec_fill(v, base_t{0});
    vec_fill(p, base_t{0});
    const double tol2 = tol * tol * rhs_sqnorm;
    const double eps2 = Eigen::NumTraits<double>::epsilon() * Eigen::NumTraits<double>::epsilon();
    int i = 0;

    double rSquared = r0_sqnorm;
    while (std::isfinite(rSquared) && rSquared > tol2 && i < maxIters) {
        timer::FlatTimer loopTimer("single iteration", i);

        double rho_old = rho;
        rho = vec_dot(r0, r);
        if (abs(rho) < eps2 * r0_sqnorm) {
            spmv(A, x, r);
            vec_axpby(base_t{1}, rhs, base_t{-1}, r);
            vec_copy(r, r0);
            rho = r0_sqnorm = vec_squaredNorm(r);
            rho_old = 1.0;
            alpha = 1.0;
            w = 1.0;
            vec_fill(p, base_t{0});
            vec_fill(v, base_t{0});
        }
        if (!std::isfinite(rho) || rho == 0.0 || rho_old == 0.0 || w == 0.0) {
            break;
        }
        const double beta = (rho / rho_old) * (alpha / w);
        if (!std::isfinite(beta)) {
            break;
        }

        timer::FlatTimer timerOmp1("OMP section 1", n * sizeof(p[0]) * (unit_diag ? 3 : 4), timer::MeasureUnit::byte);
        if constexpr (unit_diag) {
#pragma omp parallel for simd if (n >= 16384)
            for (int k = 0; k < n; k++) {
                p(k) = r(k) + beta * (p(k) - w * v(k));
            }
        } else {
            const VectorType& diag = *diagonal;
#pragma omp parallel for simd if (n >= 16384)
            for (int k = 0; k < n; k++) {
                p(k) = r(k) + beta * (p(k) - w * v(k));
                y(k) = p(k) / diag(k);
            }
        }
        timerOmp1.finish();

        const VectorType& p_precond = unit_diag ? p : y;
        spmv(A, p_precond, v);

        const double denominator = vec_dot(r0, v);
        if (!std::isfinite(denominator) || denominator == 0.0) {
            break;
        }
        alpha = rho / denominator;
        if (!std::isfinite(alpha)) {
            break;
        }

        timer::FlatTimer timerOmp2("OMP section 2", n * sizeof(s[0]) * (unit_diag ? 3 : 4), timer::MeasureUnit::byte);
        if constexpr (unit_diag) {
#pragma omp parallel for simd if (n >= 16384)
            for (int k = 0; k < n; k++) {
                s(k) = r(k) - alpha * v(k);
            }
        } else {
            const VectorType& diag = *diagonal;
#pragma omp parallel for simd if (n >= 16384)
            for (int k = 0; k < n; k++) {
                s(k) = r(k) - alpha * v(k);
                z(k) = s(k) / diag(k);
            }
        }
        timerOmp2.finish();

        const double sSquared = vec_squaredNorm(s);
        if (std::isfinite(sSquared) && sSquared <= tol2) {
#pragma omp parallel for simd if (n >= 16384)
            for (int j = 0; j < n; ++j) {
                x(j) += alpha * p_precond(j);
            }
            ++i;
            break;
        }
        if (!std::isfinite(sSquared)) {
            break;
        }
        const VectorType& s_precond = unit_diag ? s : z;
        spmv(A, s_precond, t);

        w = vec_normalizedDot(t, s);
        if (!std::isfinite(w) || w == 0.0) {
            break;
        }

        timer::FlatTimer timerOmp3("OMP section 3", n * sizeof(x[0]) * 5, timer::MeasureUnit::byte);
#pragma omp parallel for simd if (n >= 16384)
        for (int k = 0; k < n; k++) {
            x(k) += alpha * p_precond(k) + w * s_precond(k);
            r(k) = s(k) - w * t(k);
        }
        timerOmp3.finish();
        rSquared = vec_squaredNorm(r);
        ++i;
    }

    spmv(A, x, r);
    vec_axpby(base_t{1}, rhs, base_t{-1}, r);
    rSquared = vec_squaredNorm(r);
    tol_error = sqrt(rSquared / rhs_sqnorm);
    divergenceNorm = sqrt(rSquared);
    iters = i;
    return std::isfinite(rSquared) && rSquared <= tol2;
}

constexpr double correctionTolerance = 1e-2;

// Unified distributed solver (works identically for 1 and N ranks, with or without
// a diagonal preconditioner, and supports cached immutable or subpattern layouts).
template <bool unit_diag>
static bool solve_distributed(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d* diagonal,
                              size_t& iters, double& tol_error, double& divergenceNorm,
                              const std::vector<int>& cuts = {},
                              std::shared_ptr<MpiMatrixLayout>* cache = nullptr, bool is_subpattern = false,
                              bool local_rows = false) {
    RECORD_TIMER;
    const bool mixed = envOptions::useMixedPrecision();
    timer::commonTimer timerLayout("mpi layout");
    std::shared_ptr<MpiMatrixLayout> temporary;
    auto& saved = cache ? *cache : temporary;
    if (!saved) {
        saved = std::make_shared<MpiMatrixLayout>(A, mixed, cuts, local_rows);
    } else if (is_subpattern) {
        saved->bind_subpattern(A, mixed);
    }
    const auto& layout = *saved;
    timerLayout.finish();

    layout.ensure_scratch(mixed);
    const size_t local_n = static_cast<size_t>(layout.local_n);
    const size_t halo_n = static_cast<size_t>(layout.halo_size);
    DistVector<double>& rhs_d = layout.scratch_rhs;
    DistVector<double>& x_d = layout.scratch_x;
    DistVector<double> diag_d;
    layout.copy_to_local(rhs, rhs_d);
    layout.copy_to_local(x, x_d);
    if constexpr (!unit_diag) {
        layout.copy_to_local(*diagonal, diag_d);
    }
    const DistVector<double>* diag_d_ptr = unit_diag ? nullptr : &diag_d;

    const MpiMatrixView<double> full(layout);
    if (!mixed) {
        auto& work_d = layout.ensure_work_d();
        const bool ok = bicgstab_iteration_impl<false, unit_diag>(full, rhs_d, x_d, diag_d_ptr, iters, tol_error,
                                                                  divergenceNorm, &work_d);
        layout.copy_from_local(x_d, x);
        return ok;
    }

    const double rhs_norm = std::sqrt(vec_squaredNorm(rhs_d));
    if (rhs_norm == 0.0) {
        vec_fill(x_d, 0.0);
        layout.copy_from_local(x_d, x);
        iters = 0;
        tol_error = 0.0;
        divergenceNorm = 0.0;
        return true;
    }

    const MpiMatrixView<float> lower(layout);
    DistVector<float> diag_f;
    if constexpr (!unit_diag) {
        diag_f.resize_local(local_n, halo_n);
#pragma omp parallel for schedule(static) if (layout.local_n >= 16384)
        for (int i = 0; i < layout.local_n; ++i) {
            diag_f.data[i] = static_cast<float>(diag_d.data[i]);
        }
    }
    const DistVector<float>* diag_f_ptr = unit_diag ? nullptr : &diag_f;

    const double target = tol_error * rhs_norm;
    DistVector<double>& residual = layout.scratch_res;
    DistVector<float>& correction_rhs = layout.scratch_corr_rhs;
    DistVector<float>& correction = layout.scratch_corr;
    KrylovWorkspace<DistVector<float>>& work = *layout.scratch_work_f;

    const size_t float_budget = iters / 2;
    size_t used = 0;
    double previous = std::numeric_limits<double>::infinity();
    while (true) {
        timer::commonTimer timerLoop("refinement iteration");
        spmv(full, x_d, residual);
        vec_axpby(1.0, rhs_d, -1.0, residual);
        const double norm = std::sqrt(vec_squaredNorm(residual));
        if (norm <= target) {
            iters = used;
            tol_error = norm / rhs_norm;
            divergenceNorm = norm;
            layout.copy_from_local(x_d, x);
            return true;
        }
        if (used >= float_budget || !std::isfinite(norm) || norm > 0.5 * previous) {
            break;
        }
        previous = norm;
        vec_scale(residual, 1.0 / norm);
        vec_copy(residual, correction_rhs);
        vec_fill(correction, 0.0f);
        size_t correction_iters = float_budget - used;
        double correction_tol = correctionTolerance;
        bicgstab_iteration_impl<true, unit_diag>(lower, correction_rhs, correction, diag_f_ptr, correction_iters,
                                                 correction_tol, divergenceNorm, &work);
        used += correction_iters;
        if (!(correction_tol <= 0.5)) {
            break;
        }
#pragma omp parallel for schedule(static) if (layout.local_n >= 16384)
        for (int i = 0; i < layout.local_n; ++i) {
            x_d.data[i] += norm * static_cast<double>(correction.data[i]);
        }
    }
    size_t rest = iters - std::min(iters, used);
    auto& work_d = layout.ensure_work_d();
    const bool success =
        bicgstab_iteration_impl<false, unit_diag>(full, rhs_d, x_d, diag_d_ptr, rest, tol_error, divergenceNorm,
                                                  &work_d);
    iters = used + rest;
    layout.copy_from_local(x_d, x);
    return success;
}

bool bicgstab_iteration_mixed_precision(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal,
                                        size_t& iters, double& tol_error, double& divergenceNorm) {
    return solve_distributed<false>(A, rhs, x, &diagonal, iters, tol_error, divergenceNorm);
}

bool bicgstab_iteration_mixed_precision_greedy(const Operator& A, const Field3d& rhs, Field3d& x,
                                               const Field3d& diagonal, size_t& iters, double& tol_error,
                                               double& divergenceNorm) {
    return solve_distributed<false>(A, rhs, x, &diagonal, iters, tol_error, divergenceNorm);
}

template <typename VectorType>
bool bicgstab_iteration(const Operator& A, const VectorType& rhs, VectorType& x, const VectorType& diagonal,
                        size_t& iters, double& tol_error, double& divergenceNorm) {
    static_assert(std::is_same_v<VectorType, Field3d>);
    return bicgstab_iteration_mixed_precision(A, rhs, x, diagonal, iters, tol_error, divergenceNorm);
}

template bool bicgstab_iteration<Field3d>(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal,
                                          size_t& iters, double& tol_error, double& divergenceNorm);

std::shared_ptr<MpiMatrixLayout> make_matrix_layout(const Operator& pattern, const std::vector<int>& cuts,
                                                    bool local_rows) {
    return std::make_shared<MpiMatrixLayout>(pattern, envOptions::useMixedPrecision(), cuts, local_rows);
}

double solve_field_system(const Operator& A, const Field3d& rhs, Field3d& solution, const std::vector<int>& cuts,
                          std::shared_ptr<MpiMatrixLayout>* cache, bool is_subpattern, bool local_rows) {
    RECORD_TIMER;
    size_t iterations = SLE_SOLVER_MAX_ITERATIONS;
    double error = SLE_SOLVER_TOLERANCE;
    double divergence = -1;
    if (!solve_distributed<true>(A, rhs, solution, nullptr, iterations, error, divergence, cuts, cache,
                                 is_subpattern, local_rows) ||
        !std::isfinite(error)) {
        throw std::runtime_error("field solver failed after " + std::to_string(iterations) +
                                 " iterations; relative residual=" + std::to_string(error));
    }
    return divergence;
}
