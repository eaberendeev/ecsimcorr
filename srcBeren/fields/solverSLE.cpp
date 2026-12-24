#include "solverSLE.h"

#include <algorithm>
#include <optional>
#include <cstring>
#include <unordered_map>
#include <vector>
#include <omp.h>

#include "utils/containers.h"
#include "utils/mpi.h"
#include "utils/sparse.h"
#include "utils/thread_partitioned_matrix.h"

namespace mpi_solver {

inline int& dist_halo_size() {
    static int halo = 0;
    return halo;
}

template <typename T>
struct DistVector {
    using value_type = T;
    size_t n = 0;
    std::vector<T> data;

    DistVector() = default;
    explicit DistVector(size_t n_) : n(n_), data(n_ + static_cast<size_t>(dist_halo_size())) {
    }

    size_t size() const {
        return n;
    }
    size_t rows() const {
        return n;
    }
    void resize_local(size_t n_) {
        n = n_;
        data.resize(n_ + static_cast<size_t>(dist_halo_size()));
    }
    T& operator[](size_t i) {
        return data[i];
    }
    const T& operator[](size_t i) const {
        return data[i];
    }
    T& operator()(int i) {
        return data[i];
    }
    const T& operator()(int i) const {
        return data[i];
    }
};

template <typename V>
struct is_dist_vector : std::false_type {};
template <typename T>
struct is_dist_vector<DistVector<T>> : std::true_type {};

template <typename T>
inline MPI_Datatype datatype() {
    if constexpr (std::is_same_v<T, float>) {
        return MPI_FLOAT;
    } else {
        return MPI_DOUBLE;
    }
}

struct MpiMatrixLayout {
    const Operator* A = nullptr;
    int rank = 0;
    int nprocs = 1;
    int n = 0;
    int start = 0;
    int end = 0;
    int local_n = 0;
    int halo_size = 0;
    int serve_total = 0;
    std::vector<int> counts;
    std::vector<int> displs;
    std::vector<int> inner;   // local remapped columns: [0,local_n) or local_n + halo slot
    std::vector<int> req_counts;
    std::vector<int> req_displs;
    std::vector<int> serve_counts;
    std::vector<int> serve_displs;
    std::vector<int> serve_local;
    std::vector<float> float_values;

    MpiMatrixLayout(const Operator& matrix, bool mixed, const std::vector<int>& cuts = {}) : A(&matrix) {
        rank = Mpi::proc_rank();
        nprocs = Mpi::num_procs();
        n = A->rows();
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
        const int* outer = A->outerIndexPtr();
        const int* global_inner = A->innerIndexPtr();
        const int inner_start = outer[start];
        const int local_nnz = outer[end] - inner_start;

        req_counts.resize(nprocs, 0);
        req_displs.resize(nprocs + 1, 0);
        serve_counts.resize(nprocs, 0);
        serve_displs.resize(nprocs + 1, 0);

        std::vector<int> halo_cols;
        std::vector<int> halo_map;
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
                    for (int row = start; row < end; ++row) {
                        for (int j = outer[row]; j < outer[row + 1]; ++j) {
                            const int col = global_inner[j];
                            if (col < start || col >= end) {
                                if (__atomic_exchange_n(&seen[col], static_cast<uint8_t>(1), __ATOMIC_RELAXED) ==
                                    0) {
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

        {
            inner.resize(static_cast<size_t>(local_nnz));
            if (mixed) {
                float_values.resize(static_cast<size_t>(local_nnz));
            }
            const double* global_values = A->valuePtr();
            int* innerp = inner.data();
            const int* hmap = halo_map.data();
            const int ln = local_n;
            float* fvals = float_values.data();
#pragma omp parallel for schedule(static)
            for (int idx = 0; idx < local_nnz; ++idx) {
                const int col = global_inner[inner_start + idx];
                if (col >= start && col < end) {
                    innerp[idx] = col - start;
                } else if (nprocs > 1) {
                    innerp[idx] = ln + hmap[col];
                } else {
                    innerp[idx] = col - start;
                }
                if (mixed) {
                    fvals[idx] = static_cast<float>(global_values[inner_start + idx]);
                }
            }
        }
    }

    void copy_to_local(const Field3d& full, DistVector<double>& local) const {
        local.resize_local(static_cast<size_t>(local_n));
        std::copy_n(full.data().data() + start, local_n, local.data.begin());
    }

    template <typename T>
    void copy_to_local(const Field3d& full, DistVector<T>& local) const {
        local.resize_local(static_cast<size_t>(local_n));
        for (int i = 0; i < local_n; ++i) {
            local.data[i] = static_cast<T>(full.data()[start + i]);
        }
    }

    void copy_from_local(const DistVector<double>& local, Field3d& full) const {
        double* data = full.data().data();
        std::copy_n(local.data.begin(), local_n, data + start);
        if (nprocs == 1) {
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
    mutable std::vector<T> send_buf;

    explicit MpiMatrixView(const MpiMatrixLayout& layout) : L(&layout), send_buf(static_cast<size_t>(layout.serve_total)) {
    }

    void spmv(const DistVector<T>& v, DistVector<T>& res) const {
        const int* outer = L->A->outerIndexPtr();
        const int inner_start = outer[L->start];
        const double* dvals = L->A->valuePtr();
        const float* fvals = L->float_values.data();
        T* xp = const_cast<T*>(v.data.data());
        if (L->nprocs > 1) {
#pragma omp parallel for schedule(static) if(L->serve_total >= 16384)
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
                MPI_Irecv(xp + L->local_n + L->req_displs[r], L->req_counts[r], datatype<T>(), r, 301,
                          MPI_COMM_WORLD, &req);
                requests.push_back(req);
            }
            for (int r = 0; r < nprocs; ++r) {
                if (r == rank || L->serve_counts[r] == 0) {
                    continue;
                }
                MPI_Request req;
                MPI_Isend(send_buf.data() + L->serve_displs[r], L->serve_counts[r], datatype<T>(), r, 301,
                          MPI_COMM_WORLD, &req);
                requests.push_back(req);
            }
            if (!requests.empty()) {
                MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
            }
        }
        if (res.size() != static_cast<size_t>(L->local_n)) {
            res.resize_local(static_cast<size_t>(L->local_n));
        }
        {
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
            const int start = L->start;
            const int nthr = omp_get_max_threads();
#pragma omp parallel num_threads(nthr)
            {
                const int tid = omp_get_thread_num();
                // Plasma rows can be much wider than vacuum rows. Balance
                // actual entries within each rank, with the actual team size.
                const int team = omp_get_num_threads();
                const auto split = [&](int part) {
                    if (part == 0 || part == team) {
                        return part == 0 ? 0 : local_n;
                    }
                    const int target = inner_start + int64_t(outer[start + local_n] - inner_start) * part / team;
                    return int(std::lower_bound(outer + start, outer + start + local_n, target) - (outer + start));
                };
                const int r0 = split(tid);
                const int r1 = split(tid + 1);
                for (int r = r0; r < r1; ++r) {
                    const int row = start + r;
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
        MPI_Allreduce(MPI_IN_PLACE, values, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        return values[1] == 0.0 ? 0.0 : values[0] / values[1];
    } else {
        return blas::normalizedDot(x, y);
    }
}

}   // namespace mpi_solver

using mpi_solver::DistVector;
using mpi_solver::MpiMatrixLayout;
using mpi_solver::MpiMatrixView;
using mpi_solver::vec_axpby;
using mpi_solver::vec_copy;
using mpi_solver::vec_dot;
using mpi_solver::vec_fill;
using mpi_solver::vec_normalizedDot;
using mpi_solver::vec_scale;
using mpi_solver::vec_squaredNorm;

template <class V>
struct KrylovWorkspace {
    V r, r0, v, p, y, z, s, t;
    explicit KrylovWorkspace(int n) : r(n), r0(n), v(n), p(n), y(n), z(n), s(n), t(n) {}
};

template <bool zero_guess = false, typename OperatorType, typename VectorType>
bool bicgstab_iteration_impl(const OperatorType& A, const VectorType& rhs, VectorType& x, const VectorType& diagonal,
                             size_t& iters, double& tol_error, double& divergenceNorm,
                             KrylovWorkspace<VectorType>* work = nullptr) {
    RECORD_TIMER;

    using std::abs;
    using std::sqrt;
    const double tol = tol_error;
    const int maxIters = iters;
    const int n = x.size();

    using base_t = std::remove_reference_t<decltype(x[0])>;

    std::optional<KrylovWorkspace<VectorType>> own;
    if (!work) {
        work = &own.emplace(n);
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

        timer::FlatTimer timerOmp1("OMP section 1", n * sizeof(p[0]) * 4, timer::MeasureUnit::byte);
#pragma omp parallel for simd
        for (int i = 0; i < n; i++) {
            p(i) = r(i) + beta * (p(i) - w * v(i));
            y(i) = p(i) / diagonal(i);
        }
        timerOmp1.finish();

        spmv(A, y, v);

        const double denominator = vec_dot(r0, v);
        if (!std::isfinite(denominator) || denominator == 0.0) {
            break;
        }
        alpha = rho / denominator;
        if (!std::isfinite(alpha)) {
            break;
        }

        timer::FlatTimer timerOmp2("OMP section 2", n * sizeof(s[0]) * 4, timer::MeasureUnit::byte);
#pragma omp parallel for simd
        for (int i = 0; i < n; i++) {
            s(i) = r(i) - alpha * v(i);
            z(i) = s(i) / diagonal(i);
        }
        timerOmp2.finish();
        const double sSquared = vec_squaredNorm(s);
        if (std::isfinite(sSquared) && sSquared <= tol2) {
#pragma omp parallel for simd
            for (int j = 0; j < n; ++j) {
                x(j) += alpha * y(j);
            }
            ++i;
            break;
        }
        if (!std::isfinite(sSquared)) {
            break;
        }
        spmv(A, z, t);

        w = vec_normalizedDot(t, s);
        if (!std::isfinite(w) || w == 0.0) {
            break;
        }

        timer::FlatTimer timerOmp3("OMP section 3", n * sizeof(x[0]) * 5, timer::MeasureUnit::byte);
#pragma omp parallel for simd
        for (int i = 0; i < n; i++) {
            x(i) += alpha * y(i) + w * z(i);
            r(i) = s(i) - w * t(i);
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

template <typename DoubleMatrix, typename MatrixArray>
bool refine_in_float(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal, size_t& iters,
                     double& tol_error, double& divergenceNorm) {
    RECORD_TIMER;
    if (!envOptions::useMixedPrecision()) {
        const DoubleMatrix full(A);
        return bicgstab_iteration_impl(full, rhs, x, diagonal, iters, tol_error, divergenceNorm);
    }
    const MatrixArray matrices(A);
    const typename MatrixArray::template view_t<double> full = matrices.template get<double>();
    const double rhs_norm = std::sqrt(blas::squaredNorm(rhs));
    if (rhs_norm == 0) {
        return bicgstab_iteration_impl(full, rhs, x, diagonal, iters, tol_error, divergenceNorm);
    }
    const typename MatrixArray::template view_t<float> lower = matrices.template get<float>();
    const Field3dFp32 diagonal_lower = diagonal;
    const double target = tol_error * rhs_norm;
    const int n = x.size();
    Field3d residual(n);
    Field3dFp32 correction_rhs(n);
    Field3dFp32 correction(n);
    const size_t float_budget = iters / 2;
    size_t used = 0;
    double previous = std::numeric_limits<double>::infinity();
    while (true) {
        timer::commonTimer timerLoop("refinement iteration");
        spmv(full, x, residual);
        blas::axpby(1.0, rhs, -1.0, residual);
        const double norm = std::sqrt(blas::squaredNorm(residual));
        if (norm <= target) {
            iters = used;
            tol_error = norm / rhs_norm;
            divergenceNorm = norm;
            return true;
        }
        if (used >= float_budget || !std::isfinite(norm) || norm > 0.5 * previous) {
            break;
        }
        previous = norm;
        blas::scale(residual, 1.0 / norm);
        blas::copy(residual, correction_rhs);
        correction.setZero();
        size_t correction_iters = float_budget - used;
        double correction_tol = correctionTolerance;
        bicgstab_iteration_impl(lower, correction_rhs, correction, diagonal_lower, correction_iters, correction_tol,
                                divergenceNorm);
        used += correction_iters;
        if (!(correction_tol <= 0.5)) {
            break;
        }
#pragma omp parallel for simd
        for (int i = 0; i < n; ++i) {
            x(i) += norm * correction(i);
        }
    }
    size_t rest = iters - std::min(iters, used);
    const bool success = bicgstab_iteration_impl(full, rhs, x, diagonal, rest, tol_error, divergenceNorm);
    iters = used + rest;
    return success;
}


// The mixed-precision MPI path is kept separate from the templates above so
// layout construction and the final gather happen once per solve.
static bool solve_mpi(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal, size_t& iters,
                      double& tol_error, double& divergenceNorm, const std::vector<int>& cuts = {},
                      std::shared_ptr<MpiMatrixLayout>* cache = nullptr) {
    RECORD_TIMER;
    const bool mixed = envOptions::useMixedPrecision();
    timer::commonTimer timerLayout("mpi layout");
    std::shared_ptr<MpiMatrixLayout> temporary;
    auto& saved = cache ? *cache : temporary;
    if (!saved) {
        saved = std::make_shared<MpiMatrixLayout>(A, mixed, cuts);
    }
    const auto& layout = *saved;
    timerLayout.finish();
    mpi_solver::dist_halo_size() = layout.halo_size;
    DistVector<double> rhs_d, x_d, diag_d;
    layout.copy_to_local(rhs, rhs_d);
    layout.copy_to_local(x, x_d);
    layout.copy_to_local(diagonal, diag_d);
    const MpiMatrixView<double> full(layout);
    bool success;
    if (!mixed) {
        success = bicgstab_iteration_impl(full, rhs_d, x_d, diag_d, iters, tol_error, divergenceNorm);
        layout.copy_from_local(x_d, x);
        return success;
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
    DistVector<float> diag_f(static_cast<size_t>(layout.local_n));
#pragma omp parallel for schedule(static)
    for (int i = 0; i < layout.local_n; ++i) {
        diag_f.data[i] = static_cast<float>(diag_d.data[i]);
    }
    const double target = tol_error * rhs_norm;
    DistVector<double> residual(static_cast<size_t>(layout.local_n));
    DistVector<float> correction_rhs(static_cast<size_t>(layout.local_n));
    DistVector<float> correction(static_cast<size_t>(layout.local_n));
    KrylovWorkspace<DistVector<float>> work(layout.local_n);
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
        bicgstab_iteration_impl<true>(lower, correction_rhs, correction, diag_f, correction_iters, correction_tol,
                                     divergenceNorm, &work);
        used += correction_iters;
        if (!(correction_tol <= 0.5)) {
            break;
        }
#pragma omp parallel for schedule(static)
        for (int i = 0; i < layout.local_n; ++i) {
            x_d.data[i] += norm * static_cast<double>(correction.data[i]);
        }
    }
    size_t rest = iters - std::min(iters, used);
    success = bicgstab_iteration_impl(full, rhs_d, x_d, diag_d, rest, tol_error, divergenceNorm);
    iters = used + rest;
    layout.copy_from_local(x_d, x);
    return success;
}

bool bicgstab_iteration_mixed_precision(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal,
                                        size_t& iters, double& tol_error, double& divergenceNorm) {
    if (Mpi::num_procs() > 1) {
        return solve_mpi(A, rhs, x, diagonal, iters, tol_error, divergenceNorm);
    }
    return refine_in_float<ThreadPartitionedSparseMatrix<double>, ThreadPartitionedSparseMatrixArray<double, float>>(
        A, rhs, x, diagonal, iters, tol_error, divergenceNorm);
}

bool bicgstab_iteration_mixed_precision_greedy(const Operator& A, const Field3d& rhs, Field3d& x,
                                               const Field3d& diagonal, size_t& iters, double& tol_error,
                                               double& divergenceNorm) {
    if (Mpi::num_procs() > 1) {
        return solve_mpi(A, rhs, x, diagonal, iters, tol_error, divergenceNorm);
    }
    return refine_in_float<GreedyThreadPartitionedSparseMatrix<double>,
                           GreedyThreadPartitionedSparseMatrixArray<double, float>>(A, rhs, x, diagonal, iters,
                                                                                    tol_error, divergenceNorm);
}

template <typename VectorType>
bool bicgstab_iteration(const Operator& A, const VectorType& rhs, VectorType& x, const VectorType& diagonal,
                        size_t& iters, double& tol_error, double& divergenceNorm) {
    static_assert(std::is_same_v<VectorType, Field3d>);
    return bicgstab_iteration_mixed_precision(A, rhs, x, diagonal, iters, tol_error, divergenceNorm);
}

template bool bicgstab_iteration<Field3d>(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal,
                                          size_t& iters, double& tol_error, double& divergenceNorm);

double solve_field_system(const Operator& A, const Field3d& rhs, Field3d& solution,
                          const std::vector<int>& cuts, std::shared_ptr<MpiMatrixLayout>* cache) {
    if (Mpi::num_procs() == 1) {
        return solve_linear_system<BicgstabSolver<Field3d>>(A, rhs, solution, solution);
    }
    RECORD_TIMER;
    Field3d diagonal(A.rows());
#pragma omp parallel for schedule(static)
    for (int i = 0; i < A.rows(); ++i) {
        diagonal[i] = 1.0;
    }
    size_t iterations = SLE_SOLVER_MAX_ITERATIONS;
    double error = SLE_SOLVER_TOLERANCE;
    double divergence = -1;
    if (!solve_mpi(A, rhs, solution, diagonal, iterations, error, divergence, cuts, cache) || !std::isfinite(error)) {
        throw std::runtime_error("field solver failed after " + std::to_string(iterations) +
                                 " iterations; relative residual=" + std::to_string(error));
    }
    return divergence;
}
