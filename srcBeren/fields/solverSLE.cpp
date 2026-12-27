#include "solverSLE.h"

#include <omp.h>

#include <algorithm>
#include <cstring>
#include <optional>
#include <vector>

#include "runtime/mpi_comm.h"
#include "utils/containers.h"
#include "utils/memory.h"
#include "utils/sparse.h"
#include "utils/thread_partitioned_matrix.h"

namespace mpi_solver {

template <typename T>
inline void resize_buffer(SmartPtr<T>& buf, int64_t count) {
    if (buf.size == count) {
        return;
    }
    buf = (count > 0) ? SmartPtr<T>(count) : SmartPtr<T>();
}

template <typename T>
struct DistVector {
    using value_type = T;
    size_t n = 0;
    size_t halo = 0;
    SmartPtr<T> data;

    DistVector() = default;

    explicit DistVector(size_t n_, size_t halo_ = 0)
        : n(n_), halo(halo_), data((n_ + halo_ > 0) ? SmartPtr<T>(static_cast<int64_t>(n_ + halo_)) : SmartPtr<T>()) {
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
        resize_buffer(data, static_cast<int64_t>(n_ + halo_));
    }

    T& operator[](size_t i) noexcept {
        return data[static_cast<int64_t>(i)];
    }

    const T& operator[](size_t i) const noexcept {
        return data[static_cast<int64_t>(i)];
    }

    T& operator()(int i) noexcept {
        return data[i];
    }

    const T& operator()(int i) const noexcept {
        return data[i];
    }
};

template <class V>
struct KrylovWorkspace {
    V r;
    V r0;
    V v;
    V p;
    V y;
    V z;
    V s;
    V t;

    KrylovWorkspace(size_t n, size_t halo)
        : r(n, halo), r0(n, halo), v(n, halo), p(n, halo), y(n, halo), z(n, halo), s(n, halo), t(n, halo) {
    }
};

struct MpiMatrixLayout {
    const Operator* A = nullptr;
    int n = 0;       // global number of columns / unknowns
    int start = 0;   // global unknown offset of this rank
    int end = 0;
    int local_n = 0;
    int row_base = 0;   // 0 when matrix stores only owned rows [0..local_n), else `start`
    bool local_rows = false;
    int halo_size = 0;
    int serve_total = 0;
    int nthr = 1;
    std::vector<int> counts;
    std::vector<int> displs;
    std::vector<int> halo_map;   // global col -> halo slot [0, halo_size), or -1 (kept for subpattern reuse)
    SmartPtr<int> inner;         // local remapped columns: [0, local_n) or local_n + halo slot
    SmartPtr<int> thread_row_starts;
    std::vector<Mpi::PeerSlice> recv_peers;
    std::vector<Mpi::PeerSlice> send_peers;
    SmartPtr<int> serve_local;
    SmartPtr<float> float_values;

    // Reusable solver scratch vectors to avoid per-solve allocations & page faults.
    DistVector<double> scratch_rhs;
    DistVector<double> scratch_x;
    DistVector<double> scratch_res;
    DistVector<float> scratch_corr_rhs;
    DistVector<float> scratch_corr;
    std::optional<KrylovWorkspace<DistVector<float>>> scratch_work_f;
    std::optional<KrylovWorkspace<DistVector<double>>> scratch_work_d;
    SmartPtr<double> scratch_send_d;
    SmartPtr<float> scratch_send_f;

    template <typename T>
    SmartPtr<T>& send_scratch() {
        if constexpr (std::is_same_v<T, float>) {
            return scratch_send_f;
        } else {
            return scratch_send_d;
        }
    }

    KrylovWorkspace<DistVector<double>>& ensure_work_d() {
        const size_t ln = static_cast<size_t>(local_n);
        const size_t hn = static_cast<size_t>(halo_size);
        if (!scratch_work_d || scratch_work_d->r.size() != ln || scratch_work_d->r.halo != hn) {
            scratch_work_d.emplace(ln, hn);
        }
        return *scratch_work_d;
    }

    void ensure_scratch(bool mixed) {
        const size_t ln = static_cast<size_t>(local_n);
        const size_t hn = static_cast<size_t>(halo_size);
        if (scratch_rhs.size() != ln || scratch_rhs.halo != hn) {
            scratch_rhs.resize_local(ln, hn);
            scratch_x.resize_local(ln, hn);
            scratch_res.resize_local(ln, hn);
        }
        resize_buffer(scratch_send_d, serve_total);
        if (mixed) {
            if (scratch_corr_rhs.size() != ln || scratch_corr_rhs.halo != hn) {
                scratch_corr_rhs.resize_local(ln, hn);
                scratch_corr.resize_local(ln, hn);
            }
            if (!scratch_work_f || scratch_work_f->r.size() != ln || scratch_work_f->r.halo != hn) {
                scratch_work_f.emplace(ln, hn);
            }
            resize_buffer(scratch_send_f, serve_total);
        }
    }

    MpiMatrixLayout(const Operator& matrix, bool mixed, const std::vector<int>& cuts = {}, bool is_local_rows = false,
                    bool keep_halo_map = true)
        : A(&matrix), local_rows(is_local_rows) {
        const int rank = Mpi::proc_rank();
        const int nprocs = Mpi::num_procs();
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

        if (nprocs > 1) {
            const int* outer = A->outerIndexPtr();
            const int* global_inner = A->innerIndexPtr();
            std::vector<int> off_cols;
            {
                const int threads = omp_get_max_threads();
                std::vector<std::vector<int>> thread_cols(threads);
                std::vector<uint8_t> seen(static_cast<size_t>(n), 0);
#pragma omp parallel num_threads(threads)
                {
                    const int tid = omp_get_thread_num();
                    std::vector<int>& cols = thread_cols[tid];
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
                for (const std::vector<int>& cols : thread_cols) {
                    total_off += cols.size();
                }
                off_cols.reserve(total_off);
                for (const std::vector<int>& cols : thread_cols) {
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
            std::vector<int> req_counts(nprocs, 0);
            std::vector<int> req_displs(nprocs + 1, 0);
            int halo_count = 0;
            for (int owner = 0; owner < nprocs; ++owner) {
                const std::vector<int>& cols = requested[owner];
                req_counts[owner] = static_cast<int>(cols.size());
                for (int col : cols) {
                    halo_map[col] = halo_count++;
                    halo_cols.push_back(col);
                }
            }
            halo_size = halo_count;
            for (int r = 0; r < nprocs; ++r) {
                req_displs[r + 1] = req_displs[r] + req_counts[r];
                if (r != rank && req_counts[r] > 0) {
                    recv_peers.push_back(Mpi::PeerSlice{r, local_n + req_displs[r], req_counts[r]});
                }
            }

            std::vector<int> serve_counts(nprocs, 0);
            std::vector<int> serve_displs(nprocs + 1, 0);
            Mpi::alltoall(req_counts.data(), 1, serve_counts.data());
            for (int r = 0; r < nprocs; ++r) {
                serve_displs[r + 1] = serve_displs[r] + serve_counts[r];
                if (r != rank && serve_counts[r] > 0) {
                    send_peers.push_back(Mpi::PeerSlice{r, serve_displs[r], serve_counts[r]});
                }
            }
            serve_total = serve_displs[nprocs];
            SmartPtr<int> incoming = (serve_total > 0) ? SmartPtr<int>(serve_total) : SmartPtr<int>();
            Mpi::alltoallv(halo_cols.data(), req_counts.data(), req_displs.data(), incoming.get(), serve_counts.data(),
                           serve_displs.data());
            resize_buffer(serve_local, serve_total);
            for (int i = 0; i < serve_total; ++i) {
                assert(incoming[i] >= start && incoming[i] < end);
                serve_local[i] = incoming[i] - start;
            }
        }

        bind_subpattern(matrix, mixed);
        if (!keep_halo_map) {
            std::vector<int>().swap(halo_map);
        }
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

        resize_buffer(inner, local_nnz);
        if (mixed) {
            resize_buffer(float_values, local_nnz);
        }
        int* __restrict__ innerp = inner.get();
        const int* __restrict__ hmap = halo_map.data();
        const int ln = local_n;
        float* __restrict__ fvals = float_values.get();

        if (Mpi::num_procs() == 1) {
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

        // Precompute balanced per-thread row ranges by nnz once per matrix bind.
        nthr = std::max(1, omp_get_max_threads());
        resize_buffer(thread_row_starts, nthr + 1);
        thread_row_starts[0] = 0;
        thread_row_starts[nthr] = local_n;
        for (int t = 1; t < nthr; ++t) {
            const int target = inner_start + static_cast<int>(static_cast<int64_t>(local_nnz) * t / nthr);
            thread_row_starts[t] = static_cast<int>(
                std::lower_bound(outer + row_base, outer + row_base + local_n, target) - (outer + row_base));
        }
    }

    void copy_to_local(const Field3d& full, DistVector<double>& local, bool local_vectors) const {
        if (local.size() != static_cast<size_t>(local_n) || local.halo != static_cast<size_t>(halo_size)) {
            local.resize_local(static_cast<size_t>(local_n), static_cast<size_t>(halo_size));
        }
        const double* __restrict__ src = full.data().data() + (local_vectors ? 0 : start);
        double* __restrict__ dst = local.data.get();
#pragma omp parallel for schedule(static) if (local_n >= 16384)
        for (int i = 0; i < local_n; ++i) {
            dst[i] = src[i];
        }
    }

    void copy_from_local(const DistVector<double>& local, Field3d& full, bool local_vectors) const {
        double* __restrict__ data = full.data().data();
        const double* __restrict__ src = local.data.get();
        const int offset = local_vectors ? 0 : start;
#pragma omp parallel for schedule(static) if (local_n >= 16384)
        for (int i = 0; i < local_n; ++i) {
            data[offset + i] = src[i];
        }
        if (local_vectors) {
            return;
        }
        Mpi::allgather_blocks(data, counts, displs, Mpi::Tag::SolverGather);
    }
};

template <typename T>
struct MpiMatrixView {
    const MpiMatrixLayout* L;
    SmartPtr<T>& send_buf;

    explicit MpiMatrixView(MpiMatrixLayout& layout) : L(&layout), send_buf(layout.template send_scratch<T>()) {
    }

    void spmv(DistVector<T>& v, DistVector<T>& res) const {
        const int* outer = L->A->outerIndexPtr();
        const int row_base = L->row_base;
        const int inner_start = outer[row_base];
        const double* dvals = L->A->valuePtr();
        const float* fvals = L->float_values.get();
        T* xp = v.data.get();
        if (!L->recv_peers.empty() || !L->send_peers.empty()) {
            const int serve_total = L->serve_total;
            const int* __restrict__ sloc = L->serve_local.get();
            T* __restrict__ sbuf = send_buf.get();
#pragma omp parallel for schedule(static) if (serve_total >= 16384)
            for (int i = 0; i < serve_total; ++i) {
                sbuf[i] = xp[sloc[i]];
            }
            Mpi::exchange_peers(xp, sbuf, L->recv_peers, L->send_peers, Mpi::Tag::SolverHalo);
        }
        if (res.size() != static_cast<size_t>(L->local_n)) {
            res.resize_local(static_cast<size_t>(L->local_n), static_cast<size_t>(L->halo_size));
        }
        const T* vals = nullptr;
        if constexpr (std::is_same_v<T, float>) {
            vals = fvals;
        } else {
            vals = dvals + inner_start;
        }
        const T* xconst = xp;
        const int* innerp = L->inner.get();
        T* resp = res.data.get();
        const int nthr = L->nthr;
        const int* rstarts = L->thread_row_starts.get();
#pragma omp parallel num_threads(nthr)
        {
            const int tid = omp_get_thread_num();
            const int r0 = rstarts[tid];
            const int r1 = rstarts[tid + 1];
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
void spmv(const MpiMatrixView<T>& A, DistVector<T>& v, DistVector<T>& res) {
    RECORD_TIMER;
    A.spmv(v, res);
}

template <typename T>
inline void vec_fill(DistVector<T>& x, T value) {
    const int n = static_cast<int>(x.size());
    T* __restrict__ xp = x.data.get();
#pragma omp parallel for simd schedule(static) if (n >= 16384)
    for (int i = 0; i < n; ++i) {
        xp[i] = value;
    }
}

template <typename TX, typename TY>
inline void vec_copy(const DistVector<TX>& x, DistVector<TY>& y) {
    assert(x.size() == y.size());
    const int n = static_cast<int>(x.size());
    const TX* __restrict__ xp = x.data.get();
    TY* __restrict__ yp = y.data.get();
#pragma omp parallel for simd schedule(static) if (n >= 16384)
    for (int i = 0; i < n; ++i) {
        yp[i] = static_cast<TY>(xp[i]);
    }
}

template <typename T>
inline void vec_scale(DistVector<T>& x, T coeff) {
    const int n = static_cast<int>(x.size());
    T* __restrict__ xp = x.data.get();
#pragma omp parallel for simd schedule(static) if (n >= 16384)
    for (int i = 0; i < n; ++i) {
        xp[i] *= coeff;
    }
}

template <typename T, typename TX, typename TY>
inline void vec_axpby(T alpha, const DistVector<TX>& x, T beta, DistVector<TY>& y) {
    assert(x.size() == y.size());
    const int n = static_cast<int>(x.size());
    const double a = static_cast<double>(alpha);
    const double b = static_cast<double>(beta);
    const TX* __restrict__ xp = x.data.get();
    TY* __restrict__ yp = y.data.get();
#pragma omp parallel for simd schedule(static) if (n >= 16384)
    for (int i = 0; i < n; ++i) {
        yp[i] = static_cast<TY>(a * xp[i] + b * yp[i]);
    }
}

template <typename T>
inline double vec_squaredNorm(const DistVector<T>& x) {
    double sum = 0.0;
    const int n = static_cast<int>(x.size());
    const T* __restrict__ xp = x.data.get();
#pragma omp parallel for simd reduction(+ : sum) schedule(static) if (n >= 16384)
    for (int i = 0; i < n; ++i) {
        const double v = static_cast<double>(xp[i]);
        sum += v * v;
    }
    Mpi::allreduce(sum, Mpi::Op::Sum);
    return sum;
}

template <typename TX, typename TY>
inline double vec_dot(const DistVector<TX>& x, const DistVector<TY>& y) {
    assert(x.size() == y.size());
    double sum = 0.0;
    const int n = static_cast<int>(x.size());
    const TX* __restrict__ xp = x.data.get();
    const TY* __restrict__ yp = y.data.get();
#pragma omp parallel for simd reduction(+ : sum) schedule(static) if (n >= 16384)
    for (int i = 0; i < n; ++i) {
        sum += static_cast<double>(xp[i]) * static_cast<double>(yp[i]);
    }
    Mpi::allreduce(sum, Mpi::Op::Sum);
    return sum;
}

template <typename TX, typename TY>
inline double vec_normalizedDot(const DistVector<TX>& x, const DistVector<TY>& y) {
    assert(x.size() == y.size());
    double dot = 0.0;
    double norm = 0.0;
    const int n = static_cast<int>(x.size());
    const TX* __restrict__ xp = x.data.get();
    const TY* __restrict__ yp = y.data.get();
#pragma omp parallel for simd reduction(+ : dot, norm) schedule(static) if (n >= 16384)
    for (int i = 0; i < n; ++i) {
        const double a = static_cast<double>(xp[i]);
        const double b = static_cast<double>(yp[i]);
        dot += a * b;
        norm += a * a;
    }
    double values[2] = {dot, norm};
    Mpi::allreduce(values, 2, Mpi::Op::Sum);
    return values[1] == 0.0 ? 0.0 : values[0] / values[1];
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
bool bicgstab_iteration_impl(const OperatorType& A, const VectorType& rhs, VectorType& x, const VectorType* diagonal,
                             size_t& iters, double& tol_error, double& divergenceNorm,
                             KrylovWorkspace<VectorType>* work = nullptr) {
    RECORD_TIMER;

    using std::abs;
    using std::sqrt;
    const double tol = tol_error;
    const int maxIters = static_cast<int>(iters);
    const int n = static_cast<int>(x.size());

    using base_t = std::remove_reference_t<decltype(x[0])>;

    std::optional<KrylovWorkspace<VectorType>> own;
    if (!work) {
        work = &own.emplace(x.size(), x.halo);
    }
    VectorType& r = work->r;
    VectorType& r0 = work->r0;
    VectorType& v = work->v;
    VectorType& p = work->p;
    VectorType& y = work->y;
    VectorType& z = work->z;
    VectorType& s = work->s;
    VectorType& t = work->t;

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
    double rho = 1.0;
    double alpha = 1.0;
    double w = 1.0;
    vec_fill(v, base_t{0});
    vec_fill(p, base_t{0});
    const double tol2 = tol * tol * rhs_sqnorm;
    const double eps2 = Eigen::NumTraits<double>::epsilon() * Eigen::NumTraits<double>::epsilon();
    int i = 0;

    double rSquared = r0_sqnorm;
    double next_rho = r0_sqnorm;
    bool have_next_rho = true;
    while (std::isfinite(rSquared) && rSquared > tol2 && i < maxIters) {
        timer::FlatTimer loopTimer("single iteration", i);

        double rho_old = rho;
        rho = have_next_rho ? next_rho : vec_dot(r0, r);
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

        VectorType& p_precond = unit_diag ? p : y;
        spmv(A, p_precond, v);

        const double denominator = vec_dot(r0, v);
        if (!std::isfinite(denominator) || denominator == 0.0) {
            break;
        }
        alpha = rho / denominator;
        if (!std::isfinite(alpha)) {
            break;
        }

        // Fused s = r - alpha * v and sSquared = ||s||^2 (saves one full vector sweep).
        timer::FlatTimer timerOmp2("OMP section 2", n * sizeof(s[0]) * (unit_diag ? 3 : 4), timer::MeasureUnit::byte);
        double sSquared = 0.0;
        if constexpr (unit_diag) {
#pragma omp parallel for simd reduction(+ : sSquared) if (n >= 16384)
            for (int k = 0; k < n; k++) {
                const base_t sk = static_cast<base_t>(r(k) - alpha * v(k));
                s(k) = sk;
                const double sd = static_cast<double>(sk);
                sSquared += sd * sd;
            }
        } else {
            const VectorType& diag = *diagonal;
#pragma omp parallel for simd reduction(+ : sSquared) if (n >= 16384)
            for (int k = 0; k < n; k++) {
                const base_t sk = static_cast<base_t>(r(k) - alpha * v(k));
                s(k) = sk;
                z(k) = sk / diag(k);
                const double sd = static_cast<double>(sk);
                sSquared += sd * sd;
            }
        }
        timerOmp2.finish();
        Mpi::allreduce(sSquared, Mpi::Op::Sum);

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
        VectorType& s_precond = unit_diag ? s : z;
        spmv(A, s_precond, t);

        w = vec_normalizedDot(t, s);
        if (!std::isfinite(w) || w == 0.0) {
            break;
        }

        // Fused x update, r = s - w*t, rSquared = ||r||^2 and next_rho = <r0, r>:
        // saves two full vector reads and merges two MPI_Allreduce calls into one.
        timer::FlatTimer timerOmp3("OMP section 3", n * sizeof(x[0]) * 5, timer::MeasureUnit::byte);
        double local_r2 = 0.0;
        double local_rho = 0.0;
#pragma omp parallel for simd reduction(+ : local_r2, local_rho) if (n >= 16384)
        for (int k = 0; k < n; k++) {
            x(k) += alpha * p_precond(k) + w * s_precond(k);
            const base_t rk = static_cast<base_t>(s(k) - w * t(k));
            r(k) = rk;
            const double rd = static_cast<double>(rk);
            local_r2 += rd * rd;
            local_rho += static_cast<double>(r0(k)) * rd;
        }
        timerOmp3.finish();
        double vals[2] = {local_r2, local_rho};
        Mpi::allreduce(vals, 2, Mpi::Op::Sum);
        rSquared = vals[0];
        next_rho = vals[1];
        have_next_rho = true;
        ++i;
    }

    spmv(A, x, r);
    vec_axpby(base_t{1}, rhs, base_t{-1}, r);
    rSquared = vec_squaredNorm(r);
    tol_error = sqrt(rSquared / rhs_sqnorm);
    divergenceNorm = sqrt(rSquared);
    iters = static_cast<size_t>(i);
    return std::isfinite(rSquared) && rSquared <= tol2;
}

constexpr double correctionTolerance = 1e-2;

// Unified distributed solver (works identically for 1 and N ranks, with or without
// a diagonal preconditioner, and supports cached immutable or subpattern layouts).
template <bool unit_diag>
static bool solve_distributed(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d* diagonal, size_t& iters,
                              double& tol_error, double& divergenceNorm, const std::vector<int>& cuts = {},
                              std::shared_ptr<MpiMatrixLayout>* cache = nullptr, bool is_subpattern = false,
                              bool local_rows = false, bool local_vectors = false) {
    RECORD_TIMER;
    const bool mixed = envOptions::useMixedPrecision();
    timer::commonTimer timerLayout("mpi layout");
    std::shared_ptr<MpiMatrixLayout> temporary;
    std::shared_ptr<MpiMatrixLayout>& saved = cache ? *cache : temporary;
    if (!saved) {
        const bool keep_halo_map = is_subpattern;
        saved = std::make_shared<MpiMatrixLayout>(A, mixed, cuts, local_rows, keep_halo_map);
    } else if (is_subpattern) {
        saved->bind_subpattern(A, mixed);
    }
    MpiMatrixLayout& layout = *saved;
    timerLayout.finish();

    layout.ensure_scratch(mixed);
    const size_t local_n = static_cast<size_t>(layout.local_n);
    const size_t halo_n = static_cast<size_t>(layout.halo_size);
    DistVector<double>& rhs_d = layout.scratch_rhs;
    DistVector<double>& x_d = layout.scratch_x;
    DistVector<double> diag_d;
    layout.copy_to_local(rhs, rhs_d, local_vectors);
    layout.copy_to_local(x, x_d, local_vectors);
    if constexpr (!unit_diag) {
        layout.copy_to_local(*diagonal, diag_d, local_vectors);
    }
    const DistVector<double>* diag_d_ptr = unit_diag ? nullptr : &diag_d;

    const MpiMatrixView<double> full(layout);
    if (!mixed) {
        KrylovWorkspace<DistVector<double>>& work_d = layout.ensure_work_d();
        const bool ok = bicgstab_iteration_impl<false, unit_diag>(full, rhs_d, x_d, diag_d_ptr, iters, tol_error,
                                                                  divergenceNorm, &work_d);
        layout.copy_from_local(x_d, x, local_vectors);
        return ok;
    }

    const double rhs_norm = std::sqrt(vec_squaredNorm(rhs_d));
    if (rhs_norm == 0.0) {
        vec_fill(x_d, 0.0);
        layout.copy_from_local(x_d, x, local_vectors);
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
            layout.copy_from_local(x_d, x, local_vectors);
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
    KrylovWorkspace<DistVector<double>>& work_d = layout.ensure_work_d();
    const bool success = bicgstab_iteration_impl<false, unit_diag>(full, rhs_d, x_d, diag_d_ptr, rest, tol_error,
                                                                   divergenceNorm, &work_d);
    iters = used + rest;
    layout.copy_from_local(x_d, x, local_vectors);
    return success;
}

namespace {

template <typename OperatorType, typename VectorType>
bool bicgstab_iteration_serial_impl(const OperatorType& A, const VectorType& rhs, VectorType& x,
                                    const VectorType& diagonal, size_t& iters, double& tol_error,
                                    double& divergenceNorm) {
    RECORD_TIMER;

    using std::abs;
    using std::sqrt;
    const double tol = tol_error;
    const int maxIters = static_cast<int>(iters);
    const int n = static_cast<int>(x.size());

    using base_t = std::remove_reference_t<decltype(x[0])>;

    VectorType r(n);
    spmv(A, x, r);
    blas::axpby(base_t{1}, rhs, base_t{-1}, r);

    VectorType r0(n);
    blas::copy(r, r0);
    double r0_sqnorm = blas::squaredNorm(r0);
    const double rhs_sqnorm = blas::squaredNorm(rhs);
    if (rhs_sqnorm == 0) {
        blas::fill(x, base_t{0});
        iters = 0;
        tol_error = 0.0;
        divergenceNorm = 0.0;
        return true;
    }
    double rho = 1;
    double alpha = 1;
    double w = 1;
    VectorType v(n);
    VectorType p(n);
    blas::fill(v, base_t{0});
    blas::fill(p, base_t{0});
    VectorType y(n), z(n);
    VectorType s(n), t(n);
    const double tol2 = tol * tol * rhs_sqnorm;
    const double eps2 = Eigen::NumTraits<double>::epsilon() * Eigen::NumTraits<double>::epsilon();
    int i = 0;

    double rSquared = blas::squaredNorm(r);
    while (std::isfinite(rSquared) && rSquared > tol2 && i < maxIters) {
        timer::FlatTimer loopTimer("single iteration", i);

        double rho_old = rho;
        rho = blas::dot(r0, r);
        if (abs(rho) < eps2 * r0_sqnorm) {
            spmv(A, x, r);
            r = rhs - r;
            r0 = r;
            rho = r0_sqnorm = blas::squaredNorm(r);
            rho_old = 1.0;
            alpha = 1.0;
            w = 1.0;
            blas::fill(p, base_t{0});
            blas::fill(v, base_t{0});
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
        for (int j = 0; j < n; ++j) {
            p(j) = r(j) + beta * (p(j) - w * v(j));
            y(j) = p(j) / diagonal(j);
        }
        timerOmp1.finish();

        spmv(A, y, v);

        const double denominator = blas::dot(r0, v);
        if (!std::isfinite(denominator) || denominator == 0.0) {
            break;
        }
        alpha = rho / denominator;
        if (!std::isfinite(alpha)) {
            break;
        }

        timer::FlatTimer timerOmp2("OMP section 2", n * sizeof(s[0]) * 4, timer::MeasureUnit::byte);
#pragma omp parallel for simd
        for (int j = 0; j < n; ++j) {
            s(j) = r(j) - alpha * v(j);
            z(j) = s(j) / diagonal(j);
        }
        timerOmp2.finish();
        const double sSquared = blas::squaredNorm(s);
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

        w = blas::normalizedDot(t, s);
        if (!std::isfinite(w) || w == 0.0) {
            break;
        }

        timer::FlatTimer timerOmp3("OMP section 3", n * sizeof(x[0]) * 5, timer::MeasureUnit::byte);
#pragma omp parallel for simd
        for (int j = 0; j < n; ++j) {
            x(j) += alpha * y(j) + w * z(j);
            r(j) = s(j) - w * t(j);
        }
        timerOmp3.finish();
        rSquared = blas::squaredNorm(r);
        ++i;
    }

    spmv(A, x, r);
    r = rhs - r;
    rSquared = blas::squaredNorm(r);
    tol_error = sqrt(rSquared / rhs_sqnorm);
    divergenceNorm = sqrt(rSquared);
    iters = static_cast<size_t>(i);
    return std::isfinite(rSquared) && rSquared <= tol2;
}

template <typename DoubleMatrix, typename MatrixArray>
bool refine_in_float_serial(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal, size_t& iters,
                            double& tol_error, double& divergenceNorm) {
    RECORD_TIMER;
    if (!envOptions::useMixedPrecision()) {
        const DoubleMatrix full(A);
        return bicgstab_iteration_serial_impl(full, rhs, x, diagonal, iters, tol_error, divergenceNorm);
    }
    const MatrixArray matrices(A);
    const typename MatrixArray::template view_t<double> full = matrices.template get<double>();
    const double rhs_norm = std::sqrt(blas::squaredNorm(rhs));
    if (rhs_norm == 0) {
        return bicgstab_iteration_serial_impl(full, rhs, x, diagonal, iters, tol_error, divergenceNorm);
    }

    const typename MatrixArray::template view_t<float> lower = matrices.template get<float>();
    const Field3dFp32 diagonal_lower = diagonal;
    const double target = tol_error * rhs_norm;
    const int n = static_cast<int>(x.size());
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
        residual *= 1.0 / norm;
        blas::copy(residual, correction_rhs);
        correction.setZero();
        size_t correction_iters = float_budget - used;
        double correction_tol = correctionTolerance;
        bicgstab_iteration_serial_impl(lower, correction_rhs, correction, diagonal_lower, correction_iters,
                                       correction_tol, divergenceNorm);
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
    const bool success = bicgstab_iteration_serial_impl(full, rhs, x, diagonal, rest, tol_error, divergenceNorm);
    iters = used + rest;
    return success;
}

}   // namespace

bool bicgstab_iteration_mixed_precision(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal,
                                        size_t& iters, double& tol_error, double& divergenceNorm) {
    return solve_distributed<false>(A, rhs, x, &diagonal, iters, tol_error, divergenceNorm);
}

bool bicgstab_iteration_mixed_precision_greedy(const Operator& A, const Field3d& rhs, Field3d& x,
                                               const Field3d& diagonal, size_t& iters, double& tol_error,
                                               double& divergenceNorm) {
    return refine_in_float_serial<GreedyThreadPartitionedSparseMatrix<double>,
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

std::shared_ptr<MpiMatrixLayout> make_matrix_layout(const Operator& pattern, const std::vector<int>& cuts,
                                                    bool local_rows) {
    return std::make_shared<MpiMatrixLayout>(pattern, envOptions::useMixedPrecision(), cuts, local_rows,
                                             /*keep_halo_map=*/true);
}

double solve_field_system(const Operator& A, const Field3d& rhs, Field3d& solution, const std::vector<int>& cuts,
                          std::shared_ptr<MpiMatrixLayout>* cache, bool is_subpattern, bool local_rows,
                          bool local_vectors) {
    RECORD_TIMER;
    size_t iterations = SLE_SOLVER_MAX_ITERATIONS;
    double error = SLE_SOLVER_TOLERANCE;
    double divergence = -1.0;
    if (!solve_distributed<true>(A, rhs, solution, nullptr, iterations, error, divergence, cuts, cache, is_subpattern,
                                 local_rows, local_vectors) ||
        !std::isfinite(error)) {
        throw std::runtime_error("field solver failed after " + std::to_string(iterations) +
                                 " iterations; relative residual=" + std::to_string(error));
    }
    return divergence;
}
