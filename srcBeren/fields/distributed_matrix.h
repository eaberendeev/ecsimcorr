#pragma once

#include <omp.h>

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <optional>
#include <vector>

#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"
#include "utils/blas.h"
#include "utils/containers.h"
#include "utils/memory.h"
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

    DistVector() = default;

    explicit DistVector(int64_t n_, int64_t halo_ = 0)
        : n(n_), halo(halo_), data((n_ + halo_ > 0) ? SmartPtr<T>(n_ + halo_) : SmartPtr<T>()) {
    }

    T& operator[](int64_t i) noexcept {
        return data[i];
    }

    const T& operator[](int64_t i) const noexcept {
        return data[i];
    }

    T& operator()(int i) noexcept {
        return data[i];
    }

    const T& operator()(int i) const noexcept {
        return data[i];
    }

    int64_t size() const noexcept {
        return n;
    }

    int64_t rows() const noexcept {
        return n;
    }

    void resize_local(int64_t n_, int64_t halo_ = 0) {
        n = n_;
        halo = halo_;
        resize_buffer(data, n_ + halo_);
    }

    int64_t n = 0;
    int64_t halo = 0;
    SmartPtr<T> data;
};

template <class V>
struct KrylovWorkspace {
    KrylovWorkspace(int64_t n, int64_t halo)
        : r(n, halo), r0(n, halo), v(n, halo), p(n, halo), y(n, halo), z(n, halo), s(n, halo), t(n, halo) {
    }

    explicit KrylovWorkspace(int n) : r(n), r0(n), v(n), p(n), y(n), z(n), s(n), t(n) {
    }

    V r;
    V r0;
    V v;
    V p;
    V y;
    V z;
    V s;
    V t;
};

// Distributed row-partitioned CSR communication and thread-balancing layout.
// Built from a sparsity pattern (outer/inner + optional rank cuts); matrix values
// are bound separately via bind_subpattern() so constant matrices (e.g. I-M) are
// bound once and dynamic matrices (e.g. predictor I-M+L) reuse the same halo graph.
struct MpiMatrixLayout {
    MpiMatrixLayout(int mat_rows, int mat_cols, const int* outer, const int* global_inner, const std::vector<int>& cuts)
        : n(mat_cols), local_vectors(!cuts.empty()) {
        RECORD_TIMER;
        const int rank = Mpi::proc_rank();
        const int nprocs = Mpi::num_procs();
        counts = SmartPtr<int>(nprocs);
        displs = SmartPtr<int>(nprocs);
        for (int r = 0; r < nprocs; ++r) {
            const int begin =
                cuts.empty() ? thread_partitioned_mat_impl::findBestPos(mat_rows, outer, r, nprocs) : cuts[r];
            const int finish =
                cuts.empty() ? thread_partitioned_mat_impl::findBestPos(mat_rows, outer, r + 1, nprocs) : cuts[r + 1];
            displs[r] = begin;
            counts[r] = finish - begin;
        }
        start = displs[rank];
        end = start + counts[rank];
        local_n = end - start;
        row_base = local_vectors ? 0 : start;
        assert(row_base + local_n <= mat_rows && "matrix must contain all owned rows for this rank");

        if (nprocs > 1) {
            std::vector<int> off_cols;
            {
                const int threads = omp_get_max_threads();
                std::vector<std::vector<int>> thread_cols(static_cast<size_t>(threads));
                SmartPtr<uint8_t> seen(n);
                std::fill_n(seen.get(), n, static_cast<uint8_t>(0));
#pragma omp parallel num_threads(threads)
                {
                    const int tid = omp_get_thread_num();
                    std::vector<int>& cols = thread_cols[static_cast<size_t>(tid)];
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
            // Unknowns are contiguous by rank. Sorted remote columns are
            // already in the order required by Alltoallv and the halo buffer.
            halo_size = static_cast<int>(off_cols.size());
            halo_map = SmartPtr<int>(n);
            std::fill_n(halo_map.get(), n, -1);
            for (int i = 0; i < halo_size; ++i) {
                halo_map[off_cols[static_cast<size_t>(i)]] = i;
            }
            SmartPtr<int> req_counts(nprocs);
            SmartPtr<int> req_displs(nprocs + 1);
            req_displs[0] = 0;
            for (int r = 0; r < nprocs; ++r) {
                const int limit = displs[r] + counts[r];
                const std::vector<int>::const_iterator next =
                    std::lower_bound(off_cols.begin() + req_displs[r], off_cols.end(), limit);
                req_displs[r + 1] = static_cast<int>(next - off_cols.begin());
                req_counts[r] = req_displs[r + 1] - req_displs[r];
                if (r != rank && req_counts[r] > 0) {
                    recv_peers.push_back(Mpi::PeerSlice{r, local_n + req_displs[r], req_counts[r]});
                }
            }

            SmartPtr<int> serve_counts(nprocs);
            SmartPtr<int> serve_displs(nprocs + 1);
            std::fill_n(serve_counts.get(), nprocs, 0);
            Mpi::alltoall(req_counts.get(), 1, serve_counts.get());
            serve_displs[0] = 0;
            for (int r = 0; r < nprocs; ++r) {
                serve_displs[r + 1] = serve_displs[r] + serve_counts[r];
                if (r != rank && serve_counts[r] > 0) {
                    send_peers.push_back(Mpi::PeerSlice{r, serve_displs[r], serve_counts[r]});
                }
            }
            serve_total = serve_displs[nprocs];
            SmartPtr<int> incoming = (serve_total > 0) ? SmartPtr<int>(serve_total) : SmartPtr<int>();
            Mpi::alltoallv(off_cols.data(), req_counts.get(), req_displs.get(), incoming.get(), serve_counts.get(),
                           serve_displs.get());
            resize_buffer(serve_local, serve_total);
            for (int i = 0; i < serve_total; ++i) {
                assert(incoming[i] >= start && incoming[i] < end);
                serve_local[i] = incoming[i] - start;
            }
        }
    }

    template <typename T>
    SmartPtr<T>& send_scratch() {
        if constexpr (std::is_same_v<T, float>) {
            return scratch_send_f;
        } else {
            return scratch_send_d;
        }
    }

    KrylovWorkspace<DistVector<double>>& ensure_work_d() {
        if (!scratch_work_d || scratch_work_d->r.size() != local_n || scratch_work_d->r.halo != halo_size) {
            scratch_work_d.emplace(local_n, halo_size);
        }
        return *scratch_work_d;
    }

    void ensure_scratch(bool mixed) {
        if (scratch_rhs.size() != local_n || scratch_rhs.halo != halo_size) {
            scratch_rhs.resize_local(local_n, halo_size);
            scratch_x.resize_local(local_n, halo_size);
            scratch_res.resize_local(local_n, halo_size);
        }
        resize_buffer(scratch_send_d, serve_total);
        if (mixed) {
            if (scratch_corr_rhs.size() != local_n || scratch_corr_rhs.halo != halo_size) {
                scratch_corr_rhs.resize_local(local_n, halo_size);
                scratch_corr.resize_local(local_n, halo_size);
            }
            if (!scratch_work_f || scratch_work_f->r.size() != local_n || scratch_work_f->r.halo != halo_size) {
                scratch_work_f.emplace(local_n, halo_size);
            }
            resize_buffer(scratch_send_f, serve_total);
        }
    }

    void release_halo_map() {
        halo_map = SmartPtr<int>();
    }

    template <class T>
    void exchange(T* x, T* send) const {
        if (recv_peers.empty() && send_peers.empty()) {
            return;
        }
        timer::FlatTimer timer("solver halo exchange",
                               static_cast<int64_t>(serve_total + halo_size) * static_cast<int64_t>(sizeof(T)),
                               timer::MeasureUnit::byte);
#pragma omp parallel for schedule(static) if (serve_total >= 16384)
        for (int i = 0; i < serve_total; ++i) {
            send[i] = x[serve_local[i]];
        }
        Mpi::exchange_peers(x, send, recv_peers, send_peers, Mpi::Tag::SolverHalo);
    }

    // Bind a matrix whose sparsity pattern on owned rows is a subset of the
    // superset pattern used to construct this layout (no MPI communication needed).
    void bind_subpattern(const Operator& matrix, bool mixed) {
        assert(matrix.cols() == n && row_base + local_n <= matrix.rows());
        bound_outer = matrix.outerIndexPtr();
        bound_values = matrix.valuePtr();
        const int* outer = bound_outer;
        const int* global_inner = matrix.innerIndexPtr();
        const double* global_values = bound_values;
        const int inner_start = outer[row_base];
        const int local_nnz = outer[row_base + local_n] - inner_start;
        RECORD_TIMER_PARAMS(
            static_cast<int64_t>(local_nnz) * static_cast<int64_t>(sizeof(int) + (mixed ? sizeof(float) : 0)),
            timer::MeasureUnit::byte);

        resize_buffer(inner, local_nnz);
        if (mixed) {
            resize_buffer(float_values, local_nnz);
        }
        int* __restrict__ innerp = inner.get();
        const int* __restrict__ hmap = halo_map.get();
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
            assert(hmap != nullptr && "halo_map must be retained while rebinding subpatterns");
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

    void copy_to_local(const Field3d& full, DistVector<double>& local) const {
        RECORD_TIMER_PARAMS(static_cast<int64_t>(local_n) * static_cast<int64_t>(sizeof(double)),
                            timer::MeasureUnit::byte);
        if (local.size() != local_n || local.halo != halo_size) {
            local.resize_local(local_n, halo_size);
        }
        const VectorView<const double> src(full.data().data() + (local_vectors ? 0 : start), local_n);
        blas::copy(src, local);
    }

    void copy_from_local(const DistVector<double>& local, Field3d& full) const {
        RECORD_TIMER_PARAMS(static_cast<int64_t>(local_n) * static_cast<int64_t>(sizeof(double)),
                            timer::MeasureUnit::byte);
        double* data = full.data().data();
        const int offset = local_vectors ? 0 : start;
        VectorView<double> dst(data + offset, local_n);
        blas::copy(local, dst);
        if (local_vectors) {
            return;
        }
        Mpi::allgather_blocks(data, counts.get(), displs.get(), Mpi::Tag::SolverGather);
    }

    const int* bound_outer = nullptr;
    const double* bound_values = nullptr;
    int n = 0;       // global number of columns / unknowns
    int start = 0;   // global unknown offset of this rank
    int end = 0;
    int local_n = 0;
    int row_base = 0;   // 0 when matrix stores only owned rows [0..local_n), else `start`
    bool local_vectors = false;
    int halo_size = 0;
    int serve_total = 0;
    int nthr = 1;
    SmartPtr<int> counts;
    SmartPtr<int> displs;
    SmartPtr<int> halo_map;   // global col -> halo slot [0, halo_size), or -1 (kept for subpattern reuse)
    SmartPtr<int> inner;      // local remapped columns: [0, local_n) or local_n + halo slot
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
};

template <typename T>
struct MpiMatrixView {
    explicit MpiMatrixView(MpiMatrixLayout& layout) : L(&layout), send_buf(layout.template send_scratch<T>()) {
    }

    void spmv(DistVector<T>& v, DistVector<T>& res) const {
        const int* outer = L->bound_outer;
        const int row_base = L->row_base;
        const int inner_start = outer[row_base];
        const double* dvals = L->bound_values;
        const float* fvals = L->float_values.get();
        T* xp = v.data.get();
        L->exchange(xp, send_buf.get());
        if (res.size() != L->local_n) {
            res.resize_local(L->local_n, L->halo_size);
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
#pragma omp parallel for schedule(static)
        for (int block = 0; block < nthr; ++block) {
            const int r0 = rstarts[block];
            const int r1 = rstarts[block + 1];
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

    const MpiMatrixLayout* L;
    SmartPtr<T>& send_buf;
};

template <typename T>
void spmv(const MpiMatrixView<T>& A, DistVector<T>& v, DistVector<T>& res) {
    const int* outer = A.L->bound_outer;
    [[maybe_unused]] const int local_nnz = outer[A.L->row_base + A.L->local_n] - outer[A.L->row_base];
    RECORD_TIMER_PARAMS(static_cast<int64_t>(local_nnz) * static_cast<int64_t>(sizeof(T) + sizeof(int)),
                        timer::MeasureUnit::byte);
    A.spmv(v, res);
}

template <typename T>
inline void vec_fill(DistVector<T>& x, T value) {
    blas::fill(x, value);
}

template <typename TX, typename TY>
inline void vec_copy(const DistVector<TX>& x, DistVector<TY>& y) {
    blas::copy(x, y);
}

template <typename T>
inline void vec_scale(DistVector<T>& x, T coeff) {
    blas::scale(x, coeff);
}

template <typename T, typename TX, typename TY>
inline void vec_axpby(T alpha, const DistVector<TX>& x, T beta, DistVector<TY>& y) {
    blas::axpby(alpha, x, beta, y);
}

template <typename T>
inline double vec_squaredNorm(const DistVector<T>& x) {
    double sum = static_cast<double>(blas::squaredNorm(x));
    Mpi::allreduce(sum, Mpi::Op::Sum);
    return sum;
}

template <typename TX, typename TY>
inline double vec_dot(const DistVector<TX>& x, const DistVector<TY>& y) {
    double sum = static_cast<double>(blas::dot(x, y));
    Mpi::allreduce(sum, Mpi::Op::Sum);
    return sum;
}

template <typename TX, typename TY>
inline double vec_normalizedDot(const DistVector<TX>& x, const DistVector<TY>& y) {
    assert(x.size() == y.size());
    const int n = static_cast<int>(x.size());
    RECORD_TIMER_PARAMS(2 * static_cast<int64_t>(n) * static_cast<int64_t>(sizeof(TX)), timer::MeasureUnit::byte);
    double dot = 0.0;
    double norm = 0.0;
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

// Serial Field3dBase overloads so the Greedy serial solver shares bicgstab_iteration_impl.
template <typename T>
inline void vec_fill(Field3dBase<T>& x, T value) {
    blas::fill(x, value);
}

template <typename T>
inline void vec_scale(Field3dBase<T>& x, T coeff) {
    blas::scale(x.data(), coeff);
}

template <typename TX, typename TY>
inline void vec_copy(const Field3dBase<TX>& x, Field3dBase<TY>& y) {
    blas::copy(x, y);
}

template <typename T, typename TX, typename TY>
inline void vec_axpby(T alpha, const Field3dBase<TX>& x, T beta, Field3dBase<TY>& y) {
    blas::axpby(alpha, x.data(), beta, y.data());
}

template <typename T>
inline double vec_squaredNorm(const Field3dBase<T>& x) {
    return blas::squaredNorm(x);
}

template <typename T>
inline double vec_dot(const Field3dBase<T>& x, const Field3dBase<T>& y) {
    return blas::dot(x, y);
}

template <typename T>
inline double vec_normalizedDot(const Field3dBase<T>& x, const Field3dBase<T>& y) {
    return blas::normalizedDot(x, y);
}

}   // namespace mpi_solver
