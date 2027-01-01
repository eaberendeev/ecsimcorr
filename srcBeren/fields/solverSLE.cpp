#include "solverSLE.h"

#include <omp.h>

#include <algorithm>
#include <optional>
#include <vector>

#include "fields/distributed_matrix.h"
#include "runtime/mpi_comm.h"
#include "utils/containers.h"
#include "utils/memory.h"
#include "utils/sparse.h"
#include "utils/thread_partitioned_matrix.h"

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

// Template flags specialize compile-time paths with zero runtime overhead:
//   zero_guess  - skip initial SpMV when starting from x = 0 (float refinement sub-solves)
//   unit_diag   - skip diagonal preconditioner division when diagonal == I
//   distributed - enable MPI reductions and halo-padded DistVector workspaces
template <bool zero_guess = false, bool unit_diag = false, bool distributed = true, typename OperatorType,
          typename VectorType>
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
        if constexpr (distributed) {
            work = &own.emplace(x.size(), x.halo);
        } else {
            work = &own.emplace(n);
        }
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
        if constexpr (distributed) {
            Mpi::allreduce(sSquared, Mpi::Op::Sum);
        }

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
        if constexpr (distributed) {
            double vals[2] = {local_r2, local_rho};
            Mpi::allreduce(vals, 2, Mpi::Op::Sum);
            rSquared = vals[0];
            next_rho = vals[1];
        } else {
            rSquared = local_r2;
            next_rho = local_rho;
        }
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

// Shared FP32-refinement + FP64-fallback BiCGSTAB loop used by both the
// distributed solver and the serial Greedy solver. `get_work_d` allocates the
// FP64 Krylov workspace lazily so converged FP32 solves never allocate it.
template <bool unit_diag, bool distributed, typename DoubleOp, typename FloatOp, typename DoubleVec, typename FloatVec,
          typename GetWorkD>
static bool refine_in_float_loop(const DoubleOp& full, const FloatOp& lower, const DoubleVec& rhs, DoubleVec& x,
                                 const DoubleVec* diag_d, const FloatVec* diag_f, DoubleVec& residual,
                                 FloatVec& correction_rhs, FloatVec& correction, KrylovWorkspace<FloatVec>* work_f,
                                 GetWorkD&& get_work_d, size_t& iters, double& tol_error, double& divergenceNorm) {
    const double rhs_norm = std::sqrt(vec_squaredNorm(rhs));
    if (rhs_norm == 0.0) {
        vec_fill(x, 0.0);
        iters = 0;
        tol_error = 0.0;
        divergenceNorm = 0.0;
        return true;
    }

    const double target = tol_error * rhs_norm;
    const int n = static_cast<int>(x.size());
    const size_t float_budget = iters / 2;
    size_t used = 0;
    double previous = std::numeric_limits<double>::infinity();
    while (true) {
        timer::commonTimer timerLoop("refinement iteration");
        spmv(full, x, residual);
        vec_axpby(1.0, rhs, -1.0, residual);
        const double norm = std::sqrt(vec_squaredNorm(residual));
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
        vec_scale(residual, 1.0 / norm);
        vec_copy(residual, correction_rhs);
        vec_fill(correction, 0.0f);
        size_t correction_iters = float_budget - used;
        double correction_tol = correctionTolerance;
        bicgstab_iteration_impl<true, unit_diag, distributed>(lower, correction_rhs, correction, diag_f,
                                                              correction_iters, correction_tol, divergenceNorm, work_f);
        used += correction_iters;
        if (!(correction_tol <= 0.5)) {
            break;
        }
#pragma omp parallel for simd if (n >= 16384)
        for (int i = 0; i < n; ++i) {
            x(i) += norm * static_cast<double>(correction(i));
        }
    }
    size_t rest = iters - std::min(iters, used);
    const bool success = bicgstab_iteration_impl<false, unit_diag, distributed>(full, rhs, x, diag_d, rest, tol_error,
                                                                                divergenceNorm, get_work_d());
    iters = used + rest;
    return success;
}

// Unified distributed solver (works identically for 1 and N ranks, with or without
// a diagonal preconditioner, and supports cached immutable or subpattern layouts).
template <bool unit_diag>
static bool solve_distributed(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d* diagonal, size_t& iters,
                              double& tol_error, double& divergenceNorm, const std::vector<int>& cuts = {},
                              std::shared_ptr<MpiMatrixLayout>* cache = nullptr, bool is_subpattern = false,
                              bool mixed = envOptions::useMixedPrecision()) {
    RECORD_TIMER;
    timer::commonTimer timerLayout("mpi layout");
    std::shared_ptr<MpiMatrixLayout> temporary;
    std::shared_ptr<MpiMatrixLayout>& saved = cache ? *cache : temporary;
    if (!saved) {
        saved = std::make_shared<MpiMatrixLayout>(A.rows(), A.cols(), A.outerIndexPtr(), A.innerIndexPtr(), cuts);
        saved->bind_subpattern(A, mixed);
        if (!is_subpattern) {
            saved->release_halo_map();
        }
    } else if (is_subpattern) {
        saved->bind_subpattern(A, mixed);
    }
    MpiMatrixLayout& layout = *saved;
    timerLayout.finish();

    layout.ensure_scratch(mixed);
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
    bool ok = false;
    if (!mixed) {
        KrylovWorkspace<DistVector<double>>& work_d = layout.ensure_work_d();
        ok = bicgstab_iteration_impl<false, unit_diag, true>(full, rhs_d, x_d, diag_d_ptr, iters, tol_error,
                                                             divergenceNorm, &work_d);
    } else {
        const MpiMatrixView<float> lower(layout);
        DistVector<float> diag_f;
        if constexpr (!unit_diag) {
            diag_f.resize_local(layout.local_n, layout.halo_size);
            vec_copy(diag_d, diag_f);
        }
        const DistVector<float>* diag_f_ptr = unit_diag ? nullptr : &diag_f;
        ok = refine_in_float_loop<unit_diag, true>(
            full, lower, rhs_d, x_d, diag_d_ptr, diag_f_ptr, layout.scratch_res, layout.scratch_corr_rhs,
            layout.scratch_corr, &(*layout.scratch_work_f),
            [&]() -> KrylovWorkspace<DistVector<double>>* { return &layout.ensure_work_d(); }, iters, tol_error,
            divergenceNorm);
    }
    layout.copy_from_local(x_d, x);
    return ok;
}

namespace {

template <typename DoubleMatrix, typename MatrixArray>
bool refine_in_float_serial(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal, size_t& iters,
                            double& tol_error, double& divergenceNorm) {
    RECORD_TIMER;
    if (!envOptions::useMixedPrecision()) {
        const DoubleMatrix full(A);
        return bicgstab_iteration_impl<false, false, false>(full, rhs, x, &diagonal, iters, tol_error, divergenceNorm);
    }
    const MatrixArray matrices(A);
    const typename MatrixArray::template view_t<double> full = matrices.template get<double>();
    const typename MatrixArray::template view_t<float> lower = matrices.template get<float>();
    const Field3dFp32 diagonal_lower = diagonal;
    const int n = static_cast<int>(x.size());
    Field3d residual(n);
    Field3dFp32 correction_rhs(n);
    Field3dFp32 correction(n);
    return refine_in_float_loop<false, false>(
        full, lower, rhs, x, &diagonal, &diagonal_lower, residual, correction_rhs, correction,
        static_cast<KrylovWorkspace<Field3dFp32>*>(nullptr), []() -> KrylovWorkspace<Field3d>* { return nullptr; },
        iters, tol_error, divergenceNorm);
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

std::shared_ptr<MpiMatrixLayout> make_matrix_layout(const Operator& pattern, const std::vector<int>& cuts) {
    return std::make_shared<MpiMatrixLayout>(pattern.rows(), pattern.cols(), pattern.outerIndexPtr(),
                                             pattern.innerIndexPtr(), cuts);
}

std::shared_ptr<MpiMatrixLayout> make_constant_matrix_layout(const Operator& matrix, const std::vector<int>& cuts,
                                                             bool mixed_precision) {
    std::shared_ptr<MpiMatrixLayout> layout = make_matrix_layout(matrix, cuts);
    layout->bind_subpattern(matrix, mixed_precision);
    layout->release_halo_map();
    return layout;
}

// Apply an owned-row matrix using a cached distributed layout. If `A` is already
// bound to `layout` (e.g. constant I-M), reuse its remapped columns and balanced
// thread SpMV directly; otherwise import remote columns via `halo_map` (e.g. L
// evaluated under predictor_layout_ without rebinding the Krylov operator).
Field3d apply_owned(const Operator& A, const Field3d& owned, MpiMatrixLayout& layout) {
    RECORD_TIMER;
    assert(owned.size() == layout.local_n && A.rows() >= layout.local_n);
    Field3d result(layout.local_n);
    if (layout.bound_values == A.valuePtr()) {
        layout.ensure_scratch(false);
        layout.copy_to_local(owned, layout.scratch_x);
        const MpiMatrixView<double> view(layout);
        mpi_solver::spmv(view, layout.scratch_x, layout.scratch_res);
        VectorView<double> dst(result.data().data(), layout.local_n);
        blas::copy(layout.scratch_res, dst);
        return result;
    }

    const double* x = owned.data().data();
    if (Mpi::num_procs() > 1) {
        layout.copy_to_local(owned, layout.scratch_x);
        mpi_solver::resize_buffer(layout.scratch_send_d, layout.serve_total);
        layout.exchange(layout.scratch_x.data.get(), layout.scratch_send_d.get());
        x = layout.scratch_x.data.get();
    }
    const int begin = layout.start;
    const int end = layout.end;
    const int* map = layout.halo_map.get();
#pragma omp parallel for schedule(static)
    for (int r = 0; r < layout.local_n; ++r) {
        double sum = 0.0;
        for (Operator::InnerIterator it(A, r); it; ++it) {
            const int c = it.col();
            const int local = (c >= begin && c < end) ? (c - begin) : (layout.local_n + map[c]);
            sum += it.value() * x[local];
        }
        result[r] = sum;
    }
    return result;
}

double solve_field_system(const Operator& A, const Field3d& rhs, Field3d& solution, const std::vector<int>& cuts,
                          std::shared_ptr<MpiMatrixLayout>* cache, bool is_subpattern, bool mixed_precision) {
    RECORD_TIMER;
    size_t iterations = SLE_SOLVER_MAX_ITERATIONS;
    double error = SLE_SOLVER_TOLERANCE;
    double divergence = -1.0;
    if (!solve_distributed<true>(A, rhs, solution, nullptr, iterations, error, divergence, cuts, cache, is_subpattern,
                                 mixed_precision) ||
        !std::isfinite(error)) {
        throw std::runtime_error("field solver failed after " + std::to_string(iterations) +
                                 " iterations; relative residual=" + std::to_string(error));
    }
    return divergence;
}
