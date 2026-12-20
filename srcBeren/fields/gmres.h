#pragma once

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <vector>

#include "runtime/profiler.h"
#include "utils/blas.h"

namespace solvers {

struct GmresResult {
    int iterations = 0;
    bool converged = false;
    bool ok = true;
    double relative_residual = 0.0;
};

enum class RightPreconditioner { None, Fixed, Flexible };

struct GmresOptions {
    double rtol = 1e-10;
    int restart = 20;
    int max_iterations = 60;
    RightPreconditioner preconditioner = RightPreconditioner::None;
    bool reorthogonalize = false;
    bool check_true_residual = true;
};

// Reusable Krylov buffers across solves. Only flexible GMRES needs the
// preconditioned direction basis: a varying inner solve cannot be applied
// once after the linear combination is formed.
struct GmresWorkspace {
    Eigen::VectorXd residual;
    Eigen::VectorXd product;
    Eigen::VectorXd correction;
    std::vector<Eigen::VectorXd> basis;
    std::vector<Eigen::VectorXd> directions;
};

// Restarted right-preconditioned GMRES solving A x = rhs from x = 0.
// Uses OpenMP-parallel BLAS primitives and avoids per-solve basis reallocation.
template <typename ApplyMatrix, typename ApplyPreconditioner>
GmresResult solve_gmres(const Eigen::VectorXd& rhs, Eigen::VectorXd& x, const GmresOptions& options,
                        ApplyMatrix&& multiply, ApplyPreconditioner&& precondition, GmresWorkspace& work) {
    using Vector = Eigen::VectorXd;
    RECORD_TIMER;
    GmresResult result;
    const int n = static_cast<int>(rhs.size());
    x.resize(n);
    blas::fill(x, 0.0);
    const double initial_beta = blas::norm(rhs);
    double beta = initial_beta;
    const double target = options.rtol * initial_beta;
    const int m = std::min({n, options.restart, options.max_iterations});
    if (!std::isfinite(beta) || !std::isfinite(target) || options.rtol < 0.0) {
        return {0, false, false, std::numeric_limits<double>::quiet_NaN()};
    }
    if (beta <= target) {
        return {0, true, true, 0.0};
    }
    if (m <= 0) {
        return {0, false, false, 1.0};
    }

    const bool fixed = options.preconditioner == RightPreconditioner::Fixed;
    const bool flexible = options.preconditioner == RightPreconditioner::Flexible;
    Vector& r = work.residual;
    Vector& w = work.product;
    r.resize(n);
    w.resize(n);
    blas::copy(rhs, r);
    if (std::ssize(work.basis) < m) {
        work.basis.resize(m);
    }
    if (flexible && std::ssize(work.directions) < m) {
        work.directions.resize(m);
    }
    Eigen::MatrixXd h(m + 1, m);
    Eigen::VectorXd g(m + 1);
    std::vector<Eigen::JacobiRotation<double>> rotations(m);
    while (result.iterations < options.max_iterations) {
        work.basis[0].resize(n);
        blas::sum(1.0 / beta, r, 0.0, r, work.basis[0]);
        g.setZero();
        g[0] = beta;
        int k = 0;
        bool basis_complete = false;
        for (int j = 0; j < m && result.iterations < options.max_iterations; ++j) {
            const Vector& v = work.basis[j];
            if (options.preconditioner == RightPreconditioner::None) {
                multiply(v, w);
            } else {
                Vector& z = fixed ? work.correction : work.directions[j];
                precondition(v, z);
                multiply(z, w);
            }

            // Arnoldi: remove projections onto earlier Krylov vectors.
            h.col(j).setZero();
            const int passes = options.reorthogonalize ? 2 : 1;
            for (int pass = 0; pass < passes; ++pass) {
                for (int i = 0; i <= j; ++i) {
                    const double projection = blas::dot(w, work.basis[i]);
                    h(i, j) += projection;
                    blas::axpby(-projection, work.basis[i], 1.0, w);
                }
            }

            const double norm = blas::norm(w);
            h(j + 1, j) = norm;
            // Givens rotations update the residual estimate |g[j+1]|.
            for (int i = 0; i < j; ++i) {
                h.col(j).applyOnTheLeft(i, i + 1, rotations[i].adjoint());
            }
            rotations[j].makeGivens(h(j, j), norm);
            h.col(j).applyOnTheLeft(j, j + 1, rotations[j].adjoint());
            g.applyOnTheLeft(j, j + 1, rotations[j].adjoint());
            if (!std::isfinite(h(j, j)) || h(j, j) == 0.0) {
                return {result.iterations, false, false, std::abs(g[j + 1]) / initial_beta};
            }

            ++result.iterations;
            k = j + 1;
            basis_complete = norm == 0.0;
            if (std::abs(g[k]) <= target || basis_complete || k == m || result.iterations == options.max_iterations) {
                break;
            }
            work.basis[k].resize(n);
            blas::sum(1.0 / norm, w, 0.0, w, work.basis[k]);
        }

        const Vector y = h.topLeftCorner(k, k).triangularView<Eigen::Upper>().solve(g.head(k));
        const std::vector<Vector>& directions = flexible ? work.directions : work.basis;
        if (fixed) {
            blas::fill(w, 0.0);
        }
        for (int i = 0; i < k; ++i) {
            blas::axpby(y[i], directions[i], 1.0, fixed ? w : x);
        }
        if (fixed) {
            precondition(w, work.correction);
            blas::axpby(1.0, work.correction, 1.0, x);
        }

        const bool arnoldi_converged = std::abs(g[k]) <= target;
        const bool exhausted = result.iterations >= options.max_iterations;
        if (!options.check_true_residual && (arnoldi_converged || basis_complete || exhausted)) {
            return {result.iterations, arnoldi_converged, blas::allFinite(x), std::abs(g[k]) / initial_beta};
        }
        if (exhausted && !arnoldi_converged) {
            return {result.iterations, false, blas::allFinite(x), std::abs(g[k]) / initial_beta};
        }

        multiply(x, w);
        blas::sum(1.0, rhs, -1.0, w, r);
        beta = blas::norm(r);
        if (!std::isfinite(beta) || beta <= target || basis_complete || exhausted) {
            return {result.iterations, std::isfinite(beta) && beta <= target, std::isfinite(beta), beta / initial_beta};
        }
    }
    return result;
}

}   // namespace solvers
