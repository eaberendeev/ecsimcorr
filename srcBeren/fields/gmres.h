#pragma once

#include <Eigen/Dense>
#include <Eigen/IterativeLinearSolvers>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "runtime/profiler.h"
#include "utils/blas.h"
#include "utils/sparse.h"

namespace solvers {

struct GmresResult {
    int iterations = 0;
    bool converged = false;
    double relative_residual = 0.0;
};

// Reuse the large Krylov vectors across corrector passes and time steps.
struct GmresWorkspace {
    Eigen::VectorXd residual;
    Eigen::VectorXd product;
    Eigen::VectorXd correction;
    std::vector<Eigen::VectorXd> basis;
};

// Restarted GMRES from zero with fixed right Jacobi scaling. The Hall response
// couples staggered Yee edges, so scale without mixing adjacent components.
inline GmresResult solve_gmres(const Operator& matrix, const Eigen::DiagonalPreconditioner<double>& diagonal,
                               const Eigen::VectorXd& rhs, Eigen::VectorXd& x, double tolerance, int max_iterations,
                               GmresWorkspace& work) {
    using Vector = Eigen::VectorXd;
    RECORD_TIMER;
    const int n = static_cast<int>(rhs.size());
    if (matrix.rows() != n || matrix.cols() != n || diagonal.rows() != n) {
        throw std::invalid_argument("GMRES matrix, diagonal and RHS dimensions must agree");
    }
    if (!std::isfinite(tolerance) || tolerance <= 0.0 || max_iterations <= 0) {
        throw std::invalid_argument("GMRES requires a positive finite tolerance and iteration budget");
    }
    const int m = std::min({n, 100, max_iterations});
    x.setZero(n);
    const double initial_beta = std::sqrt(blas::squaredNorm(rhs));
    if (initial_beta == 0) {
        return {0, true, 0.0};
    }
    if (!std::isfinite(initial_beta)) {
        return {0, false, 1.0};
    }
    const auto multiply = [&matrix](const Vector& v, Vector& out) -> void {
        if (matrix.nonZeros() < 32768) {
            out.noalias() = matrix * v;
        } else {
            // Wide quadratic response rows need smaller chunks than Maxwell rows.
            spmv(matrix, v, out, 128);
        }
    };
    // Short Krylov vectors occur on thin periodic grids. Even a serialized
    // OpenMP region per Arnoldi projection costs more than the vector update.
    const auto add_scaled = [n](double alpha, const Vector& v, Vector& out) -> void {
        if (blas::useOmp(n)) {
            blas::axpby(alpha, v, 1.0, out);
        } else {
            out += alpha * v;
        }
    };
    double beta = initial_beta;
    const double target = tolerance * initial_beta;
    int iterations = 0;
    Vector& r = work.residual;
    Vector& w = work.product;
    r = rhs;
    w.resize(n);
    if (std::ssize(work.basis) < m) {
        work.basis.resize(m);
    }
    Eigen::MatrixXd h(m + 1, m);
    Eigen::VectorXd g(m + 1);
    std::vector<Eigen::JacobiRotation<double>> rotations(m);
    while (iterations < max_iterations) {
        work.basis[0] = (1.0 / beta) * r;
        g.setZero();
        g[0] = beta;
        int k = 0;
        bool basis_complete = false;
        for (int j = 0; j < m && iterations < max_iterations; ++j) {
            const Vector& v = work.basis[j];
            work.correction = diagonal.solve(v);
            multiply(work.correction, w);

            // Arnoldi: remove projections onto earlier Krylov vectors.
            h.col(j).setZero();
            for (int i = 0; i <= j; ++i) {
                h(i, j) = blas::dot(w, work.basis[i]);
                add_scaled(-h(i, j), work.basis[i], w);
            }
            const double norm = std::sqrt(blas::squaredNorm(w));
            h(j + 1, j) = norm;
            // Givens rotations update the residual estimate |g[j+1]|.
            for (int i = 0; i < j; ++i) {
                h.col(j).applyOnTheLeft(i, i + 1, rotations[i].adjoint());
            }
            rotations[j].makeGivens(h(j, j), norm);
            h.col(j).applyOnTheLeft(j, j + 1, rotations[j].adjoint());
            g.applyOnTheLeft(j, j + 1, rotations[j].adjoint());
            if (!std::isfinite(h(j, j)) || h(j, j) == 0.0) {
                return {iterations, false, beta / initial_beta};
            }

            ++iterations;
            k = j + 1;
            basis_complete = norm == 0.0;
            if (std::abs(g[k]) <= target || basis_complete || k == m || iterations == max_iterations) {
                break;
            }
            work.basis[k] = (1.0 / norm) * w;
        }

        const Vector y = h.topLeftCorner(k, k).triangularView<Eigen::Upper>().solve(g.head(k));
        w.setZero();
        for (int i = 0; i < k; ++i) {
            add_scaled(y[i], work.basis[i], w);
        }
        work.correction = diagonal.solve(w);
        x += work.correction;

        // Always report the true residual, including at the iteration limit.
        multiply(x, w);
        r = rhs - w;
        beta = std::sqrt(blas::squaredNorm(r));
        if (!std::isfinite(beta) || beta <= target || basis_complete) {
            break;
        }
    }
    return {iterations, std::isfinite(beta) && beta <= target, beta / initial_beta};
}

}   // namespace solvers
