#pragma once

#include <Eigen/Dense>
#include <Eigen/QR>
#include <algorithm>
#include <cmath>
#include <vector>

#include "utils/blas.h"

namespace eccapfim {

// Solves G c = rhs_projection for a symmetric positive semidefinite Gram
// matrix G_ij = a_i . a_j after diagonal equilibration to a unit diagonal,
// keeping rank-deficient histories well behaved via COD.
inline Eigen::VectorXd solve_scaled_gram_matrix(const Eigen::MatrixXd& gram, const Eigen::VectorXd& rhs_projection) {
    const int m = static_cast<int>(gram.rows());
    Eigen::VectorXd scale(m);
    for (int i = 0; i < m; ++i) scale[i] = gram(i, i) > 0.0 ? 1.0 / std::sqrt(gram(i, i)) : 0.0;
    const Eigen::MatrixXd scaled = scale.asDiagonal() * gram * scale.asDiagonal();
    return scale.cwiseProduct(scaled.completeOrthogonalDecomposition().solve(scale.cwiseProduct(rhs_projection)));
}

// Fit the residual differences to -rhs for Anderson and nonlinear GMRES.
inline Eigen::VectorXd history_coefficients(const std::vector<Eigen::VectorXd>& history, const Eigen::VectorXd& rhs) {
    const int m = static_cast<int>(history.size());
    std::vector<Eigen::VectorXd> cols(m);
    for (int i = 0; i < m; ++i) {
        cols[i].resize(rhs.size());
        blas::sum(1.0, history[i], -1.0, rhs, cols[i]);
    }
    Eigen::MatrixXd gram(m, m);
    Eigen::VectorXd projection(m);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j <= i; ++j) gram(i, j) = gram(j, i) = blas::dot(cols[i], cols[j]);
        projection[i] = -blas::dot(cols[i], rhs);
    }

    return solve_scaled_gram_matrix(gram, projection);
}

struct GmresResult {
    int iterations = 0;
    bool converged = false;
    bool ok = true;
};

enum class RightPreconditioner { None, BlockJacobi, Variable };

// Keep the mass solve's large buffers across calls. Only flexible GMRES needs
// the second basis: a truncated inner solve cannot be applied after summation.
struct GmresWorkspace {
    Eigen::VectorXd residual, product, correction;
    std::vector<Eigen::VectorXd> basis, directions;
};

template <typename ApplyMatrix, typename ApplyPreconditioner>
GmresResult solve_gmres(const Eigen::VectorXd& rhs, Eigen::VectorXd& x, double rtol, int restart, int max_iterations,
                        RightPreconditioner mode, ApplyMatrix&& multiply, ApplyPreconditioner&& precondition,
                        GmresWorkspace& work) {
    using Vector = Eigen::VectorXd;
    RECORD_TIMER;
    GmresResult result;
    const int n = static_cast<int>(rhs.size());
    x.resize(n);
    blas::fill(x, 0.0);
    double beta = blas::norm(rhs);
    const double target = rtol * beta;
    const int m = std::min({n, restart, max_iterations});
    if (!std::isfinite(beta) || !std::isfinite(target))
        return {0, false, false};
    if (beta <= target)
        return {0, true, true};
    if (m <= 0)
        return {0, false, false};

    const bool fixed = mode == RightPreconditioner::BlockJacobi;
    const bool flexible = mode == RightPreconditioner::Variable;
    Vector& r = work.residual;
    Vector& w = work.product;
    r.resize(n);
    blas::copy(rhs, r);
    work.basis.resize(m);
    if (flexible)
        work.directions.resize(m);
    Eigen::MatrixXd h(m + 1, m);
    Eigen::VectorXd g(m + 1);
    std::vector<Eigen::JacobiRotation<double>> rotations(m);
    while (result.iterations < max_iterations) {
        work.basis[0].resize(n);
        blas::sum(1.0 / beta, r, 0.0, r, work.basis[0]);
        g.setZero();
        g[0] = beta;
        int k = 0;
        for (int j = 0; j < m && result.iterations < max_iterations; ++j) {
            const Vector& v = work.basis[j];
            if (mode == RightPreconditioner::None) {
                multiply(v, w);
            } else {
                Vector& z = fixed ? work.correction : work.directions[j];
                precondition(v, z);
                multiply(z, w);
            }

            // Reorthogonalize the finite-difference Jacobian products.
            h.col(j).setZero();
            for (int pass = 0; pass < (fixed ? 1 : 2); ++pass) {
                for (int i = 0; i <= j; ++i) {
                    const double projection = blas::dot(w, work.basis[i]);
                    h(i, j) += projection;
                    blas::axpby(-projection, work.basis[i], 1.0, w);
                }
            }

            const double norm = blas::norm(w);
            h(j + 1, j) = norm;
            for (int i = 0; i < j; ++i) h.col(j).applyOnTheLeft(i, i + 1, rotations[i].adjoint());
            rotations[j].makeGivens(h(j, j), norm);
            h.col(j).applyOnTheLeft(j, j + 1, rotations[j].adjoint());
            g.applyOnTheLeft(j, j + 1, rotations[j].adjoint());
            if (!std::isfinite(h(j, j)) || h(j, j) == 0.0)
                return {result.iterations, false, false};

            ++result.iterations;
            k = j + 1;
            if (std::abs(g[k]) <= target || norm == 0.0 || k == m || result.iterations == max_iterations)
                break;
            work.basis[k].resize(n);
            blas::sum(1.0 / norm, w, 0.0, w, work.basis[k]);
        }

        const Vector y = h.topLeftCorner(k, k).triangularView<Eigen::Upper>().solve(g.head(k));
        const std::vector<Vector>& directions = flexible ? work.directions : work.basis;
        if (fixed)
            blas::fill(w, 0.0);
        for (int i = 0; i < k; ++i) blas::axpby(y[i], directions[i], 1.0, fixed ? w : x);
        if (fixed) {
            precondition(w, work.correction);
            blas::axpby(1.0, work.correction, 1.0, x);
        } else if (std::abs(g[k]) <= target || result.iterations == max_iterations) {
            // A Jacobian product costs a particle push. Newton checks the trial residual.
            return {result.iterations, std::abs(g[k]) <= target, blas::allFinite(x)};
        }

        multiply(x, w);
        blas::sum(1.0, rhs, -1.0, w, r);
        beta = blas::norm(r);
        if (!std::isfinite(beta) || beta <= target)
            return {result.iterations, beta <= target, std::isfinite(beta)};
    }
    return result;
}

}   // namespace eccapfim
