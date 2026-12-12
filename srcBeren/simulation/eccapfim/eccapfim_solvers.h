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

// Solves min_c ||sum_j c_j cols[j] + rhs||_2 through the m x m scaled Gram
// matrix G_ij = cols[i] . cols[j], keeping all O(N) work in parallel blas.
inline Eigen::VectorXd solve_scaled_gram(const std::vector<Eigen::VectorXd>& cols, const Eigen::VectorXd& rhs) {
    const int m = static_cast<int>(cols.size());
    Eigen::MatrixXd gram(m, m);
    Eigen::VectorXd projection(m);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j <= i; ++j) gram(i, j) = gram(j, i) = blas::dot(cols[i], cols[j]);
        projection[i] = -blas::dot(cols[i], rhs);
    }

    return solve_scaled_gram_matrix(gram, projection);
}

struct FgmresResult {
    int iterations = 0;
    bool converged = false;
    bool ok = true;
};

// Restarted Flexible GMRES(m) (Saad 1993) with right preconditioning.
// Stores the preconditioned basis z_j = P(v_j) up to `restart` vectors so
// nonlinear/iterative preconditioners (such as truncated inner GMRES) remain
// mathematically exact: x += sum_j c_j z_j rather than P(sum_j c_j v_j).
// When `preconditioned` is false, `apply_preconditioner` is skipped and no
// second basis is allocated.
template <typename ApplyMatrix, typename ApplyPreconditioner>
Eigen::VectorXd solve_fgmres(const Eigen::VectorXd& rhs, double rtol, int restart, int max_iterations,
                             bool preconditioned, ApplyMatrix&& apply_matrix,
                             ApplyPreconditioner&& apply_preconditioner, FgmresResult& result) {
    using Vector = Eigen::VectorXd;
    const int n = static_cast<int>(rhs.size());
    result = FgmresResult{};
    if (n == 0) {
        result.converged = true;
        return Vector(0);
    }

    const double initial_beta = blas::norm(rhs);
    if (initial_beta == 0.0) {
        result.converged = true;
        Vector zero(n);
        blas::fill(zero, 0.0);
        return zero;
    }

    const int max_iter = std::min(max_iterations, n);
    const int m = std::max(1, std::min(restart, max_iter));
    const double target = rtol * initial_beta;

    Vector solution(n);
    blas::fill(solution, 0.0);
    Vector residual(n);
    blas::copy(rhs, residual);
    double beta = initial_beta;

    std::vector<Vector> basis;
    std::vector<Vector> preconditioned_basis;
    basis.reserve(static_cast<size_t>(m));
    if (preconditioned)
        preconditioned_basis.reserve(static_cast<size_t>(m));
    Eigen::MatrixXd hessenberg(m + 1, m);

    while (result.iterations < max_iter) {
        if (beta <= target) {
            result.converged = true;
            break;
        }

        hessenberg.setZero();
        if (basis.empty())
            basis.emplace_back(n);
        blas::sum(1.0 / beta, residual, 0.0, residual, basis[0]);

        Eigen::VectorXd final_coefficients;
        int k = 0;
        bool breakdown = false;

        for (int j = 0; j < m && result.iterations < max_iter; ++j) {
            Vector w;
            if (preconditioned) {
                Vector z = apply_preconditioner(basis[j]);
                if (static_cast<int>(preconditioned_basis.size()) <= j)
                    preconditioned_basis.push_back(std::move(z));
                else
                    preconditioned_basis[j] = std::move(z);
                w = apply_matrix(preconditioned_basis[j]);
            } else {
                w = apply_matrix(basis[j]);
            }

            for (int i = 0; i <= j; ++i) {
                hessenberg(i, j) = blas::dot(w, basis[i]);
                blas::axpby(-hessenberg(i, j), basis[i], 1.0, w);
            }
            // One reorthogonalization pass keeps the Krylov basis well conditioned.
            for (int i = 0; i <= j; ++i) {
                const double correction = blas::dot(w, basis[i]);
                hessenberg(i, j) += correction;
                blas::axpby(-correction, basis[i], 1.0, w);
            }

            const double h_next = blas::norm(w);
            hessenberg(j + 1, j) = h_next;
            if (h_next > 1e-15 && j + 1 < m) {
                if (static_cast<int>(basis.size()) <= j + 1)
                    basis.emplace_back(n);
                blas::sum(1.0 / h_next, w, 0.0, w, basis[j + 1]);
            }

            Eigen::VectorXd rhs_small = Eigen::VectorXd::Zero(j + 2);
            rhs_small[0] = beta;
            const Eigen::VectorXd coefficients =
                hessenberg.topLeftCorner(j + 2, j + 1).colPivHouseholderQr().solve(rhs_small);
            ++result.iterations;
            k = j + 1;
            if (!coefficients.allFinite()) {
                result.ok = false;
                break;
            }

            final_coefficients = coefficients;
            const double linear_residual = (rhs_small - hessenberg.topLeftCorner(j + 2, j + 1) * coefficients).norm();
            if (linear_residual <= target) {
                result.converged = true;
                break;
            }
            if (h_next <= 1e-15) {
                breakdown = true;
                break;
            }
        }

        if (!result.ok)
            break;

        const std::vector<Vector>& update_basis = preconditioned ? preconditioned_basis : basis;
        for (int i = 0; i < k; ++i) blas::axpby(final_coefficients[i], update_basis[i], 1.0, solution);
        if (!blas::allFinite(solution)) {
            result.ok = false;
            break;
        }

        if (result.converged || breakdown || result.iterations >= max_iter)
            break;

        const Vector ax = apply_matrix(solution);
        blas::sum(1.0, rhs, -1.0, ax, residual);
        beta = blas::norm(residual);
        if (!std::isfinite(beta)) {
            result.ok = false;
            break;
        }
    }

    return solution;
}

}   // namespace eccapfim
