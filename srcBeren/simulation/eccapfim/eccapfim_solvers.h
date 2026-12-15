#pragma once

#include <omp.h>

#include <Eigen/Dense>
#include <Eigen/QR>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <vector>

#include "utils/blas.h"

namespace eccapfim {

// Solves G c = rhs_projection for a symmetric positive semidefinite Gram
// matrix G_ij = a_i . a_j after diagonal equilibration to a unit diagonal.
// A Gram threshold of 1e-12 drops directions with sigma(A) < 1e-6 so COD does
// not fit floating-point noise in rank-deficient histories.
inline Eigen::VectorXd solve_scaled_gram_matrix(const Eigen::MatrixXd& gram, const Eigen::VectorXd& rhs_projection) {
    const int m = static_cast<int>(gram.rows());
    Eigen::VectorXd scale(m);
    for (int i = 0; i < m; ++i) scale[i] = gram(i, i) > 0.0 ? 1.0 / std::sqrt(gram(i, i)) : 0.0;
    const Eigen::MatrixXd scaled = scale.asDiagonal() * gram * scale.asDiagonal();
    Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixXd> cod;
    cod.setThreshold(1e-12);
    cod.compute(scaled);
    return scale.cwiseProduct(cod.solve(scale.cwiseProduct(rhs_projection)));
}

// Reproducible dot(a - shift, b - shift) (when shift_b is true) or
// dot(a - shift, b) (when shift_b is false), without allocating temporary vectors.
template <bool shift_b>
inline double dot_shifted(const Eigen::VectorXd& a, const Eigen::VectorXd& b, const Eigen::VectorXd& shift) {
    assert(a.rows() == b.rows() && a.rows() == shift.rows());
    const int size = static_cast<int>(a.rows());
    RECORD_TIMER_PARAMS((shift_b ? 3 : 2) * size * sizeof(double), timer::MeasureUnit::byte);
    double res = 0.0;
    if (blas::useOmp(size)) {
        const int nthr = omp_get_max_threads();
        std::vector<double> partial(static_cast<size_t>(nthr), 0.0);
        int used = 0;
#pragma omp parallel num_threads(nthr)
        {
#pragma omp master
            used = omp_get_num_threads();
            double local = 0.0;
#pragma omp for simd
            for (int i = 0; i < size; ++i) {
                const double da = a[i] - shift[i];
                const double db = shift_b ? (b[i] - shift[i]) : b[i];
                local += da * db;
            }
            partial[static_cast<size_t>(omp_get_thread_num())] = local;
        }
        for (int i = 0; i < used; ++i) res += partial[static_cast<size_t>(i)];
    } else {
#pragma omp simd
        for (int i = 0; i < size; ++i) {
            const double da = a[i] - shift[i];
            const double db = shift_b ? (b[i] - shift[i]) : b[i];
            res += da * db;
        }
    }
    return res;
}

// Fit the residual differences (history[i] - rhs) to -rhs for Anderson and
// nonlinear GMRES without allocating O(m * N) temporary vectors.
inline Eigen::VectorXd history_coefficients(const std::vector<Eigen::VectorXd>& history, const Eigen::VectorXd& rhs) {
    const int m = static_cast<int>(history.size());
    Eigen::MatrixXd gram(m, m);
    Eigen::VectorXd projection(m);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j <= i; ++j) gram(i, j) = gram(j, i) = dot_shifted<true>(history[i], history[j], rhs);
        projection[i] = -dot_shifted<false>(history[i], rhs, rhs);
    }

    return solve_scaled_gram_matrix(gram, projection);
}

struct GmresResult {
    int iterations = 0;
    bool converged = false;
    bool ok = true;
};

enum class RightPreconditioner { None, Fixed, Flexible };

struct GmresOptions {
    double rtol = 1e-10;
    int restart = 20;
    int max_iterations = 60;
    RightPreconditioner preconditioner = RightPreconditioner::None;
    int mgs_passes = 1;
    bool check_true_residual = true;
};

// Keep the mass solve's large buffers across calls. Only flexible GMRES needs
// the second basis: a truncated inner solve cannot be applied after summation.
struct GmresWorkspace {
    Eigen::VectorXd residual, product, correction;
    std::vector<Eigen::VectorXd> basis, directions;
};

template <typename ApplyMatrix, typename ApplyPreconditioner>
GmresResult solve_gmres(const Eigen::VectorXd& rhs, Eigen::VectorXd& x, const GmresOptions& options,
                        ApplyMatrix&& multiply, ApplyPreconditioner&& precondition, GmresWorkspace& work) {
    using Vector = Eigen::VectorXd;
    RECORD_TIMER;
    GmresResult result;
    const int n = static_cast<int>(rhs.size());
    x.resize(n);
    blas::fill(x, 0.0);
    double beta = blas::norm(rhs);
    const double target = options.rtol * beta;
    const int m = std::min({n, options.restart, options.max_iterations});
    if (!std::isfinite(beta) || !std::isfinite(target) || options.rtol < 0.0)
        return {0, false, false};
    if (beta <= target)
        return {0, true, true};
    if (m <= 0)
        return {0, false, false};

    const bool fixed = options.preconditioner == RightPreconditioner::Fixed;
    const bool flexible = options.preconditioner == RightPreconditioner::Flexible;
    Vector& r = work.residual;
    Vector& w = work.product;
    r.resize(n);
    w.resize(n);
    blas::copy(rhs, r);
    if (static_cast<int>(work.basis.size()) < m)
        work.basis.resize(static_cast<size_t>(m));
    if (flexible && static_cast<int>(work.directions.size()) < m)
        work.directions.resize(static_cast<size_t>(m));
    Eigen::MatrixXd h(m + 1, m);
    Eigen::VectorXd g(m + 1);
    std::vector<Eigen::JacobiRotation<double>> rotations(static_cast<size_t>(m));
    while (result.iterations < options.max_iterations) {
        work.basis[0].resize(n);
        blas::sum(1.0 / beta, r, 0.0, r, work.basis[0]);
        g.setZero();
        g[0] = beta;
        int k = 0;
        bool happy_breakdown = false;
        for (int j = 0; j < m && result.iterations < options.max_iterations; ++j) {
            const Vector& v = work.basis[static_cast<size_t>(j)];
            if (options.preconditioner == RightPreconditioner::None) {
                multiply(v, w);
            } else {
                Vector& z = fixed ? work.correction : work.directions[static_cast<size_t>(j)];
                precondition(v, z);
                multiply(z, w);
            }

            h.col(j).setZero();
            for (int pass = 0; pass < options.mgs_passes; ++pass) {
                for (int i = 0; i <= j; ++i) {
                    const double projection = blas::dot(w, work.basis[static_cast<size_t>(i)]);
                    h(i, j) += projection;
                    blas::axpby(-projection, work.basis[static_cast<size_t>(i)], 1.0, w);
                }
            }

            const double norm = blas::norm(w);
            h(j + 1, j) = norm;
            for (int i = 0; i < j; ++i) h.col(j).applyOnTheLeft(i, i + 1, rotations[static_cast<size_t>(i)].adjoint());
            rotations[static_cast<size_t>(j)].makeGivens(h(j, j), norm);
            h.col(j).applyOnTheLeft(j, j + 1, rotations[static_cast<size_t>(j)].adjoint());
            g.applyOnTheLeft(j, j + 1, rotations[static_cast<size_t>(j)].adjoint());
            if (!std::isfinite(h(j, j)) || h(j, j) == 0.0)
                return {result.iterations, false, false};

            ++result.iterations;
            k = j + 1;
            happy_breakdown = norm == 0.0;
            if (std::abs(g[k]) <= target || happy_breakdown || k == m || result.iterations == options.max_iterations)
                break;
            work.basis[static_cast<size_t>(k)].resize(n);
            blas::sum(1.0 / norm, w, 0.0, w, work.basis[static_cast<size_t>(k)]);
        }

        const Vector y = h.topLeftCorner(k, k).triangularView<Eigen::Upper>().solve(g.head(k));
        const std::vector<Vector>& directions = flexible ? work.directions : work.basis;
        if (fixed)
            blas::fill(w, 0.0);
        for (int i = 0; i < k; ++i) blas::axpby(y[i], directions[static_cast<size_t>(i)], 1.0, fixed ? w : x);
        if (fixed) {
            precondition(w, work.correction);
            blas::axpby(1.0, work.correction, 1.0, x);
        }

        const bool arnoldi_converged = std::abs(g[k]) <= target;
        const bool exhausted = result.iterations >= options.max_iterations;
        if (!options.check_true_residual && (arnoldi_converged || happy_breakdown || exhausted))
            return {result.iterations, arnoldi_converged, blas::allFinite(x)};
        if (exhausted && !arnoldi_converged)
            return {result.iterations, false, blas::allFinite(x)};

        multiply(x, w);
        blas::sum(1.0, rhs, -1.0, w, r);
        beta = blas::norm(r);
        if (!std::isfinite(beta) || beta <= target || happy_breakdown || exhausted)
            return {result.iterations, std::isfinite(beta) && beta <= target, std::isfinite(beta)};
    }
    return result;
}

}   // namespace eccapfim
