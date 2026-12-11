#include "mass_system.h"

#include <cmath>
#include <utility>

#include "runtime/profiler.h"
#include "utils/blas.h"

namespace eccapfim {
void MassSystem::factor(Operator&& matrix) {
    RECORD_TIMER;
    matrix_ = std::move(matrix);
    matrix_.makeCompressed();
    partitioned_ = ThreadPartitionedSparseMatrix<double>(matrix_);

    const int nodes = rows() / 3;
    block_inverse_.resize(nodes);
#pragma omp parallel for schedule(static)
    for (int node = 0; node < nodes; ++node) {
        Eigen::Matrix3d block = Eigen::Matrix3d::Zero();
        for (int c1 = 0; c1 < 3; ++c1)
            for (Operator::InnerIterator it(matrix_, 3 * node + c1); it; ++it)
                if (it.col() / 3 == node)
                    block(c1, it.col() % 3) = it.value();
        block_inverse_[node] =
            std::abs(block.determinant()) > 0 ? Eigen::Matrix3d(block.inverse()) : Eigen::Matrix3d::Identity();
    }
}

void MassSystem::multiply(const Vector& x, Vector& y) const {
    RECORD_TIMER;
    y.resize(rows());
    spmv(partitioned_, x, y);
}

void MassSystem::apply_preconditioner(const Vector& x, Vector& y) const {
    RECORD_TIMER_PARAMS(static_cast<int64_t>(rows()) * (2 + 3) * sizeof(double), timer::MeasureUnit::byte);
    y.resize(rows());
#pragma omp parallel for schedule(static)
    for (int node = 0; node < rows() / 3; ++node)
        y.segment<3>(3 * node) = block_inverse_[node] * x.segment<3>(3 * node);
}

// GMRES(m) on A P^{-1} u = b, x = P^{-1} u, P the node-block Jacobi matrix.
bool MassSystem::solve_gmres(const Vector& rhs, Vector& x, double tolerance, int restart, int max_iterations,
                             int& iterations) {
    RECORD_TIMER;
    iterations = 0;
    x.resize(rows());
    blas::fill(x, 0.0);
    const double target = tolerance * blas::norm(rhs);
    if (target == 0.0)
        return true;
    Vector& r = residual_;
    Vector& w = product_;
    Vector& z = preconditioned_;
    r.resize(rows());
    blas::copy(rhs, r);
    w.resize(rows());
    z.resize(rows());
    // Basis vectors are added as the Krylov space grows (most solves stop long
    // before the restart length) and kept for the next solves.
    std::vector<Vector>& basis = basis_;
    if (!basis.empty() && basis.front().rows() != rows())
        basis.clear();
    Eigen::MatrixXd h = Eigen::MatrixXd::Zero(restart + 1, restart);
    Eigen::VectorXd cs(restart);
    Eigen::VectorXd sn(restart);
    Eigen::VectorXd g(restart + 1);
    double beta = blas::norm(r);
    while (iterations < max_iterations) {
        if (beta <= target)
            return true;
        if (basis.empty())
            basis.emplace_back(rows());
        blas::sum(1.0 / beta, r, 0.0, r, basis[0]);
        g.setZero();
        g[0] = beta;
        int k = 0;
        for (; k < restart && iterations < max_iterations; ++k, ++iterations) {
            apply_preconditioner(basis[k], z);
            multiply(z, w);
            for (int i = 0; i <= k; ++i) {
                h(i, k) = blas::dot(w, basis[i]);
                blas::axpby(-h(i, k), basis[i], 1.0, w);
            }

            h(k + 1, k) = blas::norm(w);
            if (static_cast<int>(basis.size()) < k + 2)
                basis.emplace_back(rows());
            if (h(k + 1, k) > 0)
                blas::sum(1.0 / h(k + 1, k), w, 0.0, w, basis[k + 1]);
            for (int i = 0; i < k; ++i) {
                const double t = cs[i] * h(i, k) + sn[i] * h(i + 1, k);
                h(i + 1, k) = -sn[i] * h(i, k) + cs[i] * h(i + 1, k);
                h(i, k) = t;
            }

            const double d = std::hypot(h(k, k), h(k + 1, k));
            cs[k] = h(k, k) / d;
            sn[k] = h(k + 1, k) / d;
            h(k, k) = d;
            h(k + 1, k) = 0;
            g[k + 1] = -sn[k] * g[k];
            g[k] = cs[k] * g[k];
            if (std::abs(g[k + 1]) <= target) {
                ++k;
                ++iterations;
                break;
            }
        }

        const Eigen::VectorXd y = h.topLeftCorner(k, k).triangularView<Eigen::Upper>().solve(g.head(k));
        blas::fill(w, 0.0);
        for (int i = 0; i < k; ++i) blas::axpby(y[i], basis[i], 1.0, w);
        apply_preconditioner(w, z);
        blas::axpby(1.0, z, 1.0, x);
        multiply(x, w);
        blas::sum(1.0, rhs, -1.0, w, r);
        beta = blas::norm(r);
        if (!std::isfinite(beta))
            return false;
    }

    return beta <= target;
}
}   // namespace eccapfim
