#include "mass_system.h"

#include <utility>

#include "runtime/profiler.h"
#include "utils/blas.h"

namespace eccapfim {
void MassSystem::factor(Operator&& matrix) {
    RECORD_TIMER;
    matrix_ = std::move(matrix);
    matrix_.makeCompressed();
    partitioned_ = ThreadPartitionedSparseMatrix<double>(matrix_);
    preconditioner_.compute(matrix_);
}

void MassSystem::multiply(const Vector& x, Vector& y) const {
    RECORD_TIMER;
    y.resize(rows());
    spmv(partitioned_, x, y);
}

// GMRES(m) on A P^{-1} u = b, x = P^{-1} u, P the node-block Jacobi matrix.
GmresResult MassSystem::solve(const Vector& rhs, Vector& x, double tolerance, int restart, int max_iterations) {
    const auto product = [this](const Vector& v, Vector& out) -> void { multiply(v, out); };
    const auto jacobi = [this](const Vector& v, Vector& out) -> void { preconditioner_.apply(v, out); };
    return solve_gmres(rhs, x, tolerance, restart, max_iterations, RightPreconditioner::BlockJacobi, product, jacobi,
                       workspace_);
}
}   // namespace eccapfim
