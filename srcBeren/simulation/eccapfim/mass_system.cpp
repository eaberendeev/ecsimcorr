#include "mass_system.h"

#include "runtime/profiler.h"

namespace eccapfim {
void MassSystem::factor(const Operator& matrix) {
    RECORD_TIMER;
    rows_ = static_cast<int>(matrix.rows());
    partitioned_ = ThreadPartitionedSparseMatrix<double>(matrix);
    preconditioner_.compute(matrix);
}

void MassSystem::multiply(const Vector& x, Vector& y) const {
    RECORD_TIMER;
    y.resize(rows_);
    spmv(partitioned_, x, y);
}

// GMRES(m) on A P^{-1} u = b, x = P^{-1} u, P the node-block Jacobi matrix.
GmresResult MassSystem::solve(const Vector& rhs, Vector& x, double tolerance, int restart, int max_iterations) {
    const GmresOptions options{.rtol = tolerance,
                               .restart = restart,
                               .max_iterations = max_iterations,
                               .preconditioner = RightPreconditioner::Fixed};
    const auto product = [this](const Vector& v, Vector& out) -> void { multiply(v, out); };
    const auto jacobi = [this](const Vector& v, Vector& out) -> void { preconditioner_.apply(v, out); };
    return solve_gmres(rhs, x, options, product, jacobi, workspace_);
}
}   // namespace eccapfim
