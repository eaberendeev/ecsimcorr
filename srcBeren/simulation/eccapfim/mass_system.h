#pragma once

#include <Eigen/Dense>

#include "block_jacobi.h"
#include "eccapfim_solvers.h"
#include "include/types.h"
#include "utils/thread_partitioned_matrix.h"

namespace eccapfim {
// Sparse linear system on the E unknowns (three consecutive components per
// node), solved by right-preconditioned restarted GMRES with the inverses of
// the 3x3 diagonal node blocks.
class MassSystem {
   public:
    using Vector = Eigen::VectorXd;

    // Prepares the thread-partitioned products and the block-Jacobi preconditioner.
    void factor(const Operator& matrix);

    int rows() const {
        return rows_;
    }

    void multiply(const Vector& x, Vector& y) const;
    GmresResult solve(const Vector& rhs, Vector& x, double tolerance, int restart, int max_iterations);

   private:
    int rows_ = 0;
    // A split by rows between the threads, each part in memory first touched
    // by its thread: the products of the GMRES solve.
    ThreadPartitionedSparseMatrix<double> partitioned_;
    BlockJacobi preconditioner_;
    GmresWorkspace workspace_;
};
}   // namespace eccapfim
