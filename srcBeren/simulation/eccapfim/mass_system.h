#pragma once

#include <Eigen/Dense>
#include <vector>

#include "include/types.h"
#include "utils/thread_partitioned_matrix.h"

namespace eccapfim {
// The mass system A = I + dt^2/4 curl_B curl_E + (dt/2) M_p on the E unknowns,
// three consecutive components per node, solved by right-preconditioned
// restarted GMRES with the inverses of the 3x3 node blocks of A.
class MassSystem {
   public:
    using Vector = Eigen::VectorXd;

    // Takes A and prepares the products and the preconditioner.
    void factor(Operator matrix);

    const Operator& matrix() const {
        return matrix_;
    }

    int rows() const {
        return static_cast<int>(matrix_.rows());
    }

    void multiply(const Vector& x, Vector& y) const;
    void apply_preconditioner(const Vector& x, Vector& y) const;
    // Returns false if not converged within `max_iterations`.
    bool solve_gmres(const Vector& rhs, Vector& x, double tolerance, int restart, int max_iterations,
                     int& iterations) const;

   private:
    Operator matrix_;
    // A split by rows between the threads, each part in memory first touched
    // by its thread: the products of the GMRES solve.
    ThreadPartitionedSparseMatrix<double> partitioned_;
    std::vector<Eigen::Matrix3d> block_inverse_;
    // GMRES workspace kept between solves: fresh vectors would pay the page
    // faults of their first touch on every call.
    mutable Vector residual_;
    mutable Vector product_;
    mutable Vector preconditioned_;
    mutable std::vector<Vector> basis_;
};
}   // namespace eccapfim
