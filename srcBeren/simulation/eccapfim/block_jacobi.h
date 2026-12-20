#pragma once

#include <Eigen/Core>
#include <Eigen/LU>
#include <stdexcept>
#include <vector>

#include "include/types.h"
#include "runtime/profiler.h"
#include "utils/blas.h"

namespace eccapfim {

// Block-Jacobi preconditioner for a field matrix laid out as three consecutive
// components per node. Keeps only the 3x3 diagonal node block inverses.
class BlockJacobi {
   public:
    using Vector = Eigen::VectorXd;

    void compute(const Operator& mat) {
        RECORD_TIMER;
        if (mat.rows() != mat.cols() || mat.rows() % 3 != 0) {
            throw std::invalid_argument("block-Jacobi requires a square matrix with three components per node");
        }
        const int blocks = static_cast<int>(mat.rows() / 3);
        inverse_.resize(static_cast<size_t>(blocks));

        const auto invert_block = [](const Eigen::Matrix3d& block) -> Eigen::Matrix3d {
            Eigen::FullPivLU<Eigen::Matrix3d> lu(block);
            if (lu.isInvertible()) {
                return lu.inverse();
            }
            Eigen::Matrix3d fallback = Eigen::Matrix3d::Zero();
            for (int i = 0; i < 3; ++i) {
                if (block(i, i) != 0.0) {
                    fallback(i, i) = 1.0 / block(i, i);
                }
            }
            return fallback;
        };

#pragma omp parallel for schedule(static) if (blas::useOmp(3 * blocks))
        for (int b = 0; b < blocks; ++b) {
            Eigen::Matrix3d block = Eigen::Matrix3d::Zero();
            for (int c1 = 0; c1 < 3; ++c1) {
                for (Operator::InnerIterator it(mat, 3 * b + c1); it; ++it) {
                    if (it.col() / 3 == b) {
                        block(c1, it.col() % 3) = it.value();
                    }
                }
            }
            inverse_[static_cast<size_t>(b)] = invert_block(block);
        }
    }

    void apply(const Vector& b, Vector& x) const {
        const Eigen::Index expected = 3 * static_cast<Eigen::Index>(inverse_.size());
        if (b.rows() != expected) {
            throw std::invalid_argument("block-Jacobi rhs size mismatch");
        }
        RECORD_TIMER_PARAMS(static_cast<int64_t>(b.rows()) * (2 + 3) * sizeof(double), timer::MeasureUnit::byte);
        x.resize(b.rows());
        const int blocks = static_cast<int>(inverse_.size());
#pragma omp parallel for schedule(static) if (blas::useOmp(3 * blocks))
        for (int node = 0; node < blocks; ++node) {
            const Eigen::Index i = 3 * static_cast<Eigen::Index>(node);
            const Eigen::Vector3d rhs(b[i], b[i + 1], b[i + 2]);
            const Eigen::Vector3d solution = inverse_[static_cast<size_t>(node)] * rhs;
            x[i] = solution[0];
            x[i + 1] = solution[1];
            x[i + 2] = solution[2];
        }
    }

   private:
    std::vector<Eigen::Matrix3d> inverse_;
};

}   // namespace eccapfim
