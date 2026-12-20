#pragma once

#include <Eigen/Core>
#include <Eigen/LU>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "include/types.h"
#include "runtime/profiler.h"
#include "utils/blas.h"

namespace solvers {

// Block-Jacobi preconditioner inverting the diagonal spatial-node blocks of a
// field matrix. Supports both uniform 3x3 blocks (periodic / full-component
// layout) and variable 1x1..3x3 node blocks produced when non-periodic
// boundaries fix individual field components.
class BlockJacobi {
   public:
    using Vector = Eigen::VectorXd;

    // Uniform 3x3 block layout: three consecutive components per spatial node.
    void compute(const Operator& mat) {
        RECORD_TIMER;
        if (mat.rows() != mat.cols() || mat.rows() % 3 != 0) {
            throw std::invalid_argument("block-Jacobi requires a square matrix with three components per node");
        }
        rows_ = static_cast<int>(mat.rows());
        uniform_3x3_ = true;
        block_offsets_.clear();
        const int blocks = rows_ / 3;
        inverse_.resize(static_cast<size_t>(blocks));

#pragma omp parallel for schedule(static) if (blas::useOmp(rows_))
        for (int b = 0; b < blocks; ++b) {
            Eigen::Matrix3d block = Eigen::Matrix3d::Zero();
            for (int c1 = 0; c1 < 3; ++c1) {
                for (Operator::InnerIterator it(mat, 3 * b + c1); it; ++it) {
                    if (it.col() / 3 == b) {
                        block(c1, it.col() % 3) = it.value();
                    }
                }
            }
            inverse_[static_cast<size_t>(b)] = invert_3x3(block);
        }
    }

    // General layout grouped by spatial node storage_index[u] / 3.
    // Consecutive unknowns sharing a spatial node form one 1x1, 2x2, or 3x3 block.
    void compute(const Operator& mat, const std::vector<int>& storage_index) {
        RECORD_TIMER;
        if (mat.rows() != mat.cols() || static_cast<int>(storage_index.size()) != mat.rows()) {
            throw std::invalid_argument("block-Jacobi requires square matrix matching storage_index");
        }
        rows_ = static_cast<int>(mat.rows());
        block_offsets_.clear();
        block_offsets_.reserve(static_cast<size_t>(rows_ / 3 + 2));
        block_offsets_.push_back(0);
        bool all_three = (rows_ % 3 == 0);
        int u = 0;
        while (u < rows_) {
            const int node = storage_index[static_cast<size_t>(u)] / 3;
            int end = u + 1;
            while (end < rows_ && end - u < 3 && storage_index[static_cast<size_t>(end)] / 3 == node) {
                ++end;
            }
            if (end - u != 3) {
                all_three = false;
            }
            block_offsets_.push_back(end);
            u = end;
        }
        if (all_three) {
            compute(mat);
            return;
        }

        uniform_3x3_ = false;
        const int blocks = static_cast<int>(block_offsets_.size()) - 1;
        inverse_.resize(static_cast<size_t>(blocks));

#pragma omp parallel for schedule(static) if (blas::useOmp(rows_))
        for (int b = 0; b < blocks; ++b) {
            const int r0 = block_offsets_[static_cast<size_t>(b)];
            const int r1 = block_offsets_[static_cast<size_t>(b + 1)];
            const int sz = r1 - r0;
            Eigen::Matrix3d inv = Eigen::Matrix3d::Zero();
            if (sz == 1) {
                double diag = 0.0;
                for (Operator::InnerIterator it(mat, r0); it; ++it) {
                    if (it.col() == r0) {
                        diag = it.value();
                        break;
                    }
                }
                inv(0, 0) = diag != 0.0 ? 1.0 / diag : 0.0;
            } else if (sz == 2) {
                Eigen::Matrix2d block = Eigen::Matrix2d::Zero();
                for (int r = 0; r < 2; ++r) {
                    for (Operator::InnerIterator it(mat, r0 + r); it; ++it) {
                        const int c = it.col() - r0;
                        if (c >= 0 && c < 2) {
                            block(r, c) = it.value();
                        }
                    }
                }
                inv.topLeftCorner<2, 2>() = invert_2x2(block);
            } else {
                Eigen::Matrix3d block = Eigen::Matrix3d::Zero();
                for (int r = 0; r < 3; ++r) {
                    for (Operator::InnerIterator it(mat, r0 + r); it; ++it) {
                        const int c = it.col() - r0;
                        if (c >= 0 && c < 3) {
                            block(r, c) = it.value();
                        }
                    }
                }
                inv = invert_3x3(block);
            }
            inverse_[static_cast<size_t>(b)] = inv;
        }
    }

    void apply(const Vector& b, Vector& x) const {
        if (b.rows() != rows_) {
            throw std::invalid_argument("block-Jacobi rhs size mismatch");
        }
        RECORD_TIMER_PARAMS(static_cast<int64_t>(b.rows()) * (2 + 3) * sizeof(double), timer::MeasureUnit::byte);
        x.resize(b.rows());
        const int blocks = static_cast<int>(inverse_.size());
        if (uniform_3x3_) {
#pragma omp parallel for schedule(static) if (blas::useOmp(rows_))
            for (int node = 0; node < blocks; ++node) {
                const Eigen::Index i = 3 * static_cast<Eigen::Index>(node);
                const Eigen::Vector3d rhs(b[i], b[i + 1], b[i + 2]);
                const Eigen::Vector3d solution = inverse_[static_cast<size_t>(node)] * rhs;
                x[i] = solution[0];
                x[i + 1] = solution[1];
                x[i + 2] = solution[2];
            }
            return;
        }
#pragma omp parallel for schedule(static) if (blas::useOmp(rows_))
        for (int node = 0; node < blocks; ++node) {
            const int r0 = block_offsets_[static_cast<size_t>(node)];
            const int sz = block_offsets_[static_cast<size_t>(node + 1)] - r0;
            const Eigen::Matrix3d& inv = inverse_[static_cast<size_t>(node)];
            if (sz == 1) {
                x[r0] = inv(0, 0) * b[r0];
            } else if (sz == 2) {
                const double b0 = b[r0];
                const double b1 = b[r0 + 1];
                x[r0] = inv(0, 0) * b0 + inv(0, 1) * b1;
                x[r0 + 1] = inv(1, 0) * b0 + inv(1, 1) * b1;
            } else {
                const Eigen::Vector3d rhs(b[r0], b[r0 + 1], b[r0 + 2]);
                const Eigen::Vector3d solution = inv * rhs;
                x[r0] = solution[0];
                x[r0 + 1] = solution[1];
                x[r0 + 2] = solution[2];
            }
        }
    }

   private:
    static Eigen::Matrix2d invert_2x2(const Eigen::Matrix2d& block) {
        Eigen::FullPivLU<Eigen::Matrix2d> lu(block);
        if (lu.isInvertible()) {
            return lu.inverse();
        }
        Eigen::Matrix2d fallback = Eigen::Matrix2d::Zero();
        for (int i = 0; i < 2; ++i) {
            if (block(i, i) != 0.0) {
                fallback(i, i) = 1.0 / block(i, i);
            }
        }
        return fallback;
    }

    static Eigen::Matrix3d invert_3x3(const Eigen::Matrix3d& block) {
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
    }

    int rows_ = 0;
    bool uniform_3x3_ = true;
    std::vector<int> block_offsets_;
    std::vector<Eigen::Matrix3d> inverse_;
};

// Diagonal (Jacobi) preconditioner: equilibrates row scales without mixing
// staggered Yee components separated by half a cell.
class DiagonalPreconditioner {
   public:
    using Vector = Eigen::VectorXd;

    void compute(const Operator& mat) {
        RECORD_TIMER;
        if (mat.rows() != mat.cols()) {
            throw std::invalid_argument("diagonal preconditioner requires a square matrix");
        }
        const int rows = static_cast<int>(mat.rows());
        inv_diag_.resize(rows);
#pragma omp parallel for schedule(static) if (blas::useOmp(rows))
        for (int row = 0; row < rows; ++row) {
            double diag = 0.0;
            for (Operator::InnerIterator it(mat, row); it; ++it) {
                if (it.col() == row) {
                    diag = it.value();
                    break;
                }
            }
            inv_diag_[row] = (diag != 0.0 && std::isfinite(diag)) ? 1.0 / diag : 1.0;
        }
    }

    void apply(const Vector& b, Vector& x) const {
        if (b.rows() != inv_diag_.rows()) {
            throw std::invalid_argument("diagonal preconditioner rhs size mismatch");
        }
        x.resize(b.rows());
        blas::cwise_mul(inv_diag_, b, x);
    }

   private:
    Vector inv_diag_;
};

}   // namespace solvers
