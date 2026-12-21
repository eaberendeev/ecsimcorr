#include "solverSLE.h"

#include "corrector_solver.h"
#include "grid/domain.h"
#include "predictor_solver.h"
#include "utils/containers.h"
#include "utils/sparse.h"
#include "utils/thread_partitioned_matrix.h"

template <typename OperatorType, typename VectorType, typename Diagonal>
bool bicgstab_iteration_impl(const OperatorType& A, const VectorType& rhs, VectorType& x, const Diagonal& diagonal,
                             size_t& iters, double& tol_error, double& divergenceNorm,
                             std::array<VectorType, 8>& work) {
    RECORD_TIMER;

    using std::abs;
    using std::sqrt;
    const double tol = tol_error;
    const int maxIters = iters;
    const int n = x.size();

    using base_t = std::remove_reference_t<decltype(x[0])>;

    // The field systems use identity preconditioning. In that case y=p
    // and z=s, so the two extra vectors and divisions disappear.
    constexpr bool preconditioned = !std::is_same_v<Diagonal, std::nullptr_t>;
    for (int k = 0; k < (preconditioned ? 8 : 6); ++k) {
        work[k].resize(n);
    }
    VectorType& r = work[0];
    spmv(A, x, r);
    blas::axpby(base_t{1}, rhs, base_t{-1}, r);

    VectorType& r0 = work[1];
    blas::copy(r, r0);
    double r0_sqnorm = blas::squaredNorm(r0);
    const double rhs_sqnorm = blas::squaredNorm(rhs);
    if (rhs_sqnorm == 0) {
        blas::fill(x, base_t{0});
        iters = 0;
        tol_error = 0.0;
        divergenceNorm = 0.0;
        return true;
    }
    double rho = 1;
    double alpha = 1;
    double w = 1;
    VectorType& v = work[2];
    VectorType& p = work[3];
    blas::fill(v, base_t{0});
    blas::fill(p, base_t{0});
    VectorType& s = work[4];
    VectorType& t = work[5];
    VectorType& y = preconditioned ? work[6] : p;
    VectorType& z = preconditioned ? work[7] : s;
    const double tol2 = tol * tol * rhs_sqnorm;
    const double eps2 = Eigen::NumTraits<double>::epsilon() * Eigen::NumTraits<double>::epsilon();
    int iteration = 0;

    double rSquared = r0_sqnorm;
    while (std::isfinite(rSquared) && rSquared > tol2 && iteration < maxIters) {
        timer::FlatTimer loopTimer("single iteration", iteration);

        double rho_old = rho;
        rho = blas::dot(r0, r);
        if (abs(rho) < eps2 * r0_sqnorm) {
            // Restart: rebuild the true residual and start BiCGSTAB over with
            // the first-iteration state (rho_old=1, alpha=1, w=1, p=0, v=0).
            spmv(A, x, r);
            blas::axpby(base_t{1}, rhs, base_t{-1}, r);
            r0 = r;
            rho = r0_sqnorm = blas::squaredNorm(r);
            rho_old = 1.0;
            alpha = 1.0;
            w = 1.0;
            blas::fill(p, base_t{0});
            blas::fill(v, base_t{0});
        }
        if (!std::isfinite(rho) || rho == 0.0 || rho_old == 0.0 || w == 0.0) {
            break;
        }
        const double beta = (rho / rho_old) * (alpha / w);
        if (!std::isfinite(beta)) {
            break;
        }

        timer::FlatTimer timerOmp1("OMP section 1", n * sizeof(p[0]) * 4, timer::MeasureUnit::byte);
#pragma omp parallel for simd
        for (int i = 0; i < n; i++) {
            p(i) = r(i) + beta * (p(i) - w * v(i));
            if constexpr (preconditioned) {
                y(i) = p(i) / diagonal(i);
            }
        }
        timerOmp1.finish();

        spmv(A, y, v);

        const double denominator = blas::dot(r0, v);
        if (!std::isfinite(denominator) || denominator == 0.0) {
            break;
        }
        alpha = rho / denominator;
        if (!std::isfinite(alpha)) {
            break;
        }

        timer::FlatTimer timerOmp2("OMP section 2", n * sizeof(s[0]) * 4, timer::MeasureUnit::byte);
#pragma omp parallel for simd
        for (int i = 0; i < n; i++) {
            s(i) = r(i) - alpha * v(i);
            if constexpr (preconditioned) {
                z(i) = s(i) / diagonal(i);
            }
        }
        timerOmp2.finish();
        // An exact alpha step needs neither an omega division nor another SpMV.
        const double sSquared = blas::squaredNorm(s);
        if (std::isfinite(sSquared) && sSquared <= tol2) {
#pragma omp parallel for simd
            for (int j = 0; j < n; ++j) {
                x(j) += alpha * y(j);
            }
            ++iteration;
            break;
        }
        if (!std::isfinite(sSquared)) {
            break;
        }
        spmv(A, z, t);

        w = blas::normalizedDot(t, s);
        if (!std::isfinite(w) || w == 0.0) {
            break;
        }

        // x += alpha * y + w * z;
        // r = s - w * t;
        timer::FlatTimer timerOmp3("OMP section 3", n * sizeof(x[0]) * 5, timer::MeasureUnit::byte);
#pragma omp parallel for simd
        for (int i = 0; i < n; i++) {
            x(i) += alpha * y(i) + w * z(i);
            r(i) = s(i) - w * t(i);
        }
        timerOmp3.finish();
        rSquared = blas::squaredNorm(r);
        ++iteration;
    }

    // A recurrence can underestimate residuals; success is decided from A*x-b.
    spmv(A, x, r);
    blas::axpby(base_t{1}, rhs, base_t{-1}, r);
    rSquared = blas::squaredNorm(r);
    tol_error = sqrt(rSquared / rhs_sqnorm);
    divergenceNorm = sqrt(rSquared);
    iters = iteration;
    return std::isfinite(rSquared) && rSquared <= tol2;
}

// Relative accuracy of each float correction; measured on ECSIM predictor matrices (c dt/dx = 3..5), looser
// corrections need more refinement steps but fewer float iterations in total.
constexpr double correctionTolerance = 1e-2;

// Mixed-precision iterative refinement: the residual is formed with the double matrix, each correction solves
// A y = r / |r| with the float matrix and vectors. Corrections get at most half of the iteration budget; one that
// does not halve its float residual is dropped, and one that does not halve the double residual (float accuracy
// reached) ends refinement. Double BiCGSTAB finishes with the rest of the budget.
template <class Full, class Lower, class Diagonal>
bool solve_refined(const Full& full, const Lower& lower, const Field3d& rhs, Field3d& x, const Diagonal& diagonal,
                   size_t& iters, double& tol_error, double& divergenceNorm, RefinementBuffers& buffers) {
    const double rhs_norm = std::sqrt(blas::squaredNorm(rhs));
    if (rhs_norm == 0) {
        x.setZero();
        iters = 0;
        tol_error = 0;
        divergenceNorm = 0;
        return true;
    }

    const double target = tol_error * rhs_norm;
    const int n = x.size();
    Field3d& residual = buffers.residual;
    Field3dFp32& correction_rhs = buffers.rhs;
    Field3dFp32& correction = buffers.correction;

    residual.resize(n);
    correction_rhs.resize(n);
    correction.resize(n);
    constexpr bool preconditioned = !std::is_same_v<Diagonal, std::nullptr_t>;
    if constexpr (preconditioned) {
        buffers.diagonal.resize(n);
        blas::copy(diagonal, buffers.diagonal);
    }
    const size_t float_budget = iters / 2;
    size_t used = 0;
    double previous = std::numeric_limits<double>::infinity();
    while (true) {
        timer::commonTimer timerLoop("refinement iteration");
        spmv(full, x, residual);
        blas::axpby(1.0, rhs, -1.0, residual);
        const double norm = std::sqrt(blas::squaredNorm(residual));
        if (norm <= target) {
            iters = used;
            tol_error = norm / rhs_norm;
            divergenceNorm = norm;
            return true;
        }
        // A nonfinite residual also ends refinement; double BiCGSTAB reports it.
        if (used >= float_budget || !std::isfinite(norm) || norm > 0.5 * previous) {
            break;
        }
        previous = norm;
        // A unit right-hand side keeps the float dot products in range as the residual shrinks.
        residual *= 1.0 / norm;
        blas::copy(residual, correction_rhs);
        correction.setZero();
        size_t correction_iters = float_budget - used;
        double correction_tol = correctionTolerance;
        if constexpr (preconditioned) {
            bicgstab_iteration_impl(lower, correction_rhs, correction, buffers.diagonal, correction_iters,
                                    correction_tol, divergenceNorm, buffers.krylov);
        } else {
            bicgstab_iteration_impl(lower, correction_rhs, correction, nullptr, correction_iters, correction_tol,
                                    divergenceNorm, buffers.krylov);
        }
        used += correction_iters;
        // A breakdown can leave a correction that does not reduce its residual; x keeps the last good iterate.
        if (!(correction_tol <= 0.5)) {
            break;
        }
#pragma omp parallel for simd
        for (int i = 0; i < n; ++i) {
            x(i) += norm * correction(i);
        }
    }
    size_t rest = iters - std::min(iters, used);
    const bool success =
        bicgstab_iteration_impl(full, rhs, x, diagonal, rest, tol_error, divergenceNorm, buffers.full_krylov);
    iters = used + rest;
    return success;
}

template <typename DoubleMatrix, typename MatrixArray>
bool refine_in_float(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal, size_t& iters,
                     double& tol_error, double& divergenceNorm) {
    RECORD_TIMER;
    RefinementBuffers buffers;
    if (!envOptions::useMixedPrecision()) {
        const DoubleMatrix full(A);
        return bicgstab_iteration_impl(full, rhs, x, diagonal, iters, tol_error, divergenceNorm, buffers.full_krylov);
    }
    const MatrixArray matrices(A);
    const typename MatrixArray::template view_t<double> full = matrices.template get<double>();
    const typename MatrixArray::template view_t<float> lower = matrices.template get<float>();
    return solve_refined(full, lower, rhs, x, diagonal, iters, tol_error, divergenceNorm, buffers);
}

bool bicgstab_iteration_mixed_precision(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal,
                                        size_t& iters, double& tol_error, double& divergenceNorm) {
    return refine_in_float<ThreadPartitionedSparseMatrix<double>, ThreadPartitionedSparseMatrixArray<double, float>>(
        A, rhs, x, diagonal, iters, tol_error, divergenceNorm);
}

bool bicgstab_iteration_mixed_precision_greedy(const Operator& A, const Field3d& rhs, Field3d& x,
                                               const Field3d& diagonal, size_t& iters, double& tol_error,
                                               double& divergenceNorm) {
    return refine_in_float<GreedyThreadPartitionedSparseMatrix<double>,
                           GreedyThreadPartitionedSparseMatrixArray<double, float>>(A, rhs, x, diagonal, iters,
                                                                                    tol_error, divergenceNorm);
}

template <typename VectorType>
bool bicgstab_iteration(const Operator& A, const VectorType& rhs, VectorType& x, const VectorType& diagonal,
                        size_t& iters, double& tol_error, double& divergenceNorm) {
    static_assert(std::is_same_v<VectorType, Field3d>);   // implemented only for Field3d yet
    return bicgstab_iteration_mixed_precision(A, rhs, x, diagonal, iters, tol_error, divergenceNorm);
}

template bool bicgstab_iteration<Field3d>(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal,
                                          size_t& iters, double& tol_error, double& divergenceNorm);

namespace {
// Split the original CSR by nonzeros. A large fixed chunk of rows can
// leave cores idle when most of the response sits in a small plasma column.
template <typename Scalar>
struct CsrRows {
    const Operator& matrix;
    const Scalar* values;
};

template <typename Scalar, typename Vector>
void spmv(const CsrRows<Scalar>& rows, const Vector& x, Vector& result) {
    RECORD_TIMER;
    const Operator& matrix = rows.matrix;
    const int* starts = matrix.outerIndexPtr();
    const int* columns = matrix.innerIndexPtr();
    const Scalar* values = rows.values;
#pragma omp parallel
    {
        const int tid = omp_get_thread_num();
        const int threads = omp_get_num_threads();
        const int n = matrix.rows();
        const auto split = [&](int part) -> int {
            if (part == threads) {
                return n;
            }
            return std::lower_bound(starts, starts + n, int64_t(matrix.nonZeros()) * part / threads) - starts;
        };
        const int end = split(tid + 1);
        for (int i = split(tid); i < end; ++i) {
            double sum = 0;
            for (int j = starts[i]; j < starts[i + 1]; ++j) {
                sum += double(values[j]) * double(x[columns[j]]);
            }
            result[i] = Scalar(sum);
        }
    }
}

// The CSR operator always determines the final double residual. Only the
// approximate correction may use packed coefficients.
template <typename Lower>
double solve_field(const Operator& matrix, const Lower& lower, const Field3d& rhs, Field3d& solution,
                   RefinementBuffers& buffers) {
    const CsrRows<double> full{matrix, matrix.valuePtr()};
    size_t iterations = SLE_SOLVER_MAX_ITERATIONS;
    double tolerance = SLE_SOLVER_TOLERANCE;
    double residual = 0;
    const bool success =
        envOptions::useMixedPrecision()
            ? solve_refined(full, lower, rhs, solution, nullptr, iterations, tolerance, residual, buffers)
            : bicgstab_iteration_impl(full, rhs, solution, nullptr, iterations, tolerance, residual,
                                      buffers.full_krylov);
    if (!success || !std::isfinite(tolerance)) {
        report_solver_failure(iterations, tolerance);
    }
    return residual;
}

// Owner coordinates on opposite sides of a periodic seam differ by
// almost one period. The stencil spans at most two nodes on either side.
int neighbor_offset(int delta, int cells, bool periodic) {
    if (periodic) {
        if (delta > cells / 2) {
            return delta - cells;
        }
        if (delta < -cells / 2) {
            return delta + cells;
        }
    }
    return delta;
}
}   // namespace

void PredictorSolver::rebuild_plan(const Operator& matrix, const Operator& pattern, const std::vector<int>& storage,
                                   const std::vector<int>& unknown_index, const Domain& domain,
                                   const std::array<bool, 3>& periodic) {
    RECORD_TIMER;
    const Grid& grid = domain.grid;
    const int n = matrix.rows();
    assert(matrix.cols() == n && pattern.rows() == n && pattern.cols() == n && "matrix and pattern sizes agree");
    assert(std::ssize(storage) == n && "one stored component per unknown");
    assert(std::ssize(unknown_index) == 3 * domain.total_size() && "one entry per stored component");
    blocks_.clear();
    padded_source_.clear();
    input_.clear();
    slot_order_.clear();
    shifts_ = {};
    padded_nodes_ = 0;
    has_packed_blocks_ = false;

    // A short periodic axis aliases distinct offsets. With no packed blocks
    // multiply() partitions the whole CSR by nonzeros across the current team.
    for (int axis = 0; axis < 3; ++axis) {
        if (periodic[axis] && grid.num_cells(axis) < 5) {
            return;
        }
    }
    if (grid.num_cells(2) < lanes && periodic[2]) {
        return;
    }

    const int64_t padded_size_y = int64_t(grid.size(1)) + 4;
    const int64_t padded_size_z = int64_t(grid.size(2)) + 4;
    const int64_t padded_size_x = int64_t(grid.size(0)) + 4;
    const int64_t stride_x = padded_size_y * padded_size_z;
    const int64_t stride_y = padded_size_z;
    const int64_t padded_nodes = padded_size_x * stride_x;

    const auto padded_index = [&](int x, int y, int z) -> int64_t {
        const int64_t px = int64_t(x) + 2;
        const int64_t py = int64_t(y) + 2;
        const int64_t pz = int64_t(z) + 2;
        return px * stride_x + py * stride_y + pz;
    };

    const int64_t min_pattern_entries = int64_t(span) * int64_t(width) / 2;
    const auto can_pack = [&](int begin, std::array<uint8_t, int64_t(span) * width>& order, bool& full_width,
                              bool& canonical) -> bool {
        full_width = true;
        canonical = true;
        if (n - begin < span) {
            return false;
        }
        if (storage[begin] % components != 0) {
            return false;
        }
        for (int run = 1; run < span; ++run) {
            if (int64_t(storage[begin + run]) != int64_t(storage[begin]) + run) {
                return false;
            }
        }
        const int base_node = storage[begin] / components;
        const int z0 = grid.pos_sind(base_node, Axis::Z);
        if (z0 + lanes > grid.size(2)) {
            return false;
        }
        const int pattern_begin = pattern.outerIndexPtr()[begin];
        const int pattern_end = pattern.outerIndexPtr()[begin + span];
        if (int64_t(pattern_end - pattern_begin) < min_pattern_entries) {
            return false;
        }
        std::array<char, width> seen{};
        for (int run = 0; run < span; ++run) {
            const int row = begin + run;
            const int row_storage = storage[row];
            const int row_component = row_storage % components;
            const std::array<int, 4> row_node = grid.pos_vind_range(row_storage);
            seen.fill(0);
            const int row_pattern_begin = pattern.outerIndexPtr()[row];
            const int row_pattern_end = pattern.outerIndexPtr()[row + 1];
            const int row_entries = row_pattern_end - row_pattern_begin;
            if (row_entries != width) {
                full_width = false;
            }
            for (int p = row_pattern_begin; p < row_pattern_end; ++p) {
                const int col = pattern.innerIndexPtr()[p];
                if (col < 0 || col >= n) {
                    return false;
                }
                const int col_storage = storage[col];
                const int col_component = col_storage % components;
                const std::array<int, 4> col_node = grid.pos_vind_range(col_storage);
                Vector3I offset;
                for (int axis = 0; axis < 3; ++axis) {
                    offset[axis] =
                        neighbor_offset(col_node[axis] - row_node[axis], grid.num_cells(axis), periodic[axis]);
                    if (std::abs(offset[axis]) > 2) {
                        return false;
                    }
                }
                const int slot = response_couplings::positions()[row_component][response_couplings::detail::box_index(
                    col_component, offset)];
                if (slot < 0 || seen[slot]) {
                    return false;
                }
                seen[slot] = 1;
                const int local = p - row_pattern_begin;
                if (row_entries == width) {
                    order[int64_t(run) * width + local] = static_cast<uint8_t>(slot);
                    if (slot != local) {
                        canonical = false;
                    }
                }
            }
        }
        return true;
    };

    int i = 0;
    while (i < n) {
        std::array<uint8_t, int64_t(span) * width> order;
        bool full_width = false;
        bool canonical = false;
        if (can_pack(i, order, full_width, canonical)) {
            const int base_node = storage[i] / components;
            const int x = grid.pos_sind(base_node, Axis::X);
            const int y = grid.pos_sind(base_node, Axis::Y);
            const int z = grid.pos_sind(base_node, Axis::Z);
            int64_t order_offset = -2;
            if (full_width) {
                if (canonical) {
                    order_offset = -1;
                } else {
                    order_offset = std::ssize(slot_order_);
                    slot_order_.insert(slot_order_.end(), order.begin(), order.end());
                }
            }
            blocks_.push_back({i, i + span, 0, padded_index(x, y, z), order_offset});
            has_packed_blocks_ = true;
            i += span;
        } else {
            constexpr int fallback_chunk_rows = 256;
            if (!blocks_.empty() && blocks_.back().padded_node < 0 &&
                blocks_.back().end - blocks_.back().begin < fallback_chunk_rows) {
                blocks_.back().end = i + 1;
            } else {
                blocks_.push_back({i, i + 1, 0, -1, -2});
            }
            ++i;
        }
    }
    if (!has_packed_blocks_) {
        return;
    }

    padded_nodes_ = padded_nodes;
    for (int c = 0; c < components; ++c) {
        const std::array<std::array<int, 4>, width>& table = response_couplings::couplings(c);
        for (int j = 0; j < width; ++j) {
            const int dx = table[j][0];
            const int dy = table[j][1];
            const int dz = table[j][2];
            const int column_component = table[j][3];
            shifts_[c][j] = int64_t(column_component) * padded_nodes_ + int64_t(dx) * stride_x +
                            int64_t(dy) * stride_y + int64_t(dz);
        }
    }
    padded_source_.assign(static_cast<size_t>(3 * padded_nodes_), -1);
#pragma omp parallel for schedule(static)
    for (int64_t pnode = 0; pnode < padded_nodes_; ++pnode) {
        const int64_t px = pnode / stride_x;
        const int64_t remainder = pnode % stride_x;
        const int64_t py = remainder / stride_y;
        const int64_t pz = remainder % padded_size_z;
        const int raw[3] = {static_cast<int>(px) - 2, static_cast<int>(py) - 2, static_cast<int>(pz) - 2};
        int owner[3] = {0, 0, 0};
        bool stored = true;
        for (int axis = 0; axis < 3; ++axis) {
            owner[axis] = grid.node_owner(raw[axis], axis, periodic[axis]);
            stored = stored && owner[axis] >= 0 && owner[axis] < grid.size(axis);
        }
        if (!stored) {
            continue;
        }
        for (int c = 0; c < components; ++c) {
            const int source = domain.vind(owner[0], owner[1], owner[2], c);
            padded_source_[static_cast<size_t>(int64_t(c) * padded_nodes_ + pnode)] = unknown_index[source];
        }
    }
    input_.resize(static_cast<size_t>(3 * padded_nodes_));

    cells_ = {grid.num_cells(0), grid.num_cells(1), grid.num_cells(2)};
    periodic_ = periodic;
    node_coords_.resize(static_cast<size_t>(grid.total_size()));
#pragma omp parallel for collapse(3)
    for (int x = 0; x < grid.size(0); ++x) {
        for (int y = 0; y < grid.size(1); ++y) {
            for (int z = 0; z < grid.size(2); ++z) {
                node_coords_[static_cast<size_t>(grid.sind(x, y, z))] = Vector3I(x, y, z);
            }
        }
    }
}

void PredictorSolver::prepare(const Operator& matrix, const Operator& pattern, const std::vector<int>& storage,
                              const std::vector<int>& unknown_index, const Domain& domain,
                              const std::array<bool, 3>& periodic, int pattern_generation) {
    RECORD_TIMER;
    matrix_ = &matrix;
    if (!envOptions::useMixedPrecision()) {
        return;
    }
    assert(matrix.isCompressed() && pattern.isCompressed());
    const int* outer = matrix.outerIndexPtr();
    const int* columns = matrix.innerIndexPtr();
    const double* values = matrix.valuePtr();
    if (pattern_ != &pattern || plan_pattern_generation_ != pattern_generation) {
        rebuild_plan(matrix, pattern, storage, unknown_index, domain, periodic);
        pattern_ = &pattern;
        plan_pattern_generation_ = pattern_generation;
    }
    if (!has_packed_blocks_) {
        copy_float_coefficients(matrix, coefficients_);
        return;
    }
    const response_couplings::PositionTable& slots = response_couplings::positions();
    int64_t count = 0;
    for (Block& block : blocks_) {
        block.offset = count;
        if (block.padded_node < 0) {
            count += int64_t(outer[block.end]) - int64_t(outer[block.begin]);
        } else {
            count += int64_t(span) * int64_t(width);
        }
    }
    assert(count >= 0);
    coefficients_.resize(static_cast<size_t>(count));

    const int64_t packed_entries = int64_t(span) * int64_t(width);
#pragma omp parallel for schedule(dynamic, 8)
    for (int b = 0; b < std::ssize(blocks_); ++b) {
        const Block& block = blocks_[b];
        float* output = coefficients_.data() + block.offset;
        if (block.padded_node < 0) {
            for (int q = outer[block.begin]; q < outer[block.end]; ++q) {
                output[q - outer[block.begin]] = float(values[q]);
            }
            continue;
        }
        bool full_rows = block.order_offset >= -1;
        if (full_rows) {
            for (int i = block.begin; i < block.end; ++i) {
                if (outer[i + 1] - outer[i] != width) {
                    full_rows = false;
                    break;
                }
            }
        }
        if (full_rows) {
            const uint8_t* order = block.order_offset >= 0 ? slot_order_.data() + block.order_offset : nullptr;
            for (int i = block.begin; i < block.end; ++i) {
                const int local = i - block.begin;
                const int row_component = local % components;
                const int lane = local / components;
                float* row_output = output + int64_t(row_component) * width * lanes + lane;
                const double* row_values = values + outer[i];
                if (order == nullptr) {
                    for (int j = 0; j < width; ++j) {
                        row_output[int64_t(j) * lanes] = float(row_values[j]);
                    }
                } else {
                    const uint8_t* row_order = order + int64_t(local) * width;
                    for (int j = 0; j < width; ++j) {
                        row_output[int64_t(row_order[j]) * lanes] = float(row_values[j]);
                    }
                }
            }
            continue;
        }
        std::fill(output, output + packed_entries, 0.0f);
        for (int i = block.begin; i < block.end; ++i) {
            const int local = i - block.begin;
            const int row_component = local % components;
            const int lane = local / components;
            const int row_storage = storage[i];
            assert(row_storage % components == row_component && "packed block rows follow node order");
            const Vector3I& row_node = node_coords_[static_cast<size_t>(row_storage / components)];
            float* row_output = output + int64_t(row_component) * width * lanes + lane;
            for (int q = outer[i]; q < outer[i + 1]; ++q) {
                const int col = columns[q];
                const int col_storage = storage[col];
                const int col_component = col_storage % components;
                const Vector3I& col_node = node_coords_[static_cast<size_t>(col_storage / components)];
                Vector3I offset = col_node - row_node;
                for (int axis = 0; axis < 3; ++axis) {
                    offset[axis] = neighbor_offset(offset[axis], cells_[axis], periodic_[axis]);
                    assert(std::abs(offset[axis]) <= 2);
                }
                const int code = response_couplings::detail::box_index(col_component, offset);
                const int slot = slots[row_component][code];
                assert(slot >= 0 && "A is a subset of the checked response pattern");
                row_output[int64_t(slot) * lanes] = float(values[q]);
            }
        }
    }
}

void PredictorSolver::multiply(const Field3dFp32& x, Field3dFp32& result) const {
    RECORD_TIMER;
    assert(matrix_ && envOptions::useMixedPrecision() && &x != &result);
    const Operator& matrix = *matrix_;
    if (!has_packed_blocks_) {
        spmv(CsrRows<float>{matrix, coefficients_.data()}, x, result);
        return;
    }
    const int* outer = matrix.outerIndexPtr();
    const int* columns = matrix.innerIndexPtr();
#pragma omp parallel
    {
#pragma omp for schedule(static)
        for (int64_t pos = 0; pos < 3 * padded_nodes_; ++pos) {
            const int u = padded_source_[static_cast<size_t>(pos)];
            input_[static_cast<size_t>(pos)] = u >= 0 ? x[u] : 0.0f;
        }
        const int tid = omp_get_thread_num();
        const int threads = omp_get_num_threads();
        const auto split = [&](int part) -> int {
            if (part == threads) {
                return static_cast<int>(std::ssize(blocks_));
            }
            const int64_t cut = int64_t(coefficients_.size()) * part / threads;
            const auto it =
                std::lower_bound(blocks_.begin(), blocks_.end(), cut,
                                 [](const Block& block, int64_t offset) -> bool { return block.offset < offset; });
            return static_cast<int>(it - blocks_.begin());
        };
        const int begin = split(tid);
        const int end = split(tid + 1);
        for (int b = begin; b < end; ++b) {
            const Block& block = blocks_[b];
            const float* values = coefficients_.data() + block.offset;
            if (block.padded_node < 0) {
                for (int i = block.begin; i < block.end; ++i) {
                    double sum = 0;
                    for (int j = outer[i]; j < outer[i + 1]; ++j) {
                        sum += double(values[j - outer[block.begin]]) * double(x[columns[j]]);
                    }
                    result[i] = sum;
                }
                continue;
            }
            for (int c = 0; c < components; ++c) {
                double sum[lanes] = {};
                for (int j = 0; j < width; ++j) {
                    const float* in = input_.data() + block.padded_node + shifts_[c][j];
                    const float* weight = values + (c * width + j) * lanes;
#pragma omp simd
                    for (int lane = 0; lane < lanes; ++lane) {
                        sum[lane] += double(weight[lane]) * double(in[lane]);
                    }
                }
                for (int lane = 0; lane < lanes; ++lane) {
                    result[block.begin + lane * components + c] = float(sum[lane]);
                }
            }
        }
    }
}

void spmv(const PredictorSolver& solver, const Field3dFp32& x, Field3dFp32& result) {
    solver.multiply(x, result);
}

double PredictorSolver::solve(const Field3d& rhs, Field3d& solution) {
    RECORD_TIMER;
    assert(matrix_);
    return solve_field(*matrix_, *this, rhs, solution, buffers_);
}

double CorrectorSolver::solve(const Field3d& rhs, Field3d& solution) {
    RECORD_TIMER;
    assert(matrix_);
    return solve_field(*matrix_, CsrRows<float>{*matrix_, coefficients_.data()}, rhs, solution, buffers_);
}
