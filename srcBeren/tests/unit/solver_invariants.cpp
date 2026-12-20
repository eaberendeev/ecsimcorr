#include <cmath>

#include "fields/block_jacobi.h"
#include "fields/gmres.h"
#include "fields/solverSLE.h"
#include "test_case.h"

bool bicgstab_iteration_mixed_precision(const Operator& A, const Field3d& rhs, Field3d& x, const Field3d& diagonal,
                                        size_t& iters, double& tolerance, double& residual);
bool bicgstab_iteration_mixed_precision_greedy(const Operator& A, const Field3d& rhs, Field3d& x,
                                               const Field3d& diagonal, size_t& iters, double& tolerance,
                                               double& residual);

// Float corrections must reach a double tolerance. [[1, 1], [1, 1 + 1e-8]] is singular in float, so the
// corrections stall and double BiCGSTAB must finish within the same iteration budget.
void mixed_precision_refines_to_double_accuracy() {
    for (const bool float_singular : {false, true}) {
        const int n = float_singular ? 2 : 12;
        Operator matrix(n, n);
        Field3d rhs(n), guess(n), diagonal(n), expected(n);
        guess.setZero();
        diagonal.data().setOnes();
        if (float_singular) {
            matrix.insert(0, 0) = 1;
            matrix.insert(0, 1) = 1;
            matrix.insert(1, 0) = 1;
            matrix.insert(1, 1) = 1 + 1e-8;
            expected[0] = 1;
            expected[1] = 1;
        } else {
            for (int i = 0; i < n; ++i) {
                matrix.insert(i, i) = i + 1;
                expected[i] = 1.0 / (i + 1);
            }
        }
        matrix.makeCompressed();
        rhs.data() = matrix * expected.data();
        for (const auto solve : {bicgstab_iteration_mixed_precision, bicgstab_iteration_mixed_precision_greedy}) {
            Field3d actual = guess;
            const size_t budget = 100;
            size_t iterations = budget;
            double tolerance = 1e-9;
            double reported_residual = 0;
            const bool success = solve(matrix, rhs, actual, diagonal, iterations, tolerance, reported_residual);
            const double residual = (matrix * actual.data() - rhs.data()).norm();
            check::require(success, "mixed solve did not reach the double tolerance");
            check::require(iterations <= budget, "mixed solve exceeded the total iteration budget");
            check::require(std::isfinite(residual) && residual / rhs.norm() <= 1e-9,
                           "mixed solve failed the independent residual criterion");
            check::near(reported_residual, residual, 1e-12 * rhs.norm(), "mixed solve reported an incorrect residual");
            if (!float_singular) {
                check::near((actual - expected).norm(), 0, 1e-8, "diagonal system has a known solution");
            }
        }
    }
}

// A known vector x_exact defines b=A*x_exact. The test independently measures
// ||A*x-b|| after the solve, rather than accepting the solver's success flag.
enum class KnownSystem { Identity, Diagonal, Nonsymmetric, ExactInitialGuess };

void solve_known_system(KnownSystem problem) {
    constexpr int size = 6;
    const bool identity = problem == KnownSystem::Identity;
    const bool coupled = problem == KnownSystem::Nonsymmetric || problem == KnownSystem::ExactInitialGuess;
    const bool exact_guess = problem == KnownSystem::ExactInitialGuess;
    Operator matrix(size, size);
    std::vector<Eigen::Triplet<double>> entries;
    for (int row = 0; row < size; ++row) {
        entries.emplace_back(row, row, identity ? 1 : 4 + row);
        if (coupled && row + 1 < size) {
            entries.emplace_back(row, row + 1, -0.3);
        }
        if (coupled && row > 0) {
            entries.emplace_back(row, row - 1, 0.2);
        }
    }
    matrix.setFromTriplets(entries.begin(), entries.end());
    Field3d expected(Vector3I(2, 1, 1), 3), rhs(expected.sizes(), 3), guess(expected.sizes(), 3), diagonal(size);
    for (int i = 0; i < size; ++i) {
        expected[i] = 0.25 + i * 0.4;
        guess[i] = exact_guess ? expected[i] : -0.1;
        diagonal[i] = matrix.coeff(i, i);
    }
    rhs.data() = matrix * expected.data();

    BicgstabSolver<Field3d> solver(matrix, diagonal);
    solver.setTolerance(1e-11);
    solver.setMaxIterations(100);
    const auto actual = solver.solveWithGuess(rhs, guess);
    const double residual = (matrix * actual.data() - rhs.data()).norm();
    std::cout << "measured ||A*x-b||=" << std::scientific << residual
              << " (limit 1e-9), iterations=" << solver.iterations() << '\n';
    check::require(solver.info(), "well-conditioned system reported failure");
    check::require(std::isfinite(residual) && residual < 1e-9, "solver returned an incorrect or non-finite solution");
    check::near(solver.error(), residual / rhs.norm(), 1e-10, "reported residual differs from actual");
    if (exact_guess) {
        check::require(solver.iterations() == 0, "exact initial guess should require no iterations");
    }
    if (identity) {
        check::require(solver.iterations() <= 2, "identity should converge in one alpha step per precision stage");
    }

    rhs.setZero();
    const auto zero = solver.solveWithGuess(rhs, expected);
    check::require(solver.info() && zero.norm() == 0, "zero RHS must give a finite zero solution");
}

void inconsistent_singular_system_reports_failure() {
    // 0*x=1 has no solution. Neither the solver nor its simulation wrapper may
    // report success just because iteration stopped.
    Operator matrix(3, 3);
    matrix.makeCompressed();
    Field3d rhs(3), guess(3);
    rhs.data().setOnes();
    guess.setZero();
    BicgstabSolver<Field3d> singular(matrix);
    singular.setMaxIterations(3);
    singular.solveWithGuess(rhs, guess);
    check::require(!singular.info(), "inconsistent singular system must report failure");
    check::require(std::isfinite(singular.error()) && singular.error() >= 0.9,
                   "breakdown must preserve an honest residual");
    bool rejected = false;
    try {
        solve_linear_system<BicgstabSolver<Field3d>>(matrix, rhs, guess, guess);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    check::require(rejected, "simulation wrapper must reject solver failure");
}

void invalid_preconditioner_and_stopping_parameters_are_rejected() {
    Operator preconditioner_matrix(64, 64);
    preconditioner_matrix.setIdentity();
    for (double invalid : {0.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        Field3d diagonal(64);
        diagonal.data().setOnes();
        // With two threads and chunks of 16, thread 1 must report this error.
        diagonal[63] = invalid;
        bool rejected = false;
        try {
            BicgstabSolver<Field3d> invalid_solver(preconditioner_matrix, diagonal);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        check::require(rejected, "invalid preconditioner diagonal must be rejected");
    }
    Operator matrix(3, 3);
    matrix.setIdentity();
    BicgstabSolver<Field3d> limited(matrix);
    for (double tolerance :
         {0.0, -1e-9, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        bool rejected = false;
        try {
            limited.setTolerance(tolerance);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        check::require(rejected, "invalid tolerance must not permit false solver success");
    }
    Field3d rhs(3), guess(3);
    rhs.data().setOnes();
    guess.setZero();
    limited.setMaxIterations(0);
    limited.solveWithGuess(rhs, guess);
    check::require(!limited.info(), "iteration budget exhausted without convergence must fail");
}

void gmres_and_block_jacobi_solve_skew_and_boundary_systems() {
    // 1. Uniform 3x3 skew-symmetric Hall-like system (large off-diagonal coupling).
    const int blocks = 12;
    const int n = 3 * blocks;
    std::vector<Eigen::Triplet<double>> entries;
    for (int b = 0; b < blocks; ++b) {
        const int r = 3 * b;
        const double hall = 25.0 + 2.0 * b;
        entries.emplace_back(r + 0, r + 0, 1.5);
        entries.emplace_back(r + 1, r + 1, 1.5);
        entries.emplace_back(r + 2, r + 2, 10.0);
        entries.emplace_back(r + 0, r + 1, -hall);
        entries.emplace_back(r + 1, r + 0, hall);
        const int next = 3 * ((b + 1) % blocks);
        entries.emplace_back(r + 0, next + 0, -0.2);
        entries.emplace_back(r + 1, next + 1, -0.2);
        entries.emplace_back(r + 2, next + 2, -0.1);
    }
    Operator hall_matrix(n, n);
    hall_matrix.setFromTriplets(entries.begin(), entries.end());
    hall_matrix.makeCompressed();

    Eigen::VectorXd expected(n);
    for (int i = 0; i < n; ++i) {
        expected[i] = std::sin(0.3 * i + 0.2);
    }
    const Eigen::VectorXd rhs = hall_matrix * expected;

    solvers::BlockJacobi precond;
    precond.compute(hall_matrix);
    solvers::GmresWorkspace workspace;
    solvers::GmresOptions options;
    options.rtol = 1e-12;
    options.restart = 20;
    options.max_iterations = 80;
    options.preconditioner = solvers::RightPreconditioner::Fixed;
    options.reorthogonalize = true;

    Eigen::VectorXd actual;
    const solvers::GmresResult res = solvers::solve_gmres(
        rhs, actual, options,
        [&hall_matrix](const Eigen::VectorXd& v, Eigen::VectorXd& out) { out.noalias() = hall_matrix * v; },
        [&precond](const Eigen::VectorXd& v, Eigen::VectorXd& out) { precond.apply(v, out); }, workspace);
    const double rel = (hall_matrix * actual - rhs).norm() / rhs.norm();
    check::require(res.ok && res.converged, "preconditioned GMRES must converge on Hall-like matrix");
    check::require(rel <= 1e-12, "preconditioned GMRES residual must meet tolerance");
    check::near(res.relative_residual, rel, 1e-13, "reported GMRES residual must match independent residual");
    check::near((actual - expected).norm(), 0.0, 1e-10, "preconditioned GMRES solution must match exact vector");

    // 2. Non-periodic boundary layout with mixed 1x1, 2x2, and 3x3 spatial-node blocks.
    const std::vector<int> storage_index{
        3 * 0 + 2,                         // node 0: 1 component (Ez)
        3 * 1 + 0, 3 * 1 + 1,              // node 1: 2 components (Ex, Ey)
        3 * 2 + 0, 3 * 2 + 1, 3 * 2 + 2,   // node 2: 3 components
        3 * 5 + 1,                         // node 5: 1 component (Ey)
        3 * 6 + 0, 3 * 6 + 2               // node 6: 2 components (Ex, Ez)
    };
    const int m = static_cast<int>(storage_index.size());
    std::vector<Eigen::Triplet<double>> mixed_entries;
    for (int i = 0; i < m; ++i) {
        mixed_entries.emplace_back(i, i, 2.0 + 0.5 * i);
    }
    // Skew couplings inside the 2x2 and 3x3 blocks and weak coupling between nodes.
    mixed_entries.emplace_back(1, 2, -15.0);
    mixed_entries.emplace_back(2, 1, 15.0);
    mixed_entries.emplace_back(3, 4, -20.0);
    mixed_entries.emplace_back(4, 3, 20.0);
    mixed_entries.emplace_back(4, 5, 3.0);
    mixed_entries.emplace_back(5, 4, -3.0);
    mixed_entries.emplace_back(7, 8, -8.0);
    mixed_entries.emplace_back(8, 7, 8.0);
    for (int i = 0; i + 1 < m; ++i) {
        mixed_entries.emplace_back(i, i + 1, -0.15);
    }
    Operator mixed(m, m);
    mixed.setFromTriplets(mixed_entries.begin(), mixed_entries.end());
    mixed.makeCompressed();

    Eigen::VectorXd mixed_expected(m);
    for (int i = 0; i < m; ++i) {
        mixed_expected[i] = 0.4 * (i + 1) - 1.3;
    }
    const Eigen::VectorXd mixed_rhs = mixed * mixed_expected;

    precond.compute(mixed, storage_index);
    Eigen::VectorXd mixed_actual;
    const solvers::GmresResult mixed_res = solvers::solve_gmres(
        mixed_rhs, mixed_actual, options,
        [&mixed](const Eigen::VectorXd& v, Eigen::VectorXd& out) { out.noalias() = mixed * v; },
        [&precond](const Eigen::VectorXd& v, Eigen::VectorXd& out) { precond.apply(v, out); }, workspace);
    const double mixed_rel = (mixed * mixed_actual - mixed_rhs).norm() / mixed_rhs.norm();
    check::require(mixed_res.ok && mixed_res.converged && mixed_rel <= 1e-12,
                   "variable-block BlockJacobi + GMRES must converge on boundary layout");
    check::near((mixed_actual - mixed_expected).norm(), 0.0, 1e-10,
                "variable-block BlockJacobi + GMRES solution must match exact vector");
}

int main() {
    return check::run([] {
        check::scenario("Identity matrix: known solution and zero RHS",
                        [] { solve_known_system(KnownSystem::Identity); });
        check::scenario("Diagonal matrix: known solution and zero RHS",
                        [] { solve_known_system(KnownSystem::Diagonal); });
        check::scenario("Nonsymmetric matrix: independent residual and zero RHS",
                        [] { solve_known_system(KnownSystem::Nonsymmetric); });
        check::scenario("An exact initial guess requires no iterations",
                        [] { solve_known_system(KnownSystem::ExactInitialGuess); });
        check::scenario("An inconsistent singular system must fail", inconsistent_singular_system_reports_failure);
        check::scenario("Invalid preconditioner/tolerance and zero iteration budget must fail",
                        invalid_preconditioner_and_stopping_parameters_are_rejected);
        check::scenario("Mixed precision refines to double accuracy, falls back to double when float stalls",
                        mixed_precision_refines_to_double_accuracy);
        check::scenario("Shared GMRES and BlockJacobi solve skew Hall and mixed boundary-block systems",
                        gmres_and_block_jacobi_solve_skew_and_boundary_systems);
    });
}
