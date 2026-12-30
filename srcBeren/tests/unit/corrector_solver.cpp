// Check the fixed endpoint system (I-M) E = b on owner unknowns.
// Form b independently with Eigen, including prescribed rows and periodic seams.
#include "fields/corrector_solver.h"

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "fields/maxwell_operators.h"
#include "fields/solverSLE.h"
#include "simulation/boundary_conditions.h"
#include "simulation/ecsim/field_system.h"
#include "test_support.h"
#include "utils/sparse.h"

namespace {

Field3d deterministic_field(int n, int pattern) {
    Field3d field(n);
    for (int i = 0; i < n; ++i) {
        if (pattern == 0) {
            field[i] = std::sin(0.37 * i) + 0.2 * std::cos(0.11 * i);
        } else if (pattern == 1) {
            field[i] = 0.15 * std::cos(0.23 * i) - 0.05 * std::sin(0.07 * i);
        } else {
            field[i] = std::sin(0.17 * i) + 0.3 * std::cos(0.31 * i);
        }
    }
    return field;
}

void check_endpoint(const Operator& matrix, const std::string& message) {
    const int n = matrix.rows();
    const int previous_threads = omp_get_max_threads();
    CorrectorSolver solver;
    solver.prepare(matrix);
    for (int threads : {1, 2, 4}) {
        omp_set_num_threads(threads);
        const Field3d exact = deterministic_field(n, threads - 1);
        const Field3d rhs = matrix * exact;
        Field3d solution = deterministic_field(n, 2);
        if (threads == 4) {
            solution.setZero();
        }
        const double residual = solver.solve(rhs, solution);
        const Field3d recomputed = matrix * solution - rhs;
        check::require(recomputed.norm() <= SLE_SOLVER_TOLERANCE * rhs.norm(), message);
        check::near(residual, recomputed.norm(), 1.e-12 * rhs.norm(), message + ": true CSR residual");
        check::require((solution - exact).norm() <= 1.e-9 * exact.norm(), message + ": known solution");
    }
    Field3d solution = deterministic_field(n, 1);
    check::near(solver.solve(Field3d::Zero(n), solution), 0.0, 0.0, "zero RHS residual");
    check::near(solution.norm(), 0.0, 0.0, "zero RHS clears the previous solution");
    omp_set_num_threads(previous_threads);
}

// Use the original public solver on exactly the same nonsymmetric matrix
// and initial guess as the prepared solve. Check each true residual with Eigen.
void check_ordinary_bicgstab(const Operator& matrix) {
    const int n = matrix.rows();
    const Field3d exact = deterministic_field(n, 0);
    const Field3d rhs = matrix * exact;
    const Field3d guess = deterministic_field(n, 2);
    Field3d diagonal(n);
    diagonal.data() = matrix.diagonal();
    BicgstabSolver<Field3d> ordinary(matrix);
    BicgstabSolver<Field3d> jacobi(matrix, diagonal);
    for (BicgstabSolver<Field3d>* solver : {&ordinary, &jacobi}) {
        solver->setTolerance(SLE_SOLVER_TOLERANCE);
        solver->setMaxIterations(SLE_SOLVER_MAX_ITERATIONS);
        const Field3d solution = solver->solveWithGuess(rhs, guess);
        const double residual = (matrix * solution.data() - rhs.data()).norm() / rhs.norm();
        check::require(solver->info() && solver->iterations() <= SLE_SOLVER_MAX_ITERATIONS,
                       "ordinary BiCGSTAB converges within its budget");
        check::require(residual <= SLE_SOLVER_TOLERANCE, "ordinary BiCGSTAB reaches the double tolerance");
        check::near(solver->error(), residual, 1.e-12, "ordinary BiCGSTAB reports the true relative residual");
    }
}

void test_periodic() {
    Domain domain;
    domain.init(Vector3I(8, 8, 16), Vector3R(1.0, 1.0, 1.0));
    std::vector<std::unique_ptr<FieldBoundaryCondition>> conditions;
    const std::array<bool, 3> periodic{true, true, true};
    FieldBoundaryConditions boundaries(std::move(conditions), periodic);
    EcsimFieldSystem system;
    system.init(assemble_maxwell_stencils(domain, boundaries), domain, 0.2, boundaries);
    const Operator skew = system.IM - Operator(system.IM.transpose());
    check::require(skew.norm() == 0.0, "periodic I-M is symmetric");
    check_endpoint(system.IM, "periodic I-M");
}

void test_open_er0() {
    Domain domain;
    domain.init(Vector3I(9, 9, 20), Vector3R(1.0, 1.0, 1.0));
    std::vector<std::unique_ptr<FieldBoundaryCondition>> conditions;
    conditions.push_back(std::make_unique<OpenBoundaryCondition>(Face::XMIN));
    conditions.push_back(std::make_unique<OpenBoundaryCondition>(Face::XMAX));
    conditions.push_back(std::make_unique<OpenBoundaryCondition>(Face::YMIN));
    conditions.push_back(std::make_unique<OpenBoundaryCondition>(Face::YMAX));
    conditions.push_back(std::make_unique<OpenBoundaryCondition>(Face::ZMAX));
    conditions.push_back(std::make_unique<Er0Condition>(Face::ZMIN, Er0Profile::Step, 1.0, 1.0, 1.0, 0.1, "solv"));
    const std::array<bool, 3> periodic{false, false, false};
    FieldBoundaryConditions boundaries(std::move(conditions), periodic);
    EcsimFieldSystem system;
    system.init(assemble_maxwell_stencils(domain, boundaries), domain, 0.2, boundaries);
    const Operator skew = system.IM - Operator(system.IM.transpose());
    check::require(skew.norm() > 0.0, "row-only pinning breaks symmetry");
    check_endpoint(system.IM, "open/er0 I-M");
    check_ordinary_bicgstab(system.IM);
}

void test_cylinder() {
    Domain domain;
    domain.init(Vector3I(12, 12, 20), Vector3R(0.5, 0.5, 0.5));
    domain.set_cylinder(Vector3R(3.0, 3.0, 0.0), 2.5);
    std::vector<std::unique_ptr<FieldBoundaryCondition>> conditions;
    const std::array<bool, 3> periodic{false, false, false};
    FieldBoundaryConditions boundaries(std::move(conditions), periodic);
    EcsimFieldSystem system;
    system.init(assemble_maxwell_stencils(domain, boundaries), domain, 0.2, boundaries);
    check_endpoint(system.IM, "cylinder I-M");
}

void test_small_grid() {
    for (int nz : {8, 4}) {
        Domain domain;
        domain.init(Vector3I(8, 8, nz), Vector3R(1.0, 1.0, 1.0));
        std::vector<std::unique_ptr<FieldBoundaryCondition>> conditions;
        const std::array<bool, 3> periodic{true, true, true};
        FieldBoundaryConditions boundaries(std::move(conditions), periodic);
        EcsimFieldSystem system;
        system.init(assemble_maxwell_stencils(domain, boundaries), domain, 0.2, boundaries);
        check_endpoint(system.IM, "short periodic I-M");
    }
}

}   // namespace

int main() {
    return check::run([] {
        check::scenario("Periodic I-M with changing thread counts and right-hand sides", test_periodic);
        check::scenario("Open/er0 nonsymmetric I-M", test_open_er0);
        check::scenario("Cylinder cut cells", test_cylinder);
        check::scenario("Short periodic axes", test_small_grid);
    });
}
