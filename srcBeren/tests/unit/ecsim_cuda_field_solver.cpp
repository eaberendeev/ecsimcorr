#include <array>
#include <cmath>

#include "simulation/ecsim/cuda_field_solver.h"
#include "test_support.h"

namespace {
void test_solve(double lower_right, double magnitude, bool mixed) {
    const std::array<int, 3> offsets{0, 2, 4};
    const std::array<int, 4> columns{0, 1, 0, 1};
    const std::array<double, 4> values{2.0, 1.0, 2.0, lower_right};
    const std::array<double, 2> exact{magnitude, -2.0 * magnitude};
    const std::array<double, 2> rhs{values[0] * exact[0] + values[1] * exact[1],
                                    values[2] * exact[0] + values[3] * exact[1]};
    std::array<double, 2> result{0.7 * magnitude, -1.1 * magnitude};
    constexpr double tolerance = 1e-10;
    ecsim_cuda::FieldSolver solver(2, offsets.data(), columns.data(), values.data(), mixed);
    solver.solve(rhs.data(), result.data(), 300, tolerance);
    const double reported = solver.solve(rhs.data(), result.data(), 300, tolerance);
    const double residual = std::hypot(rhs[0] - (values[0] * result[0] + values[1] * result[1]),
                                       rhs[1] - (values[2] * result[0] + values[3] * result[1]));
    const double rhs_norm = std::hypot(rhs[0], rhs[1]);
    check::require(residual <= tolerance * rhs_norm + 4.0 * std::abs(magnitude) * 2.22e-16,
                   "CUDA solution has a small independently recomputed residual");
    check::require(reported <= tolerance * rhs_norm, "CUDA solver reports a small true residual");
    const double solution_tolerance = lower_right < 1.1 ? 1e-6 : 1e-10;
    check::near(result[0] / magnitude, 1.0, solution_tolerance, "first solution component");
    check::near(result[1] / magnitude, -2.0, solution_tolerance, "second solution component");
}

void double_precision() {
    test_solve(2.0, 1.0, false);
    test_solve(2.0, 1e-20, false);
}

void mixed_precision() {
    test_solve(2.0, 1.0, true);
    test_solve(1.0 + 1e-8, 1.0, true);
}
}   // namespace

int main() {
    return check::run(mixed_precision) || check::run(double_precision);
}
