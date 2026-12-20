// CUDA field solver: host- and device-backed systems, SpMV, value refresh and
// the rejected inputs that the CPU solver also refuses.

#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <vector>

#include "simulation/ecsim/cuda/cuda_field_solver.h"
#include "tests/unit/test_support.h"

namespace {
template <typename T>
class DeviceArray {
   public:
    explicit DeviceArray(std::size_t count) {
        check::require(cudaMalloc(&data_, count * sizeof(T)) == cudaSuccess, "allocate test CUDA buffer");
    }

    ~DeviceArray() {
        cudaFree(data_);
    }

    DeviceArray(const DeviceArray&) = delete;
    DeviceArray& operator=(const DeviceArray&) = delete;

    void upload(const T* host, std::size_t count) {
        check::require(cudaMemcpy(data_, host, count * sizeof(T), cudaMemcpyHostToDevice) == cudaSuccess,
                       "upload test CUDA buffer");
    }

    void download(T* host, std::size_t count) const {
        check::require(cudaMemcpy(host, data_, count * sizeof(T), cudaMemcpyDeviceToHost) == cudaSuccess,
                       "download test CUDA buffer");
    }

    T* data() const {
        return data_;
    }

   private:
    T* data_ = nullptr;
};

// Symmetric 4x4 1D Laplacian: the unit right-hand side on both ends gives the
// all-ones solution, so the system is easy to check independently.
const std::array<int, 5> laplacian_offsets{0, 2, 5, 8, 10};
const std::array<int, 10> laplacian_columns{0, 1, 0, 1, 2, 1, 2, 3, 2, 3};
const std::array<double, 10> laplacian_values{2, -1, -1, 2, -1, -1, 2, -1, -1, 2};
const std::array<double, 10> doubled_laplacian_values{4, -2, -2, 4, -2, -2, 4, -2, -2, 4};
const std::array<double, 4> laplacian_rhs{1, 0, 0, 1};

void test_solve(double lower_right, double magnitude, bool mixed, double tolerance, double solution_tolerance) {
    const std::array<int, 3> offsets{0, 2, 4};
    const std::array<int, 4> columns{0, 1, 0, 1};
    const std::array<double, 4> values{2.0, 1.0, 2.0, lower_right};
    const std::array<double, 2> exact{magnitude, -2.0 * magnitude};
    const std::array<double, 2> rhs{values[0] * exact[0] + values[1] * exact[1],
                                    values[2] * exact[0] + values[3] * exact[1]};
    std::array<double, 2> result{0.7 * magnitude, -1.1 * magnitude};
    ecsim_cuda::FieldSolver solver(2, offsets.data(), columns.data(), values.data(), mixed);
    solver.solve(rhs.data(), result.data(), 300, tolerance);
    const double reported = solver.solve(rhs.data(), result.data(), 300, tolerance);
    const double residual = std::hypot(rhs[0] - (values[0] * result[0] + values[1] * result[1]),
                                       rhs[1] - (values[2] * result[0] + values[3] * result[1]));
    const double rhs_norm = std::hypot(rhs[0], rhs[1]);
    check::require(residual <= tolerance * rhs_norm + 4.0 * std::abs(magnitude) * 2.22e-16,
                   "CUDA solution has a small independently recomputed residual");
    check::require(reported <= tolerance * rhs_norm, "CUDA solver reports a small true residual");
    check::near(result[0] / magnitude, 1.0, solution_tolerance, "first solution component");
    check::near(result[1] / magnitude, -2.0, solution_tolerance, "second solution component");
}

void double_precision() {
    test_solve(2.0, 1.0, false, 1e-10, 1e-10);
    test_solve(2.0, 1e-20, false, 1e-10, 1e-10);
}

void mixed_precision() {
    test_solve(2.0, 1.0, true, 1e-10, 1e-10);
    // Nearly singular: the FP32 mirror rounds 1+1e-8 to 1.0, so the FP64 stage
    // carries the solve and the achievable relative residual is ~eps*cond.
    test_solve(1.0 + 1e-8, 1.0, true, 1e-6, 1e-6);
}

void device_backed_solver() {
    DeviceArray<int> offsets(laplacian_offsets.size());
    DeviceArray<int> columns(laplacian_columns.size());
    DeviceArray<double> values(laplacian_values.size());
    DeviceArray<double> rhs(laplacian_rhs.size());
    DeviceArray<double> solution(laplacian_rhs.size());
    DeviceArray<double> product(laplacian_rhs.size());
    offsets.upload(laplacian_offsets.data(), laplacian_offsets.size());
    columns.upload(laplacian_columns.data(), laplacian_columns.size());
    values.upload(laplacian_values.data(), laplacian_values.size());
    rhs.upload(laplacian_rhs.data(), laplacian_rhs.size());
    const std::array<double, 4> zero{0, 0, 0, 0};
    solution.upload(zero.data(), zero.size());

    const ecsim_cuda::DeviceCsr matrix{4, static_cast<int>(laplacian_values.size()), offsets.data(), columns.data(),
                                       values.data()};
    ecsim_cuda::FieldSolver solver(matrix, false);
    const double reported = solver.solve_device(rhs.data(), solution.data(), 200, 1e-12);
    check::require(std::isfinite(reported), "device-backed solver reports a finite residual");
    std::array<double, 4> actual{};
    solution.download(actual.data(), actual.size());
    for (double value : actual) {
        check::near(value, 1.0, 1e-9, "device-backed solution");
    }

    solver.multiply_device(solution.data(), product.data());
    std::array<double, 4> applied{};
    product.download(applied.data(), applied.size());
    for (int i = 0; i < 4; ++i) {
        check::near(applied[i], laplacian_rhs[i], 1e-9, "device SpMV reproduces the right-hand side");
    }

    solver.multiply_device(solution.data(), solution.data());
    solution.download(applied.data(), applied.size());
    for (int i = 0; i < 4; ++i) {
        check::near(applied[i], laplacian_rhs[i], 1e-9, "in-place device SpMV reproduces the right-hand side");
    }
}

void device_values_follow_updates() {
    DeviceArray<int> offsets(laplacian_offsets.size());
    DeviceArray<int> columns(laplacian_columns.size());
    DeviceArray<double> values(laplacian_values.size());
    DeviceArray<double> rhs(laplacian_rhs.size());
    DeviceArray<double> solution(laplacian_rhs.size());
    offsets.upload(laplacian_offsets.data(), laplacian_offsets.size());
    columns.upload(laplacian_columns.data(), laplacian_columns.size());
    values.upload(laplacian_values.data(), laplacian_values.size());
    rhs.upload(laplacian_rhs.data(), laplacian_rhs.size());
    const std::array<double, 4> zero{0, 0, 0, 0};
    solution.upload(zero.data(), zero.size());

    const ecsim_cuda::DeviceCsr matrix{4, static_cast<int>(laplacian_values.size()), offsets.data(), columns.data(),
                                       values.data()};
    ecsim_cuda::FieldSolver solver(matrix, true);
    solver.solve_device(rhs.data(), solution.data(), 200, 1e-12);
    std::array<double, 4> first{};
    solution.download(first.data(), first.size());
    for (double value : first) {
        check::near(value, 1.0, 1e-9, "mixed device-backed solution");
    }

    // Doubling the operator halves the solution. Both the aliased FP64 values
    // and the refreshed FP32 mirror must follow the new device data.
    values.upload(doubled_laplacian_values.data(), doubled_laplacian_values.size());
    solver.update_device_values();
    solution.upload(zero.data(), zero.size());
    solver.solve_device(rhs.data(), solution.data(), 200, 1e-12);
    std::array<double, 4> second{};
    solution.download(second.data(), second.size());
    for (double value : second) {
        check::near(value, 0.5, 1e-9, "refreshed device values");
    }
}

void stencil_solver_matches_independent_csr() {
    constexpr int rows = 131;
    constexpr int slots = ecsim_cuda::response_stencil_slots;
    std::vector<int> offsets{0}, columns, layout(rows);
    std::vector<double> values;
    ecsim_cuda::StencilColumnOffsets deltas{};
    for (int p = 0; p < slots; ++p) {
        deltas.delta[1][p] = p - slots / 2;
    }
    // Independent CSR of the same matrix; the device copy is slot-major.
    std::vector<int> explicit_rows;
    for (int row = 0; row < rows; ++row) {
        if (row >= slots / 2 && row < rows - slots / 2) {
            layout[row] = -2;
            for (int p = 0; p < slots; ++p) {
                const int column = row + p - slots / 2;
                columns.push_back(column);
                values.push_back(column == row ? 4.0 : 0.001 * (p % 5 - 2));
            }
        } else {
            layout[row] = static_cast<int>(explicit_rows.size());
            explicit_rows.push_back(row);
            columns.push_back(row);
            values.push_back(3.0 + 0.01 * row);
        }
        offsets.push_back(static_cast<int>(columns.size()));
    }
    const int explicit_count = static_cast<int>(explicit_rows.size());
    std::vector<int> explicit_columns(std::size_t(slots) * explicit_count, -1);
    for (int e = 0; e < explicit_count; ++e) {
        explicit_columns[e] = explicit_rows[e];
    }
    const std::function<std::vector<double>(const std::vector<double>&)> slot_major =
        [&](const std::vector<double>& csr) {
            std::vector<double> device(std::size_t(slots) * rows, 0.0);
            for (int row = 0; row < rows; ++row) {
                for (int p = offsets[row]; p < offsets[row + 1]; ++p) {
                    device[std::size_t(p - offsets[row]) * rows + row] = csr[p];
                }
            }
            return device;
        };
    DeviceArray<int> gpu_layout(layout.size()), gpu_columns(explicit_columns.size());
    DeviceArray<ecsim_cuda::StencilColumnOffsets> gpu_deltas(1);
    DeviceArray<double> gpu_values(std::size_t(slots) * rows), vector(rows), product(rows);
    gpu_layout.upload(layout.data(), layout.size());
    gpu_columns.upload(explicit_columns.data(), explicit_columns.size());
    gpu_deltas.upload(&deltas, 1);
    const ecsim_cuda::DeviceStencilPattern pattern{rows, gpu_layout.data(), explicit_count, gpu_columns.data(),
                                                   gpu_deltas.data()};
    const std::array<double, rows> zero{};
    std::array<double, rows> exact{}, rhs{}, result{};
    for (int row = 0; row < rows; ++row) {
        exact[row] = std::sin(0.3 * row) + 0.1 * std::cos(0.7 * row);
    }
    for (bool mixed : {false, true}) {
        const std::vector<double> initial = slot_major(values);
        gpu_values.upload(initial.data(), initial.size());
        ecsim_cuda::FieldSolver solver(pattern, gpu_values.data(), mixed);
        for (double scale : {1.0, 0.75}) {
            std::vector<double> scaled = values;
            for (double& value : scaled) {
                value *= scale;
            }
            const std::vector<double> device = slot_major(scaled);
            gpu_values.upload(device.data(), device.size());
            solver.update_device_values();
            for (int row = 0; row < rows; ++row) {
                rhs[row] = 0.0;
                for (int p = offsets[row]; p < offsets[row + 1]; ++p) {
                    rhs[row] += scaled[p] * exact[columns[p]];
                }
            }
            vector.upload(exact.data(), exact.size());
            solver.multiply_device(vector.data(), product.data());
            product.download(result.data(), result.size());
            for (int row = 0; row < rows; ++row) {
                check::near(result[row], rhs[row], 1e-12, "stencil SpMV matches host CSR");
            }
            vector.upload(zero.data(), zero.size());
            product.upload(rhs.data(), rhs.size());
            solver.solve_device(product.data(), vector.data(), 200, 1e-12);
            vector.download(result.data(), result.size());
            for (int row = 0; row < rows; ++row) {
                check::near(result[row], exact[row], 1e-11, "stencil solve matches known solution");
            }
        }
    }
}

void constant_matrix_with_partial_slice() {
    constexpr int rows = 73;
    std::vector<int> offsets{0}, columns;
    std::vector<double> values;
    std::array<double, rows> exact{}, rhs{}, result{};
    for (int row = 0; row < rows; ++row) {
        exact[row] = std::cos(0.13 * row);
    }
    for (int row = 0; row < rows; ++row) {
        for (int column = std::max(0, row - 1); column <= std::min(rows - 1, row + 1); ++column) {
            const double value = column == row ? 4.0 : -1.0;
            columns.push_back(column);
            values.push_back(value);
            rhs[row] += value * exact[column];
        }
        offsets.push_back(static_cast<int>(columns.size()));
    }
    DeviceArray<double> input(rows), output(rows);
    for (bool mixed : {false, true}) {
        ecsim_cuda::FieldSolver solver(rows, offsets.data(), columns.data(), values.data(), mixed);
        input.upload(exact.data(), exact.size());
        solver.multiply_device(input.data(), output.data());
        output.download(result.data(), result.size());
        for (int row = 0; row < rows; ++row) {
            check::near(result[row], rhs[row], 1e-12, "padded matrix matches the host product");
        }
        result.fill(0.0);
        input.upload(rhs.data(), rhs.size());
        output.upload(result.data(), result.size());
        solver.solve_device(input.data(), output.data(), 200, 1e-12);
        output.download(result.data(), result.size());
        for (int row = 0; row < rows; ++row) {
            check::near(result[row], exact[row], 1e-11, "padded matrix solve matches the known solution");
        }
    }
}

void rejected_inputs() {
    const std::array<int, 3> offsets{0, 2, 4};
    const std::array<int, 4> columns{0, 1, 0, 1};
    const std::array<double, 4> values{3.0, 1.0, 1.0, 2.0};
    const std::array<double, 2> exact{1.0, -2.0};
    const std::array<double, 2> rhs{values[0] * exact[0] + values[1] * exact[1],
                                    values[2] * exact[0] + values[3] * exact[1]};
    std::array<double, 2> result{5.0, 5.0};
    ecsim_cuda::FieldSolver solver(2, offsets.data(), columns.data(), values.data(), false);

    const std::array<double, 2> zero{0.0, 0.0};
    check::near(solver.solve(zero.data(), result.data(), 300, 1e-10), 0.0, 0.0, "zero right-hand side");
    check::near(result[0], 0.0, 0.0, "zero right-hand side clears the first component");
    check::near(result[1], 0.0, 0.0, "zero right-hand side clears the second component");

    bool rejected = false;
    try {
        solver.solve(rhs.data(), result.data(), 300, 0.0);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    check::require(rejected, "a non-positive solver tolerance is rejected");

    rejected = false;
    const std::array<double, 2> infinite{std::numeric_limits<double>::infinity(), 0.0};
    try {
        solver.solve(infinite.data(), result.data(), 300, 1e-10);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    check::require(rejected, "a nonfinite right-hand side is rejected");

    rejected = false;
    result = {0.0, 0.0};
    try {
        solver.solve(rhs.data(), result.data(), 1, 1e-14);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    check::require(rejected, "an exhausted iteration budget fails instead of returning a wrong field");

    DeviceArray<double> device_rhs(rhs.size()), device_x(zero.size());
    device_rhs.upload(rhs.data(), rhs.size());
    device_x.upload(zero.data(), zero.size());
    rejected = false;
    try {
        solver.solve_device(device_rhs.data(), device_x.data(), 1, 1e-14);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    check::require(rejected, "the device solve respects a one-iteration budget");
    device_x.download(result.data(), result.size());
    for (double value : result) {
        check::near(value, 0.0, 0.0, "failed device solve leaves its input guess intact");
    }
    solver.solve_device(device_rhs.data(), device_x.data(), 10, 1e-14);
    device_x.download(result.data(), result.size());
    for (int row = 0; row < 2; ++row) {
        check::near(result[row], exact[row], 1e-12, "device workspace is reusable after budget exhaustion");
    }
}
}   // namespace

int main() {
    return check::run([] {
        check::scenario("Single-precision fallback refine", mixed_precision);
        check::scenario("Double-precision solve", double_precision);
        check::scenario("Device-backed solve and SpMV", device_backed_solver);
        check::scenario("Device values follow updates", device_values_follow_updates);
        check::scenario("Stencil SpMV and solver agree with independent CSR", stencil_solver_matches_independent_csr);
        check::scenario("Constant matrix with a partial SELL slice", constant_matrix_with_partial_slice);
        check::scenario("Rejected solver inputs", rejected_inputs);
    });
}
