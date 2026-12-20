#pragma once

#include <cstddef>
#include <memory>

namespace ecsim_cuda {
struct CompactYeeOperator;

struct DeviceCsr {
    int rows;
    int nonzeros;
    const int* offsets;
    const int* columns;
    const double* values;
};

inline constexpr int response_stencil_slots = 123;

struct StencilColumnOffsets {
    int delta[3][response_stencil_slots];
};

// Slot-major matrix: slot s of row r holds values[s * rows + r]. A row of component c
// couples to r + delta[c][s] (row_layout[r] = -(c + 1)); any other row e has its own columns
// explicit_columns[s * explicit_rows + e], -1 for a missing slot.
struct DeviceStencilPattern {
    int rows;
    const int* row_layout;
    int explicit_rows;
    const int* explicit_columns;
    const StencilColumnOffsets* columns_by_component;
    // Open-boundary rows with a fully masked response have index -1.
    const int* response_row_index = nullptr;
    int response_rows = 0;
    // Optional padded storage expansion: compact x is scattered into a padded 3D grid
    // (zeros outside unknowns, periodic images filled) so implicit rows index
    // x_padded[row_to_padded[row] + delta[c][s]] without explicit column arrays.
    int padded_count = 0;
    const int* padded_to_unknown = nullptr;
    const int* row_to_padded = nullptr;
};

// Owns the device solver workspace and any uploaded matrix data.
class FieldSolver {
   public:
    FieldSolver(int rows, const int* offsets, const int* columns, const double* values, bool mixed_precision);
    // The caller keeps these device buffers alive for the lifetime of the solver.
    FieldSolver(const DeviceCsr& matrix, bool mixed_precision);
    FieldSolver(const DeviceStencilPattern& pattern, const double* values, bool mixed_precision);
    FieldSolver(const DeviceStencilPattern& pattern, const float* values, bool mixed_precision,
                const CompactYeeOperator* fixed_operator = nullptr);
    FieldSolver(int rows, const CompactYeeOperator& fixed, bool mixed_precision);
    ~FieldSolver();
    FieldSolver(const FieldSolver&) = delete;
    FieldSolver& operator=(const FieldSolver&) = delete;

    // Uses the supplied initial guess and returns the norm of the true FP64 residual.
    double solve(const double* rhs, double* solution, unsigned max_iterations, double tolerance);
    double solve_device(const double* rhs, double* solution, unsigned max_iterations, double tolerance,
                        std::size_t* iterations = nullptr, bool zero_guess = false);
    void multiply_device(const double* input, double* output);
    void update_device_values();

   private:
    struct Storage;
    std::unique_ptr<Storage> storage_;
    double solve_impl(const double* rhs, double* solution, unsigned max_iterations, double tolerance, bool device,
                      std::size_t* iterations = nullptr, bool zero_guess = false);
};
}   // namespace ecsim_cuda
