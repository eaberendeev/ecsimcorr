#pragma once

#include <memory>

namespace ecsim_cuda {
struct DeviceCsr {
    int rows;
    int nonzeros;
    const int* offsets;
    const int* columns;
    const double* values;
};

// Owns an immutable square zero-based CSR matrix and its device workspace.
class FieldSolver {
   public:
    FieldSolver(int rows, const int* offsets, const int* columns, const double* values, bool mixed_precision);
    // The caller keeps these device buffers alive for the lifetime of the solver.
    FieldSolver(const DeviceCsr& matrix, bool mixed_precision);
    ~FieldSolver();
    FieldSolver(const FieldSolver&) = delete;
    FieldSolver& operator=(const FieldSolver&) = delete;

    // Uses the supplied initial guess and returns the norm of the true FP64 residual.
    double solve(const double* rhs, double* solution, unsigned max_iterations, double tolerance);
    double solve_device(const double* rhs, double* solution, unsigned max_iterations, double tolerance);
    void multiply_device(const double* input, double* output);
    void update_device_values();

   private:
    struct Storage;
    std::unique_ptr<Storage> storage_;
    double solve_impl(const double* rhs, double* solution, unsigned max_iterations, double tolerance, bool device);
};
}   // namespace ecsim_cuda
