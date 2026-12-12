// Frozen-response mass matrix (dt/2) dJ/dE of the particles and its solve.

#include <stdexcept>
#include <utility>
#include <vector>

#include "runtime/profiler.h"
#include "simulation/ecsim/response/response.h"
#include "simulation_eccapfim.h"
#include "utils/blas.h"
#include "utils/sparse.h"

// Crank-Nicolson response of the point push at x^n with the Linear Yee
// weights: (dt/2) dJ/dE = (dt/2)^2 q^2 w / m R(beta), beta = dt q B / 2m.
void SimulationEccapfim::assemble_mass_matrix(const Field3d& magnetic) {
    RECORD_TIMER;
    const int cells = occupied_cells_.capacity();
#pragma omp parallel for schedule(static)
    for (int cell = 0; cell < cells; ++cell) occupied_cells_(cell) = 0;
    for (const Species::value_type& entry : species)
        if (!entry.second->is_neutral())
            ecsim_response::mark_occupied_cells(*entry.second, occupied_cells_);
    field_system_.cover_cells(occupied_cells_);
    field_system_.zero_response();
    ecsim_response::accumulate_species<ShapeType::Linear>(species, magnetic, domain, dt_, field_system_.unknown_index,
                                                          field_system_.response_layout, field_system_.L);
}

// The rows and columns of field_system_.L that ECCAPFIM solves for, renumbered
// as those of maxwell_. The map is increasing, so every row stays sorted.
Operator SimulationEccapfim::mapped_response() const {
    RECORD_TIMER;
    const Operator& L = field_system_.L;
    const int n = maxwell_row_.rows();
    std::vector<int> unknown_of(n, -1);
#pragma omp parallel for schedule(static)
    for (int u = 0; u < field_system_.unknowns(); ++u)
        if (response_row_[u] >= 0)
            unknown_of[response_row_[u]] = u;

    const auto kept = [&](const Operator::InnerIterator& it) {
        return response_row_[it.col()] >= 0 && it.value() != 0.0;
    };
    Operator mapped(n, n);
    int* outer = mapped.outerIndexPtr();
    outer[0] = 0;
#pragma omp parallel for schedule(static)
    for (int row = 0; row < n; ++row) {
        int count = 0;
        if (unknown_of[row] >= 0)
            for (Operator::InnerIterator it(L, unknown_of[row]); it; ++it) count += kept(it);
        outer[row + 1] = count;
    }
    for (int row = 0; row < n; ++row) outer[row + 1] += outer[row];
    mapped.resizeNonZeros(outer[n]);
    int* inner = mapped.innerIndexPtr();
    double* value = mapped.valuePtr();
#pragma omp parallel for schedule(static)
    for (int row = 0; row < n; ++row) {
        if (unknown_of[row] < 0)
            continue;
        int p = outer[row];
        for (Operator::InnerIterator it(L, unknown_of[row]); it; ++it)
            if (kept(it)) {
                inner[p] = response_row_[it.col()];
                value[p] = it.value();
                ++p;
            }
    }
    mapped.makeCompressed();
    return mapped;
}

// A = maxwell_ + (dt/2) M_p; GMRES with node block-Jacobi by default (xpic:
// PETSc GMRES, rtol 1e-6), or sparse LU.
void SimulationEccapfim::rebuild_mass_matrix(const Field3d& magnetic) {
    RECORD_TIMER;
    assemble_mass_matrix(magnetic);

    Operator matrix = parallelSparseSum(maxwell_row_, mapped_response());
    if (mass_matrix_lu_) {
        timer::commonTimer timerLu("mass matrix sparse LU");
        mass_preconditioner_ = matrix;
        mass_solver_.analyzePattern(mass_preconditioner_);
        mass_solver_.factorize(mass_preconditioner_);
        if (mass_solver_.info() != Eigen::Success)
            throw std::runtime_error("ECCAPFIM: mass-matrix factorization failed: " + mass_solver_.lastErrorMessage());
        timerLu.finish();
    } else {
        mass_system_.factor(std::move(matrix));
    }

    mass_matrix_ready_ = true;
    mass_matrix_step_ = current_timestep_;
}

// Built once per step at the first use; the solvers clear the flag at every
// outer iteration when `mass_matrix_every_iteration` is set.
void SimulationEccapfim::ensure_mass_matrix(const Field3d& magnetic) {
    if (!mass_matrix_ready_)
        rebuild_mass_matrix(magnetic);
}

SimulationEccapfim::Vector SimulationEccapfim::solve_mass_system(const Vector& rhs) {
    RECORD_TIMER;
    Vector solution;
    if (mass_matrix_lu_) {
        solution = mass_solver_.solve(rhs);
        if (mass_solver_.info() != Eigen::Success)
            throw std::runtime_error("ECCAPFIM: mass-matrix solve failed");
    } else {
        int iterations = 0;
        // A solve stopped by mass_matrix_max_iterations is a valid, coarser
        // preconditioner application; only a breakdown is an error.
        const bool converged = mass_system_.solve_gmres(rhs, solution, mass_matrix_tolerance_, 50,
                                                        mass_matrix_max_iterations_, iterations);
        if (!converged && iterations < mass_matrix_max_iterations_)
            throw std::runtime_error("ECCAPFIM: mass-matrix GMRES did not converge");
        mass_solve_iterations_ += iterations;
    }

    if (!blas::allFinite(solution))
        throw std::runtime_error("ECCAPFIM: nonfinite mass-matrix solution");
    return solution;
}

Eigen::SparseMatrix<double> SimulationEccapfim::mass_only_matrix() const {
    if (mass_matrix_lu_) {
        const Eigen::SparseMatrix<double> maxwell_col = maxwell_row_;
        return mass_preconditioner_ - maxwell_col;
    }
    return mass_system_.matrix() - maxwell_row_;
}
