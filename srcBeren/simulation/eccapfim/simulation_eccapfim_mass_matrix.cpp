// Frozen-response mass matrix (dt/2) dJ/dE of the particles and its solve.

#include <stdexcept>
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
    for (int cell = 0; cell < cells; ++cell) {
        occupied_cells_(cell) = 0;
    }
    for (const Species::value_type& entry : species) {
        if (!entry.second->is_neutral()) {
            ecsim_response::mark_occupied_cells(*entry.second, occupied_cells_);
        }
    }
    mark_extra_mass_cells(occupied_cells_);
    field_system_.cover_cells(occupied_cells_);
    field_system_.zero_response();
    ecsim_response::accumulate_species<ShapeType::Linear>(species, magnetic, domain, dt_, field_system_.unknown_index,
                                                          field_system_.response_layout, field_system_.L);
    add_extra_mass_response(magnetic);
}

// The rows and columns of field_system_.L that ECCAPFIM solves for, renumbered
// as those of maxwell_row_. The map is increasing, so every row stays sorted.
Operator SimulationEccapfim::mapped_response() const {
    RECORD_TIMER;
    const Operator& L = field_system_.L;
    const int n = maxwell_row_.rows();
    const auto kept = [this](const Operator::InnerIterator& it) -> bool {
        return response_row_[it.col()] >= 0 && it.value() != 0.0;
    };
    Operator mapped(n, n);
    int* outer = mapped.outerIndexPtr();
    outer[0] = 0;
#pragma omp parallel for schedule(static)
    for (int row = 0; row < n; ++row) {
        int count = 0;
        if (response_unknown_[row] >= 0) {
            for (Operator::InnerIterator it(L, response_unknown_[row]); it; ++it) {
                count += kept(it);
            }
        }
        outer[row + 1] = count;
    }
    for (int row = 0; row < n; ++row) {
        outer[row + 1] += outer[row];
    }
    mapped.resizeNonZeros(outer[n]);
    int* inner = mapped.innerIndexPtr();
    double* value = mapped.valuePtr();
#pragma omp parallel for schedule(static)
    for (int row = 0; row < n; ++row) {
        if (response_unknown_[row] < 0) {
            continue;
        }
        int p = outer[row];
        for (Operator::InnerIterator it(L, response_unknown_[row]); it; ++it) {
            if (kept(it)) {
                inner[p] = response_row_[it.col()];
                value[p] = it.value();
                ++p;
            }
        }
    }
    mapped.makeCompressed();
    return mapped;
}

// A = maxwell_row_ + (dt/2) M_p; solved by block-Jacobi restarted GMRES.
void SimulationEccapfim::rebuild_mass_matrix(const Field3d& magnetic) {
    RECORD_TIMER;
    assemble_mass_matrix(magnetic);
    const Operator matrix = parallelSparseSum(maxwell_row_, mapped_response());
    mass_system_.factor(matrix);
    mass_matrix_ready_ = true;
    mass_matrix_step_ = current_timestep_;
}

// Both field solves use the same matrix layout and block-Jacobi GMRES.
// The mass matrix only approximates the particle response, so a truncated
// solve is useful. The vacuum Maxwell solve must reach its tolerance.
int SimulationEccapfim::solve_electric_system(const Vector& rhs, Vector& solution) {
    RECORD_TIMER;
    const bool with_mass = preconditioner_ == Preconditioner::MassMatrix;
    const double tolerance = with_mass ? mass_matrix_tolerance_ : 1e-13;
    const int max_iterations = with_mass ? mass_matrix_max_iterations_ : 2000;
    const eccapfim::GmresResult result = mass_system_.solve(rhs, solution, tolerance, 50, max_iterations);
    if (!result.ok) {
        throw std::runtime_error("ECCAPFIM: electric system GMRES breakdown");
    }
    if (with_mass) {
        mass_solve_iterations_ += result.iterations;
    } else if (!result.converged) {
        throw std::runtime_error("ECCAPFIM: Maxwell preconditioner did not converge");
    }
    return result.iterations;
}
