// Frozen-response mass matrix (dt/2) dJ/dE of the particles and its solve.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

#include "algorithms_eccapfim.h"
#include "coupling/shape.h"
#include "runtime/profiler.h"
#include "simulation_eccapfim.h"

// Adds W T W^T of one particle. Rows lie on nodes cell-1 .. cell+2 of the
// particle cell, so particles of cells four apart never share a row.
void SimulationEccapfim::deposit_particle_mass(const Vector3R& position, const Eigen::Matrix3d& response) {
    // E_c at (i + 1/2, j, k) for c = x, and cyclic: linear weights along c on
    // half-integer nodes and quadratic weights across c on integer nodes. The
    // weight of E_c is the product w[c][0][i] w[c][1][j] w[c][2][k] on the
    // nodes first[c] + (i, j, k).
    const Vector3R r = domain.to_cell_coordinates(position);
    int first[3][3];
    int width[3][3];
    double w[3][3][3] = {};

    for (int c = 0; c < 3; ++c)
        for (int a = 0; a < 3; ++a) {
            if (a == c) {
                first[c][a] = static_cast<int>(std::floor(r[a] - 0.5));
                width[c][a] = 2;
                for (int n = 0; n < 2; ++n) w[c][a][n] = Shape(r[a] - (first[c][a] + n + 0.5));
            } else {
                first[c][a] = static_cast<int>(std::floor(r[a] + 0.5)) - 1;
                width[c][a] = 3;
                for (int n = 0; n < 3; ++n) w[c][a][n] = Shape2(r[a] - (first[c][a] + n));
            }
        }

    for (int c1 = 0; c1 < 3; ++c1)
        for (int i = 0; i < width[c1][0]; ++i)
            for (int j = 0; j < width[c1][1]; ++j)
                for (int k = 0; k < width[c1][2]; ++k) {
                    const double row_weight = w[c1][0][i] * w[c1][1][j] * w[c1][2][k];
                    if (row_weight == 0.0)
                        continue;
                    const int node[3] = {first[c1][0] + i, first[c1][1] + j, first[c1][2] + k};
                    const int row =
                        reduced_dof(node[0] + GHOST_CELLS, node[1] + GHOST_CELLS, node[2] + GHOST_CELLS, c1);
                    // Constrained rows keep the identity of the Maxwell operator.
                    if (row < 0 || electric_free_[row] == 0)
                        continue;
                    for (int c2 = 0; c2 < 3; ++c2) {
                        const double t = response(c1, c2) * row_weight;
                        if (t == 0.0)
                            continue;
                        const int oz = first[c2][2] - node[2];
                        for (int i2 = 0; i2 < width[c2][0]; ++i2)
                            for (int j2 = 0; j2 < width[c2][1]; ++j2) {
                                double* run = stencil_operator_.slot_run(row, c1, c2, first[c2][0] + i2 - node[0],
                                                                         first[c2][1] + j2 - node[1], oz);
                                const double txy = t * w[c2][0][i2] * w[c2][1][j2];
                                for (int k2 = 0; k2 < width[c2][2]; ++k2) run[k2] += txy * w[c2][2][k2];
                            }
                    }
                }
}

void SimulationEccapfim::assemble_mass_matrix(const Field3d& magnetic) {
    RECORD_TIMER;
    // Crank-Nicolson response: v_h = R(beta) (v^n + alpha E), alpha = dt q / 2m,
    // beta = alpha B, so (dt/2) dJ/dE = (dt/2)^2 q^2 w / m R(beta).
    for (const std::pair<const std::string, ParticleIteration>& entry : kinetic_states_) {
        const ParticleIteration& state = entry.second;
        const ParticlesArray& sp = *state.species;
        if (sp.is_neutral())
            continue;

        const double q = sp.charge();
        const double m = sp.mass();
        const double mpw = sp.mpw();
        MassSource source;
        source.cells = state.trial.capacity();
        source.points = [&](int cell) { return static_cast<int>(state.trial(cell).size()) * mass_matrix_samples_; };
        // The orbit kernels average E along x^n -> x^{n+1}: the response is
        // spread over the chord, sampled at mass_matrix_samples points (1: the
        // midpoint). Orbits split by wall events are rare and use it too.
        source.point = [&](int cell, int index) {
            const int p = index / mass_matrix_samples_;
            const Vector3R point =
                mass_matrix_point(sp(cell)[p].coord, state.trial(cell)[p].coord, index % mass_matrix_samples_);
            return algorithmsECCAPFIM::wrap_position(point, domain, &bc_handler);
        };
        source.response = [&](int, int, const Vector3R& position) {
            const Vector3R B = algorithmsECCAPFIM::gather_magnetic_point(magnetic, position, domain, &bc_handler);
            const Vector3R beta = B * (0.5 * dt_ * q / m);
            const double denom = 1.0 + beta.squaredNorm();
            const double a = 0.25 * dt_ * dt_ * q * q * mpw / m / denom / mass_matrix_samples_;
            Eigen::Matrix3d T;
            T << a * (1 + beta.x() * beta.x()), a * (beta.z() + beta.x() * beta.y()),
                a * (-beta.y() + beta.x() * beta.z()), a * (-beta.z() + beta.y() * beta.x()),
                a * (1 + beta.y() * beta.y()), a * (beta.x() + beta.y() * beta.z()),
                a * (beta.y() + beta.z() * beta.x()), a * (-beta.x() + beta.z() * beta.y()),
                a * (1 + beta.z() * beta.z());
            return T;
        };
        deposit_mass_source(source);
    }
}

Vector3R SimulationEccapfim::mass_matrix_point(const Vector3R& start, const Vector3R& end, int sample) const {
    if (mass_matrix_at_end_)
        return end;
    // The trial end point may be wrapped through a periodic face: undo that shift.
    Vector3R displacement = end - start;
    for (int d = 0; d < 3; ++d)
        if (bc_handler.is_periodic(d)) {
            const double length = domain.num_cells(d) * domain.cell_size(d);
            displacement[d] -= length * std::round(displacement[d] / length);
        }
    return start + ((sample + 0.5) / mass_matrix_samples_) * displacement;
}

int SimulationEccapfim::mass_cell(const Vector3R& position) const {
    const Vector3I n = domain.num_cells();
    const Vector3R r = domain.to_cell_coordinates(position);
    int c[3];
    for (int a = 0; a < 3; ++a) c[a] = std::clamp(static_cast<int>(std::floor(r[a])), 0, n[a] - 1);
    return (c[0] * n.y() + c[1]) * n.z() + c[2];
}

// Along an axis of n cells: colors 0..3 repeat over the first 4 (n / 4) cells,
// each of the remaining n % 4 cells has its own color, so two cells of one
// color are at least four apart also across a periodic face.
std::vector<std::vector<int>> SimulationEccapfim::mass_color_groups() const {
    const Vector3I n = domain.num_cells();
    int colors[3];
    std::vector<int> color[3];
    for (int a = 0; a < 3; ++a) {
        const int full = n[a] >= 4 ? 4 * (n[a] / 4) : 0;
        const int first_remainder = full > 0 ? 4 : 0;
        colors[a] = first_remainder + (n[a] - full);
        color[a].resize(n[a]);
        for (int i = 0; i < n[a]; ++i) color[a][i] = i < full ? i % 4 : first_remainder + (i - full);
    }

    std::vector<std::vector<int>> groups(colors[0] * colors[1] * colors[2]);
    for (int i = 0; i < n.x(); ++i)
        for (int j = 0; j < n.y(); ++j)
            for (int k = 0; k < n.z(); ++k)
                groups[(color[0][i] * colors[1] + color[1][j]) * colors[2] + color[2][k]].push_back(
                    (i * n.y() + j) * n.z() + k);
    return groups;
}

void SimulationEccapfim::deposit_mass_source(const MassSource& source) {
    RECORD_TIMER;
    const Vector3I n = domain.num_cells();
    const int cells = n.x() * n.y() * n.z();

    // Points per grid cell, then their (marker cell, index) grouped by grid cell.
    std::vector<int64_t> begin(cells + 1, 0);
#pragma omp parallel for schedule(dynamic, 16)
    for (int cell = 0; cell < source.cells; ++cell)
        for (int index = 0; index < source.points(cell); ++index) {
            const int target = mass_cell(source.point(cell, index));
#pragma omp atomic update
            ++begin[target + 1];
        }
    std::partial_sum(begin.begin(), begin.end(), begin.begin());

    std::vector<int64_t> next(begin.begin(), begin.end() - 1);
    std::vector<std::pair<int, int>> entries(begin.back());
#pragma omp parallel for schedule(dynamic, 16)
    for (int cell = 0; cell < source.cells; ++cell)
        for (int index = 0; index < source.points(cell); ++index) {
            const int target = mass_cell(source.point(cell, index));
            int64_t slot;
#pragma omp atomic capture
            slot = next[target]++;
            entries[slot] = {cell, index};
        }

    // Each grid cell is one task; its points are sorted for a reproducible sum.
    for (const std::vector<int>& group : mass_color_groups()) {
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t g = 0; g < group.size(); ++g) {
            const int target = group[g];
            const std::vector<std::pair<int, int>>::iterator first = entries.begin() + begin[target];
            const std::vector<std::pair<int, int>>::iterator last = entries.begin() + begin[target + 1];
            std::sort(first, last);
            for (std::vector<std::pair<int, int>>::iterator e = first; e != last; ++e) {
                const Vector3R position = source.point(e->first, e->second);
                deposit_particle_mass(position, source.response(e->first, e->second, position));
            }
        }
    }
}

// A = maxwell_ + (dt/2) M_p in the fixed particle pattern; GMRES with node
// block-Jacobi by default (xpic: PETSc GMRES, rtol 1e-6), or sparse LU.
void SimulationEccapfim::rebuild_mass_matrix(const Field3d& magnetic) {
    RECORD_TIMER;
    {
        RECORD_TIMER_NAMED("mass matrix assembly");
        stencil_operator_.reset();
        assemble_mass_matrix(magnetic);
        stencil_operator_.clear_disabled();
    }

    timer::TreeTimer factorization_timer("mass matrix factorization");
    if (mass_matrix_lu_) {
        mass_preconditioner_ = stencil_operator_.to_sparse();
        mass_solver_.analyzePattern(mass_preconditioner_);
        mass_solver_.factorize(mass_preconditioner_);
        if (mass_solver_.info() != Eigen::Success)
            throw std::runtime_error("ECCAPFIM: mass-matrix factorization failed: " + mass_solver_.lastErrorMessage());
    } else {
        stencil_operator_.factor(mass_preconditioner_kind_);
    }

    mass_matrix_ready_ = true;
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
        const bool converged = stencil_operator_.solve_gmres(rhs, solution, mass_matrix_tolerance_, 50,
                                                             mass_matrix_max_iterations_, iterations);
        if (!converged && iterations < mass_matrix_max_iterations_)
            throw std::runtime_error("ECCAPFIM: mass-matrix GMRES did not converge");
        mass_solve_iterations_ += iterations;
    }

    if (!solution.allFinite())
        throw std::runtime_error("ECCAPFIM: nonfinite mass-matrix solution");
    return solution;
}

Eigen::SparseMatrix<double> SimulationEccapfim::mass_only_matrix() const {
    return stencil_operator_.to_sparse() - maxwell_;
}
