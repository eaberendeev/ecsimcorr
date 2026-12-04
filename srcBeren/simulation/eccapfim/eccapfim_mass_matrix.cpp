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
#include "eccapfim_mass_deposit.h"
#include "runtime/profiler.h"
#include "simulation_eccapfim.h"

namespace {
// Point weights of the Yee electric field in grid units r. Along axis a the
// component E_a lives on the half-integer nodes, with linear S1 on two of
// them; the other components live on the integer nodes, with quadratic S2 on
// three. The weight of E_c at the node first<c>(a) + n_a is the product over
// the axes of weight<c>(a, n_a).
struct ElectricWeights {
    int along_first[3];
    int across_first[3];
    double along[3][2];
    double across[3][3];

    explicit ElectricWeights(const Vector3R& r) {
        for (int a = 0; a < 3; ++a) {
            along_first[a] = static_cast<int>(std::floor(r[a] - 0.5));
            for (int n = 0; n < 2; ++n) along[a][n] = Shape(r[a] - (along_first[a] + n + 0.5));
            across_first[a] = static_cast<int>(std::floor(r[a] + 0.5)) - 1;
            for (int n = 0; n < 3; ++n) across[a][n] = Shape2(r[a] - (across_first[a] + n));
        }
    }

    template <int C>
    static constexpr int width(int a) {
        return a == C ? 2 : 3;
    }

    template <int C>
    int first(int a) const {
        return a == C ? along_first[a] : across_first[a];
    }

    template <int C>
    double weight(int a, int n) const {
        return a == C ? along[a][n] : across[a][n];
    }
};

// Adds t W_C2 to the row `row` of E_C1 at `node`, as contiguous runs along z.
template <int C1, int C2>
void add_row_block(YeeStencilMatrix& matrix, int row, const int node[3], const ElectricWeights& w, double t) {
    for (int i = 0; i < ElectricWeights::width<C2>(0); ++i)
        for (int j = 0; j < ElectricWeights::width<C2>(1); ++j) {
            double* run = matrix.slot_run(row, C1, C2, w.first<C2>(0) + i - node[0], w.first<C2>(1) + j - node[1],
                                          w.first<C2>(2) - node[2], ElectricWeights::width<C2>(2));
            const double txy = t * w.weight<C2>(0, i) * w.weight<C2>(1, j);
            for (int k = 0; k < ElectricWeights::width<C2>(2); ++k) run[k] += txy * w.weight<C2>(2, k);
        }
}

// Adds the rows of E_C1: row node weight times (T_C1,c2 W_c2) for c2 = x, y, z.
// `row_of(node, C1)` is the matrix row of E_C1 at `node`, or -1 if it has no
// plasma response.
template <int C1, typename RowOf>
void add_component_rows(YeeStencilMatrix& matrix, const RowOf& row_of, const ElectricWeights& w,
                        const Eigen::Matrix3d& response) {
    for (int i = 0; i < ElectricWeights::width<C1>(0); ++i)
        for (int j = 0; j < ElectricWeights::width<C1>(1); ++j)
            for (int k = 0; k < ElectricWeights::width<C1>(2); ++k) {
                const int node[3] = {w.first<C1>(0) + i, w.first<C1>(1) + j, w.first<C1>(2) + k};
                const int row = row_of(node, C1);
                if (row < 0)
                    continue;
                const double row_weight = w.weight<C1>(0, i) * w.weight<C1>(1, j) * w.weight<C1>(2, k);
                add_row_block<C1, 0>(matrix, row, node, w, row_weight * response(C1, 0));
                add_row_block<C1, 1>(matrix, row, node, w, row_weight * response(C1, 1));
                add_row_block<C1, 2>(matrix, row, node, w, row_weight * response(C1, 2));
            }
}
}   // namespace

// Adds W T W^T of one particle. Rows lie on nodes cell-1 .. cell+2 of the
// particle cell, so particles of cells four apart never share a row.
void SimulationEccapfim::deposit_particle_mass(const Vector3R& position, const Eigen::Matrix3d& response) {
    const ElectricWeights w(domain.to_cell_coordinates(position));
    // A node behind a wall (the S2 weights of a particle next to it reach
    // there) has no row; a Dirichlet row keeps the identity of the Maxwell
    // operator.
    const auto row_of = [&](const int node[3], int component) {
        const int row = reduced_dof(node[0] + GHOST_CELLS, node[1] + GHOST_CELLS, node[2] + GHOST_CELLS, component);
        return row >= 0 && electric_free_[row] != 0 ? row : -1;
    };
    add_component_rows<0>(stencil_operator_, row_of, w, response);
    add_component_rows<1>(stencil_operator_, row_of, w, response);
    add_component_rows<2>(stencil_operator_, row_of, w, response);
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
        // The orbit kernels average E along x^n -> x^{n+1}: the response is
        // spread over the chord, sampled at mass_matrix_samples points (1: the
        // midpoint). Orbits split by wall events are rare and use it too.
        const auto points = [&](int cell) { return static_cast<int>(state.trial(cell).size()) * mass_matrix_samples_; };
        const auto point = [&](int cell, int index) {
            const int p = index / mass_matrix_samples_;
            const Vector3R position =
                mass_matrix_point(sp(cell)[p].coord, state.trial(cell)[p].coord, index % mass_matrix_samples_);
            return algorithmsECCAPFIM::wrap_position(position, domain, &bc_handler);
        };
        const auto response = [&](const Vector3R& position) {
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
        deposit_mass_source(state.trial.capacity(), points, point, response);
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
