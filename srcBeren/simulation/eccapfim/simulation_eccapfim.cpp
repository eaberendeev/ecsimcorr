#include "simulation_eccapfim.h"

#include <omp.h>

#include <Eigen/Core>
#include <Eigen/QR>
#include <algorithm>
#include <amgcl/adapter/eigen.hpp>
#include <amgcl/amg.hpp>
#include <amgcl/backend/builtin.hpp>
#include <amgcl/coarsening/smoothed_aggregation.hpp>
#include <amgcl/make_solver.hpp>
#include <amgcl/relaxation/spai0.hpp>
#include <amgcl/solver/cg.hpp>
#include <array>
#include <atomic>
#include <cassert>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "algorithms_eccapfim.h"
#include "config/field_config.h"
#include "coupling/stencil.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/DiagnosticMeasurements.h"
#include "diagnostics/OutputFactory.h"
#include "fields/Damping.h"
#include "fields/external_fieldsB.h"
#include "fields/external_fieldsE.h"
#include "io/field_io.h"
#include "io/recovery.h"
#include "particles/particle_sources.h"
#include "runtime/log_macros.h"
#include "runtime/logger.h"
#include "runtime/profiler.h"
#include "utils/blas.h"

AMGCL_USE_EIGEN_VECTORS_WITH_BUILTIN_BACKEND();

struct SimulationEccapfim::AmgclMaxwellSolver {
    using Backend = amgcl::backend::builtin<double>;
    using Preconditioner = amgcl::amg<Backend, amgcl::coarsening::smoothed_aggregation, amgcl::relaxation::spai0>;
    using Solver = amgcl::make_solver<Preconditioner, amgcl::solver::cg<Backend>>;

    Solver solver;

    AmgclMaxwellSolver(const Operator& matrix, const Solver::params& params) : solver(matrix, params) {
    }
};

namespace {
// Parallel SpMV for row-major sparse operator on an Eigen::VectorXd.
void spmv_operator(const Operator& matrix, const Eigen::VectorXd& x, Eigen::VectorXd& y) {
    const int rows = static_cast<int>(matrix.rows());
    y.resize(rows);
#pragma omp parallel for schedule(dynamic, 16 * 1024)
    for (int row = 0; row < rows; ++row) {
        double sum = 0.0;
        for (Operator::InnerIterator it(matrix, row); it; ++it) sum += it.value() * x[it.col()];
        y[row] = sum;
    }
}

// Solves min_c ||sum_j c_j cols[j] + rhs||_2 through the m x m scaled Gram
// matrix G_ij = cols[i] . cols[j], keeping all O(N) work in parallel blas.
Eigen::VectorXd solve_scaled_gram(const std::vector<Eigen::VectorXd>& cols, const Eigen::VectorXd& rhs) {
    const int m = static_cast<int>(cols.size());
    Eigen::MatrixXd gram(m, m);
    Eigen::VectorXd projection(m);
    Eigen::VectorXd scale(m);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j <= i; ++j) gram(i, j) = gram(j, i) = blas::dot(cols[i], cols[j]);
        projection[i] = -blas::dot(cols[i], rhs);
        scale[i] = gram(i, i) > 0.0 ? 1.0 / std::sqrt(gram(i, i)) : 0.0;
    }

    const Eigen::MatrixXd scaled = scale.asDiagonal() * gram * scale.asDiagonal();
    return scale.cwiseProduct(scaled.completeOrthogonalDecomposition().solve(scale.cwiseProduct(projection)));
}
}   // namespace

SimulationEccapfim::SimulationEccapfim() = default;

SimulationEccapfim::SimulationEccapfim(const nlohmann::json& s_config, const nlohmann::json& p_config, int argc,
                                       char** argv)
    : Simulation(s_config, p_config, argc, argv) {
}

SimulationEccapfim::~SimulationEccapfim() = default;

void SimulationEccapfim::init() {
    RECORD_TIMER;
    const double dt = system_config.at("Dt").get<double>();
    if (!std::isfinite(dt) || dt <= 0)
        throw std::invalid_argument("ECCAPFIM requires finite Dt > 0");
    for (const char* key : {"Dx", "Dy", "Dz"}) {
        const double h = system_config.at(key).get<double>();
        if (!std::isfinite(h) || h <= 0)
            throw std::invalid_argument("ECCAPFIM requires positive grid spacing");
    }

    for (const char* key : {"NumCellsX", "NumCellsY", "NumCellsZ"})
        if (system_config.at(key).get<int>() < 1)
            throw std::invalid_argument("ECCAPFIM requires positive grid sizes");
    damping_parameters_ = damping_parameters_from_config(system_config);
    if (!system_config.contains("Boundary_conditions") || !system_config["Boundary_conditions"].is_array())
        throw std::invalid_argument("ECCAPFIM requires Boundary_conditions");
    bool has_er0 = false;
    for (const nlohmann::json& entry : system_config["Boundary_conditions"]) {
        if (!entry.is_object() || entry.size() != 1 ||
            !(entry.contains("periodic") || entry.contains("open") || entry.contains("electron_reflection") ||
              entry.contains("er0")))
            throw std::invalid_argument("ECCAPFIM supports periodic, open, electron_reflection and er0 boundaries");
        // er0 prescribes E on the open layer of its face: a Dirichlet condition
        // of the coupled E+B solve, not an overwrite after it.
        if (entry.contains("er0")) {
            const nlohmann::json& params = entry.at("er0");
            for (const nlohmann::json& face : params.is_array() ? params : nlohmann::json::array({params}))
                if (face.value("mode", std::string("overwrite")) != "solv")
                    throw std::invalid_argument("ECCAPFIM er0 requires mode \"solv\"");
            has_er0 = true;
        }

        if (entry.contains("electron_reflection")) {
            const nlohmann::json& params = entry.at("electron_reflection");
            for (const nlohmann::json& face_cfg : params.is_array() ? params : nlohmann::json::array({params})) {
                const std::string face = face_cfg.at("face").get<std::string>();
                if (face != "ZMIN" && face != "ZMAX")
                    throw std::invalid_argument("ECCAPFIM electron_reflection requires a Z face");
            }
        }
    }

    const nlohmann::json cfg = system_config.value("Eccapfim", nlohmann::json::object());
    failure_dump_ = cfg.value("failure_dump", false);
    iteration_log_ = cfg.value("iteration_log", false);
    const std::string preconditioner = cfg.value("preconditioner", std::string("diagonal"));
    if (preconditioner == "diagonal")
        preconditioner_ = Preconditioner::Diagonal;
    else if (preconditioner == "incomplete_cholesky")
        preconditioner_ = Preconditioner::IncompleteCholesky;
    else if (preconditioner == "amgcl")
        preconditioner_ = Preconditioner::Amgcl;
    else if (preconditioner == "block_jacobi")
        preconditioner_ = Preconditioner::BlockJacobi;
    else if (preconditioner == "mass_matrix")
        preconditioner_ = Preconditioner::MassMatrix;
    else
        throw std::invalid_argument(
            "Eccapfim.preconditioner must be diagonal, incomplete_cholesky, amgcl, block_jacobi or mass_matrix");

    const std::string nonlinear_solver = cfg.value("nonlinear_solver", std::string("anderson"));
    if (nonlinear_solver != "anderson" && nonlinear_solver != "ngmres")
        throw std::invalid_argument("Eccapfim.nonlinear_solver must be anderson or ngmres");
    use_ngmres_ = nonlinear_solver == "ngmres";
    coupled_fields_ = cfg.value("coupled_fields", false);
    // xpic uses the mass matrix as the right nonlinear preconditioner of
    // NGMRES; Newton-Krylov with finite-difference Jacobian products remains
    // available and is the default without a mass matrix.
    const std::string coupled_solver = cfg.value(
        "coupled_solver", std::string(preconditioner_ == Preconditioner::MassMatrix ? "anderson" : "newton_krylov"));
    if (coupled_solver != "anderson" && coupled_solver != "ngmres" && coupled_solver != "newton_krylov")
        throw std::invalid_argument("Eccapfim.coupled_solver must be anderson, ngmres or newton_krylov");
    coupled_solver_ = coupled_solver == "anderson" ? CoupledSolver::Anderson
                      : coupled_solver == "ngmres" ? CoupledSolver::Ngmres
                                                   : CoupledSolver::NewtonKrylov;
    if (coupled_solver_ != CoupledSolver::NewtonKrylov && preconditioner_ != Preconditioner::MassMatrix)
        throw std::invalid_argument("Eccapfim.coupled_solver=" + coupled_solver +
                                    " requires preconditioner=mass_matrix");
    coupled_history_ = cfg.value("coupled_history", 30);
    mass_matrix_every_iteration_ = cfg.value("mass_matrix_every_iteration", false);
    mass_matrix_every_steps_ = cfg.value("mass_matrix_every_steps", 10);
    if (mass_matrix_every_steps_ < 1)
        throw std::invalid_argument("Eccapfim.mass_matrix_every_steps must be >= 1");
    mass_matrix_check_ = cfg.value("mass_matrix_check", false);
    mass_matrix_check_epsilon_ = cfg.value("mass_matrix_check_epsilon", 1e-7);
    const std::string mass_solver = cfg.value("mass_matrix_solver", std::string("gmres"));
    if (mass_solver != "sparse_lu" && mass_solver != "gmres")
        throw std::invalid_argument("Eccapfim.mass_matrix_solver must be gmres or sparse_lu");
    mass_matrix_lu_ = mass_solver == "sparse_lu";
    mass_matrix_tolerance_ = cfg.value("mass_matrix_tolerance", 1e-2);
    mass_matrix_max_iterations_ = cfg.value("mass_matrix_max_iterations", 20);
    if (mass_matrix_max_iterations_ < 1)
        throw std::invalid_argument("Eccapfim.mass_matrix_max_iterations must be >= 1");
    if (coupled_solver_ == CoupledSolver::Ngmres && coupled_history_ < 1)
        throw std::invalid_argument("Eccapfim.coupled_history must be at least 1 for NGMRES");
    if (coupled_history_ < 0 || coupled_history_ > 100 || mass_matrix_tolerance_ <= 0 ||
        !std::isfinite(mass_matrix_tolerance_))
        throw std::invalid_argument("ECCAPFIM: invalid NGMRES or mass-matrix settings");
    if (has_er0 && !coupled_fields_)
        throw std::invalid_argument("ECCAPFIM er0 requires Eccapfim.coupled_fields=true");
    coupled_atol_ = cfg.value("coupled_atol", 1e-10);
    coupled_rtol_ = cfg.value("coupled_rtol", 1e-10);
    coupled_max_outer_ = cfg.value("coupled_max_outer", 100);
    anderson_stall_ = cfg.value("anderson_stall", 10);
    fallback_max_outer_ = cfg.value("fallback_max_outer", 10);
    if (anderson_stall_ < 0 || fallback_max_outer_ < 1)
        throw std::invalid_argument("Eccapfim.anderson_stall must be >= 0 and fallback_max_outer >= 1");
    accept_rtol_ = cfg.value("accept_rtol", 0.0);
    if (!std::isfinite(accept_rtol_) || accept_rtol_ < 0)
        throw std::invalid_argument("Eccapfim.accept_rtol must be >= 0");
    coupled_gmres_restart_ = cfg.value("coupled_gmres_restart", 20);
    coupled_gmres_max_ = cfg.value("coupled_gmres_max", 60);
    inexact_orbits_ = cfg.value("inexact_orbits", 0.1);
    if (!std::isfinite(coupled_atol_) || coupled_atol_ <= 0 || !std::isfinite(coupled_rtol_) || coupled_rtol_ < 0 ||
        coupled_max_outer_ < 1 || coupled_gmres_restart_ < 1 || coupled_gmres_max_ < 1 || inexact_orbits_ < 0 ||
        !std::isfinite(inexact_orbits_))
        throw std::invalid_argument("ECCAPFIM: invalid coupled-field solver settings");
    absolute_tolerance_ = cfg.value("atol", 1e-10);
    relative_tolerance_ = cfg.value("rtol", 1e-10);
    particle_tolerance_ = cfg.value("particle_tolerance", 1e-12);
    orbit_tolerance_floor_ = particle_tolerance_;
    mixing_ = cfg.value("mixing", 0.5);
    max_iterations_ = cfg.value("max_iterations", 200);
    history_ = cfg.value("history", 6);
    particle_iterations_ = cfg.value("particle_iterations", 100);
    if (!std::isfinite(absolute_tolerance_) || absolute_tolerance_ <= 0 || !std::isfinite(relative_tolerance_) ||
        relative_tolerance_ < 0 || !std::isfinite(particle_tolerance_) || particle_tolerance_ <= 0 ||
        !std::isfinite(mixing_) || mixing_ <= 0 || mixing_ > 1 || max_iterations_ < 1 || history_ < 0 ||
        history_ > 30 || particle_iterations_ < 1)
        throw std::invalid_argument("ECCAPFIM: invalid nonlinear solver settings");
    Simulation::init();
    init_operators();
}

SimulationEccapfim::Vector SimulationEccapfim::pack(const Field3d& field) const {
    const Vector3I n = unknown_range_.end - unknown_range_.start;
    RECORD_TIMER_PARAMS(2 * 3 * n.prod() * sizeof(double), timer::MeasureUnit::byte);
    const Vector3I first = unknown_range_.start;
    Vector result(3 * n.prod());
#pragma omp parallel for collapse(3) schedule(static)
    for (int i = 0; i < n.x(); ++i)
        for (int j = 0; j < n.y(); ++j)
            for (int k = 0; k < n.z(); ++k) {
                const int p = 3 * ((i * n.y() + j) * n.z() + k);
                for (int c = 0; c < 3; ++c) result[p + c] = field(i + first.x(), j + first.y(), k + first.z(), c);
            }
    return result;
}

void SimulationEccapfim::unpack(const Vector& vector, Field3d& field) const {
    const Vector3I n = unknown_range_.end - unknown_range_.start;
    RECORD_TIMER_PARAMS(2 * 3 * n.prod() * sizeof(double), timer::MeasureUnit::byte);
    const Vector3I first = unknown_range_.start;
#pragma omp parallel for collapse(3) schedule(static)
    for (int i = 0; i < n.x(); ++i)
        for (int j = 0; j < n.y(); ++j)
            for (int k = 0; k < n.z(); ++k) {
                const int p = 3 * ((i * n.y() + j) * n.z() + k);
                for (int c = 0; c < 3; ++c) field(i + first.x(), j + first.y(), k + first.z(), c) = vector[p + c];
            }
    algorithmsECCAPFIM::copy_periodic_nodes(field, domain, bc_handler);
}

void SimulationEccapfim::init_operators() {
    RECORD_TIMER;
    MaxwellStencils stencils = assemble_maxwell_stencils(domain, bc_handler);
    field_system_.init(stencils, domain, dt_, bc_handler);
    maxwell.init(std::move(stencils));
    // The cylinder wall masks E and B like a flat open face; particles crossing
    // it are removed. Inside the box it replaces the X and Y faces.
    const bool cylinder = domain.geom.use_cylinder;
    if (cylinder) {
        if (!bc_handler.path_policy().clips(Face::CYLINDER))
            throw std::invalid_argument("ECCAPFIM with CylinderDomain requires an open CYLINDER face");
        for (int d = 0; d < 2; ++d)
            if (bc_handler.is_periodic(d) ||
                domain.geom.cyl_center[d] - domain.geom.cyl_radius < domain.geom.box_min[d] ||
                domain.geom.cyl_center[d] + domain.geom.cyl_radius > domain.geom.box_max[d])
                throw std::invalid_argument("ECCAPFIM CylinderDomain must lie inside a nonperiodic X-Y box");
    }
    // Every other nonperiodic face must define the fate of an outgoing particle.
    for (int d = cylinder ? 2 : 0; d < 3; ++d) {
        const Face low[] = {Face::XMIN, Face::YMIN, Face::ZMIN};
        const Face high[] = {Face::XMAX, Face::YMAX, Face::ZMAX};
        if (!bc_handler.is_periodic(d) &&
            (!bc_handler.path_policy().clips(low[d]) || !bc_handler.path_policy().clips(high[d])))
            throw std::invalid_argument("ECCAPFIM requires open or reflecting conditions on both nonperiodic faces");
        if (bc_handler.is_periodic(d) &&
            (bc_handler.path_policy().clips(low[d]) || bc_handler.path_policy().clips(high[d])))
            throw std::invalid_argument("ECCAPFIM cannot combine periodic and removing conditions on one axis");
    }

    unknown_range_ = bc_handler.active_range(domain.grid);
    const Vector3I n = unknown_range_.end - unknown_range_.start;

    electric_mask_.resize(domain.size(), 3);
    electric_mask_.data().setOnes();
    // Reuse the exact component-dependent Yee mask of open/electron_reflection.
    // ELECTRIC does not sum periodic copies; deposits already target owners.
    // er0 writes its prescribed values there: its Dirichlet DOFs are cleared.
    bc_handler.apply_to_fields(electric_mask_, FieldType::ELECTRIC, domain);
    for (const ElectricDirichletEntry& entry : bc_handler.electric_dirichlet(domain)) {
        const std::array<int, 4> index = domain.grid.pos_vind_range(entry.row);
        electric_mask_(index[0], index[1], index[2], index[3]) = 0.0;
    }

    has_dirichlet_ = !bc_handler.electric_dirichlet(domain).empty();
    electric_free_ = pack(electric_mask_);
    density_free_.resize(domain.size(), 1);
    density_free_.data().setOnes();
    bc_handler.apply_to_fields(density_free_, FieldType::DENSITY, domain);
#pragma omp parallel for schedule(static)
    for (int p = 0; p < density_free_.capacity(); ++p) density_free_[p] = density_free_[p] != 0 ? 1 : 0;

    const bool need_maxwell_row = !coupled_fields_ || preconditioner_ == Preconditioner::MassMatrix;
    const bool need_maxwell_col = !coupled_fields_ && (preconditioner_ == Preconditioner::Diagonal ||
                                                       preconditioner_ == Preconditioner::IncompleteCholesky ||
                                                       preconditioner_ == Preconditioner::BlockJacobi);

    if (need_maxwell_row) {
        timer::commonTimer timerMaxwell("fill maxwell matrix");
        std::vector<Eigen::Triplet<double>> entries;

        // Restrict the Yee I - M, M = -dt^2/4 curlB curlE on storage, to independent
        // nodes. Zero Dirichlet DOFs have identity rows and no free-row columns.
        // Thus operator, RHS and nonlinear current impose the same E_b = 0.
        const auto physical = [&](const std::array<int, 4>& node) {
            for (int d = 0; d < 3; ++d)
                if (node[d] < unknown_range_.start[d] || node[d] >= unknown_range_.end[d])
                    return false;
            return true;
        };

        for (int outer = 0; outer < field_system_.M.outerSize(); ++outer) {
            const std::array<int, 4> row_node = domain.grid.pos_vind_range(outer);
            if (!physical(row_node))
                continue;
            const int row = reduced_dof(row_node[0], row_node[1], row_node[2], row_node[3]);
            if (electric_free_[row] == 0)
                continue;
            for (Operator::InnerIterator it(field_system_.M, outer); it; ++it) {
                const std::array<int, 4> col_node = domain.grid.pos_vind_range(it.col());
                const int col = reduced_dof(col_node[0], col_node[1], col_node[2], col_node[3]);
                if (col >= 0 && electric_free_[col] != 0)
                    entries.emplace_back(row, col, -it.value());
            }
        }

        for (int row = 0; row < electric_free_.size(); ++row) entries.emplace_back(row, row, 1.0);

        maxwell_row_.resize(3 * n.prod(), 3 * n.prod());
        maxwell_row_.setFromTriplets(entries.begin(), entries.end());
        if (need_maxwell_col)
            maxwell_ = maxwell_row_;
        timerMaxwell.finish();
    }

    if (preconditioner_ == Preconditioner::MassMatrix) {
        // Both numberings run over the nodes in storage order, x, y, z and
        // then the component, so the map keeps the order of the columns.
        response_row_.resize(field_system_.unknowns());
        for (int u = 0; u < field_system_.unknowns(); ++u) {
            const std::array<int, 4> node = domain.grid.pos_vind_range(field_system_.storage_index[u]);
            const int row = reduced_dof(node[0], node[1], node[2], node[3]);
            response_row_[u] = row >= 0 && electric_free_[row] != 0 ? row : -1;
            assert((response_row_[u] < 0 || u == 0 || response_row_[u - 1] < response_row_[u]) &&
                   "unknowns map to increasing rows");
        }
        occupied_cells_.resize(domain.size());
    }

    if (coupled_fields_)
        return;

    switch (preconditioner_) {
        case Preconditioner::Diagonal:
            maxwell_solver_.setTolerance(1e-13);
            maxwell_solver_.setMaxIterations(2000);
            maxwell_solver_.compute(maxwell_);
            if (maxwell_solver_.info() != Eigen::Success)
                throw std::runtime_error("ECCAPFIM: invalid Maxwell operator");
            break;
        case Preconditioner::IncompleteCholesky:
            maxwell_ic_solver_.setTolerance(1e-13);
            maxwell_ic_solver_.setMaxIterations(2000);
            maxwell_ic_solver_.compute(maxwell_);
            if (maxwell_ic_solver_.info() != Eigen::Success)
                throw std::runtime_error("ECCAPFIM: incomplete Cholesky preconditioner failed");
            break;
        case Preconditioner::Amgcl:
            try {
                // The AMGCL Eigen adapter consumes rows.
                AmgclMaxwellSolver::Solver::params params;
                params.solver.tol = 1e-13;
                params.solver.maxiter = 2000;
                amgcl_solver_ = std::make_unique<AmgclMaxwellSolver>(maxwell_row_, params);
            } catch (const std::exception& error) {
                throw std::runtime_error(std::string("ECCAPFIM: AMGCL setup failed: ") + error.what());
            }
            break;
        case Preconditioner::BlockJacobi:
            maxwell_block_solver_.setTolerance(1e-13);
            maxwell_block_solver_.setMaxIterations(2000);
            maxwell_block_solver_.compute(maxwell_);
            if (maxwell_block_solver_.info() != Eigen::Success)
                throw std::runtime_error("ECCAPFIM: block-Jacobi preconditioner failed");
            break;
        case Preconditioner::MassMatrix:
            break;
    }
}

void SimulationEccapfim::init_fields() {
    RECORD_TIMER;
    for (Field3d* field :
         {&fieldE, &fieldEn, &fieldEp, &fieldB, &fieldBn, &fieldBHalf, &fieldBInit, &fieldE_external, &fieldJ}) {
        field->resize(domain.size(), 3);
        field->setZero();
    }

    if (system_config.value("StartFromTime", 0) > 0)
        read_fields_from_recovery(fieldE, fieldB);
    else {
        // Self-consistent E^0 and B^0, e.g. a wave perturbation.
        if (std::unique_ptr<ElectricFieldConfig> config = create_electric_field_config(system_config, "InitialFieldE"))
            config->apply(fieldE, domain);
        if (std::unique_ptr<MagneticFieldConfig> config = create_magnetic_field_config(system_config, "InitialFieldB"))
            config->apply(fieldB, domain);
    }

    if (std::unique_ptr<ElectricFieldConfig> config = create_electric_field_config(system_config, "ExternalFieldE"))
        config->apply(fieldE_external, domain);
    if (std::unique_ptr<MagneticFieldConfig> config = create_magnetic_field_config(system_config, "ExternalFieldB"))
        config->apply(fieldBInit, domain);
    for (Field3d* field : {&fieldE, &fieldB, &fieldE_external, &fieldBInit}) {
        if (!blas::allFinite(*field))
            throw std::invalid_argument("ECCAPFIM: nonfinite initial fields");
        algorithmsECCAPFIM::copy_periodic_nodes(*field, domain, bc_handler);
    }

    bc_handler.apply_to_fields(fieldE, FieldType::ELECTRIC, domain);
    bc_handler.apply_to_fields(fieldB, FieldType::MAGNETIC, domain);
    fieldEn = fieldE;
    fieldBn = fieldB;
    fieldEp = fieldE;
}

void SimulationEccapfim::collect_charge_density(Field3d& field) const {
    RECORD_TIMER;
    field.resize(domain.size(), 1);
    field.setZero();
    // Neutral species carry number density and do not enter the charge balance.
    for (const Species::value_type& entry : species) {
        const ParticlesArray& sp = *entry.second;
        if (sp.is_neutral())
            continue;
        const double weight = sp.mpw() * sp.charge();
        const int chunk = algorithmsECCAPFIM::particle_cell_chunk(sp.size());
#pragma omp parallel for schedule(dynamic, chunk)
        for (int cell = 0; cell < sp.size(); ++cell)
            for (const Particle& particle : sp(cell))
                algorithmsECCAPFIM::deposit_charge(field, particle.coord, weight, domain, bc_handler);
    }

    algorithmsECCAPFIM::copy_periodic_nodes(field, domain, bc_handler);
    blas::cwise_mul(field, density_free_);
}

void SimulationEccapfim::prepare_step(int timestep) {
    RECORD_TIMER;
    // As in ECSIM, the layers damp the accepted fields before they become the
    // old level: the energy balance of the step starts from the damped fields.
    // Prescribed (er0) electric DOFs stay fixed at their boundary value, so
    // damping must not scale them or count their energy as damped.
    std::vector<std::pair<std::array<int, 4>, double>> prescribed_e;
    if (has_dirichlet_ && damping_parameters_.type != DampingType::None) {
        const std::vector<ElectricDirichletEntry>& dirichlet = bc_handler.electric_dirichlet(domain);
        prescribed_e.reserve(dirichlet.size());
        for (const ElectricDirichletEntry& entry : dirichlet) {
            const std::array<int, 4> index = domain.grid.pos_vind_range(entry.row);
            prescribed_e.emplace_back(index, fieldEn(index[0], index[1], index[2], index[3]));
        }
    }

    damping_energy_ = damping_fields(fieldEn, fieldBn, domain, damping_parameters_);
    if (!prescribed_e.empty()) {
        for (const std::pair<std::array<int, 4>, double>& saved : prescribed_e) {
            const std::array<int, 4>& index = saved.first;
            const double before = saved.second;
            const double after = fieldEn(index[0], index[1], index[2], index[3]);
            damping_energy_ -= 0.5 * (before * before - after * after);
            fieldEn(index[0], index[1], index[2], index[3]) = before;
        }
        algorithmsECCAPFIM::copy_periodic_nodes(fieldEn, domain, bc_handler);
    }

    fieldE = fieldEn;
    fieldB = fieldBn;
    fieldJ.setZero();
    for (Species::value_type& entry : species) {
        ParticlesArray& sp = *entry.second;
        sp.begin_step();
        sp.step_state.injection_energy =
            inject_particles_step(sp, particle_sources.at(sp.name()).injection, timestep, domain, dt_,
                                  system_config.value("co_locate_species", true));
    }
}

SimulationEccapfim::StepParticleStates SimulationEccapfim::init_step_particles() const {
    RECORD_TIMER;
    StepParticleStates states;
    for (const Species::value_type& entry : species) {
        StepParticleState& state = states[entry.first];
        state.species = entry.second.get();
        state.current.resize(domain.size(), 3);
        state.trial.resize(domain.size());
        state.events.resize(domain.size());
        state.trial = entry.second->cells();
#pragma omp parallel for schedule(static)
        for (int cell = 0; cell < state.trial.capacity(); ++cell) state.events(cell).resize(state.trial(cell).size());
    }

    return states;
}

void SimulationEccapfim::push_particles_and_deposit_current(StepParticleStates& states, const Field3d& electric,
                                                            const Field3d& magnetic) {
    RECORD_TIMER;
    fieldJ.setZero();
    // Thread-private current arrays, summed after the push: no atomic updates.
    const int threads = omp_get_max_threads();
    kinetic_thread_current_.resize(threads);
    for (Field3d& current : kinetic_thread_current_)
        if (current.capacity() != fieldJ.capacity())
            current.resize(domain.size(), 3);
    for (StepParticleStates::value_type& entry : states) {
        StepParticleState& state = entry.second;
        ParticlesArray& sp = *state.species;
#pragma omp parallel for schedule(static)
        for (int t = 0; t < threads; ++t) kinetic_thread_current_[t].setZero();
        const PathPolicy policy = bc_handler.path_policy(sp, domain);
        std::exception_ptr failure;
        int failed_cell = -1;
        size_t failed_particle = 0;

        timer::commonTimer timerParticlePush("eccapfim particle push");
        const int chunk = algorithmsECCAPFIM::particle_cell_chunk(state.trial.capacity());
#pragma omp parallel for schedule(dynamic, chunk)
        for (int cell = 0; cell < state.trial.capacity(); ++cell) {
            size_t particle_index = 0;
            try {
                const std::vector<Particle>& initial = sp(cell);
                std::vector<Particle>& trial = state.trial(cell);
                for (size_t p = 0; p < initial.size(); ++p) {
                    particle_index = p;
                    const Particle guess = trial[p];
                    trial[p] = algorithmsECCAPFIM::advance_particle(
                        initial[p], electric, magnetic, kinetic_thread_current_[omp_get_thread_num()],
                        sp.is_neutral() ? 0 : sp.charge() / sp.mass(), sp.is_neutral() ? 0 : sp.charge() * sp.mpw(),
                        dt_, domain, std::max(particle_tolerance_, orbit_tolerance_), particle_iterations_, bc_handler,
                        policy, &state.events(cell)[p], state.warm ? &guess : nullptr);
                }
            } catch (...) {
#pragma omp critical(eccapfim_particle_failure)
                {
                    if (!failure) {
                        failure = std::current_exception();
                        failed_cell = cell;
                        failed_particle = particle_index;
                    }
                }
            }
        }
        timerParticlePush.finish();

        if (failure) {
            // Only the simulation thread writes files, after all particle workers join.
            nlohmann::json report{{"step", current_timestep_},
                                  {"field_iteration", nonlinear_iterations},
                                  {"species", entry.first},
                                  {"cell", failed_cell},
                                  {"particle_index", failed_particle},
                                  {"dt", dt_},
                                  {"system_config", system_config},
                                  {"particles_config", particles_config},
                                  {"field_format", "3 int32 dimensions followed by doubles; Field3d storage order"}};
            const Particle& particle = sp(failed_cell)[failed_particle];
            report["initial"] = {{"position", {particle.coord.x(), particle.coord.y(), particle.coord.z()}},
                                 {"velocity", {particle.velocity.x(), particle.velocity.y(), particle.velocity.z()}}};
            try {
                std::rethrow_exception(failure);
            } catch (const algorithmsECCAPFIM::ParticleSolveFailure& error) {
                report["particle_solver"] = error.details;
                report["error"] = error.what();
            } catch (const std::exception& error) {
                report["error"] = error.what();
            }

            std::cerr << "ECCAPFIM_FAILURE " << report.dump() << std::endl;
            if (failure_dump_) {
                try {
                    const std::filesystem::path directory =
                        std::filesystem::path("EccapfimFailure") / ("step_" + std::to_string(current_timestep_));
                    std::filesystem::create_directories(directory);
                    write_field_to_file((directory / "electric.backup").string(), electric);
                    write_field_to_file((directory / "magnetic.backup").string(), magnetic);
                    std::ofstream file;
                    file.exceptions(std::ios::failbit | std::ios::badbit);
                    file.open(directory / "failure.json");
                    file << report.dump(2) << '\n';
                    file.close();
                    std::cerr << "ECCAPFIM failure dump: " << directory << std::endl;
                } catch (const std::exception& error) {
                    std::cerr << "ECCAPFIM failure dump write failed: " << error.what() << std::endl;
                }
            }

            std::rethrow_exception(failure);
        }

        state.warm = true;
        if (iteration_log_) {
            long particles = 0;
            long split = 0;
            long halved = 0;
            long iterations = 0;
            int most = 0;
#pragma omp parallel for reduction(+ : particles, split, halved, iterations) reduction(max : most)
            for (int cell = 0; cell < state.events.capacity(); ++cell)
                for (const algorithmsECCAPFIM::OrbitBoundaryEvents& event : state.events(cell)) {
                    ++particles;
                    split += event.substeps > 1;
                    halved += event.halvings > 0;
                    iterations += event.iterations;
                    most = std::max(most, event.iterations);
                }
            std::ostringstream msg;
            msg << "ECCAPFIM_ORBITS step=" << current_timestep_ << " species=" << entry.first
                << " particles=" << particles << " split=" << split << " halved=" << halved
                << " mean_iterations=" << (particles > 0 ? double(iterations) / particles : 0.0)
                << " max_iterations=" << most;
            logger::info(msg.str());
        }

        timer::commonTimer timerCurrentFold("eccapfim current fold");
#pragma omp parallel for schedule(static)
        for (int p = 0; p < state.current.capacity(); ++p) {
            double sum = 0.0;
            for (int t = 0; t < threads; ++t) sum += kinetic_thread_current_[t](p);
            state.current(p) = sum;
        }

        algorithmsECCAPFIM::copy_periodic_nodes(state.current, domain, bc_handler);
        fieldJ += state.current;
        timerCurrentFold.finish();
    }
}

// `unknown_range_` and the arguments are storage indices (with ghost layers),
// the same numbering as pack().
int SimulationEccapfim::reduced_dof(int i, int j, int k, int component) const {
    const int storage[3] = {i, j, k};
    int index[3];
    for (int d = 0; d < 3; ++d) {
        index[d] = bc_handler.is_periodic(d) ? domain.grid.periodic_node_owner(storage[d], d) : storage[d];
        if (index[d] < unknown_range_.start[d] || index[d] >= unknown_range_.end[d])
            return -1;
    }

    const Vector3I n = unknown_range_.end - unknown_range_.start;
    return 3 * ((index[0] - unknown_range_.start.x()) * n.y() * n.z() + (index[1] - unknown_range_.start.y()) * n.z() +
                (index[2] - unknown_range_.start.z())) +
           component;
}

void SimulationEccapfim::begin_nonlinear_step() {
    kinetic_states_ = init_step_particles();
}

void SimulationEccapfim::evaluate_current(const Field3d& electric, const Field3d& magnetic) {
    push_particles_and_deposit_current(kinetic_states_, electric, magnetic);
}

void SimulationEccapfim::accept_nonlinear_step() {
    accept_particles(kinetic_states_);
}

void SimulationEccapfim::solve_electric_field() {
    RECORD_TIMER;
    const Field3d magnetic = fieldB + fieldBInit;   // Lorentz force uses B^n + B_external.
    Vector rhs = pack(fieldE + (0.5 * dt_) * (maxwell.curlB * fieldB));
    blas::cwise_mul(rhs, electric_free_);
    const auto residual = [&](const Vector& electric) -> Vector {
        timer::commonTimer timerResidual("eccapfim residual");
        if (!blas::allFinite(electric))
            throw std::runtime_error("ECCAPFIM: nonfinite field iterate");
        unpack(electric, fieldEp);
        const Field3d full_electric = fieldEp + fieldE_external;
        ++residual_evaluations_;
        evaluate_current(full_electric, magnetic);
        // Maxwell residual F(Eh) = M Eh - E^n - dt/2 curl B^n + dt/2 J[Eh].
        Vector result;
        spmv_operator(maxwell_row_, electric, result);
        blas::axpby(-1.0, rhs, 1.0, result);
        Vector current = pack(fieldJ);
        blas::cwise_mul(current, electric_free_);
        blas::axpby(0.5 * dt_, current, 1.0, result);
        timerResidual.finish();
        return result;
    };

    Vector x = pack(fieldE);
    Vector g(x.size());
    Vector diff(x.size());
    std::vector<Vector> old_f;
    std::vector<Vector> old_g;
    std::vector<Vector> old_x;
    std::vector<Vector> old_r;
    double initial_norm = 0;
    bool converged = false;
    for (int it = 0; it <= max_iterations_; ++it) {
        nonlinear_iterations = it;
        const Vector r = residual(x);

        nonlinear_residual = blas::norm(r);
        if (iteration_log_) {
            std::ostringstream msg;
            msg << "ECCAPFIM_RESIDUAL step=" << current_timestep_ << " iteration=" << it
                << " norm=" << std::setprecision(17) << nonlinear_residual << " target="
                << absolute_tolerance_ + relative_tolerance_ * (it == 0 ? nonlinear_residual : initial_norm);
            logger::info(msg.str());
        }
        if (!blas::allFinite(r) || !std::isfinite(nonlinear_residual))
            throw std::runtime_error("ECCAPFIM: nonfinite nonlinear residual");
        if (it == 0)
            initial_norm = nonlinear_residual;
        if (nonlinear_residual <= absolute_tolerance_ + relative_tolerance_ * initial_norm) {
            converged = true;
            break;
        }

        if (it == max_iterations_)
            break;
        Vector f;
        bool maxwell_ok = false;
        size_t maxwell_iterations = 0;

        timer::commonTimer timerMaxwellSolve("eccapfim Maxwell solve");
        switch (preconditioner_) {
            case Preconditioner::Amgcl: {
                f.resize(r.size());
                blas::fill(f, 0.0);
                std::tie(amgcl_iterations_, amgcl_error_) = amgcl_solver_->solver(r, f);
                blas::scale(f, mixing_);
                maxwell_iterations = amgcl_iterations_;
                maxwell_ok = std::isfinite(amgcl_error_) && amgcl_iterations_ < 2000;
                break;
            }
            case Preconditioner::IncompleteCholesky:
                f = maxwell_ic_solver_.solve(r);
                blas::scale(f, mixing_);
                maxwell_iterations = maxwell_ic_solver_.iterations();
                maxwell_ok = maxwell_ic_solver_.info() == Eigen::Success;
                break;
            case Preconditioner::MassMatrix:
                if (mass_matrix_every_iteration_)
                    mass_matrix_ready_ = false;
                ensure_mass_matrix(magnetic);
                f = solve_mass_system(r);
                blas::scale(f, mixing_);
                maxwell_iterations = 0;
                maxwell_ok = true;
                break;
            case Preconditioner::BlockJacobi:
                f = maxwell_block_solver_.solve(r);
                blas::scale(f, mixing_);
                maxwell_iterations = maxwell_block_solver_.iterations();
                maxwell_ok = maxwell_block_solver_.info() == Eigen::Success;
                break;
            case Preconditioner::Diagonal:
                f = maxwell_solver_.solve(r);
                blas::scale(f, mixing_);
                maxwell_iterations = maxwell_solver_.iterations();
                maxwell_ok = maxwell_solver_.info() == Eigen::Success;
                break;
        }
        timerMaxwellSolve.finish();

        if (!maxwell_ok || !blas::allFinite(f))
            throw std::runtime_error("ECCAPFIM: Maxwell preconditioner did not converge");
        if (iteration_log_) {
            std::ostringstream msg;
            msg << "ECCAPFIM_MAXWELL step=" << current_timestep_ << " iteration=" << it
                << " iterations=" << maxwell_iterations;
            logger::info(msg.str());
        }
        blas::sum(1.0, x, -1.0, f, g);
        const double f_norm = blas::norm(f);
        Vector next(x.size());
        blas::copy(g, next);
        if (use_ngmres_) {
            // Nonlinear GMRES on the unpreconditioned residual history:
            // x <- g + sum c_j (old_x_j - x), minimizing |r + sum c_j (old_r_j - r)|.
            const int m = static_cast<int>(old_x.size());
            if (m > 0) {
                std::vector<Vector> dR(m);
                for (int j = 0; j < m; ++j) {
                    dR[j].resize(r.size());
                    blas::sum(1.0, old_r[j], -1.0, r, dR[j]);
                }

                const Eigen::VectorXd coefficients = solve_scaled_gram(dR, r);
                Vector accelerated(x.size());
                blas::copy(g, accelerated);
                for (int j = 0; j < m; ++j) {
                    blas::sum(1.0, old_x[j], -1.0, x, diff);
                    blas::axpby(coefficients[j], diff, 1.0, accelerated);
                }

                blas::sum(1.0, accelerated, -1.0, g, diff);
                if (blas::allFinite(accelerated) && blas::norm(diff) <= 10.0 * f_norm) {
                    next = std::move(accelerated);
                } else {
                    old_x.clear();
                    old_r.clear();
                }
            }

            if (history_ > 0) {
                old_x.emplace_back(x.size());
                blas::copy(x, old_x.back());
                old_r.emplace_back(r.size());
                blas::copy(r, old_r.back());
                if (static_cast<int>(old_x.size()) > history_) {
                    old_x.erase(old_x.begin());
                    old_r.erase(old_r.begin());
                }
            }
        } else {
            // Anderson acceleration of the Maxwell-preconditioned fixed point:
            // minimizes |f + sum c_j (old_f_j - f)| over previous steps.
            const int m = static_cast<int>(old_f.size());
            if (m > 0) {
                std::vector<Vector> df(m);
                for (int j = 0; j < m; ++j) {
                    df[j].resize(f.size());
                    blas::sum(1.0, old_f[j], -1.0, f, df[j]);
                }

                const Eigen::VectorXd coefficients = solve_scaled_gram(df, f);
                Vector accelerated(x.size());
                blas::copy(g, accelerated);
                for (int j = 0; j < m; ++j) {
                    blas::sum(1.0, old_g[j], -1.0, g, diff);
                    blas::axpby(coefficients[j], diff, 1.0, accelerated);
                }

                blas::sum(1.0, accelerated, -1.0, x, diff);
                if (blas::allFinite(accelerated) && blas::norm(diff) <= 10.0 * f_norm) {
                    next = std::move(accelerated);
                } else {
                    old_f.clear();
                    old_g.clear();
                }
            }

            if (history_ > 0) {
                old_f.push_back(std::move(f));
                old_g.emplace_back(g.size());
                blas::copy(g, old_g.back());
                if (static_cast<int>(old_f.size()) > history_) {
                    old_f.erase(old_f.begin());
                    old_g.erase(old_g.begin());
                }
            }
        }

        x = std::move(next);
    }

    if (!converged)
        throw_unconverged("nonlinear field solve", absolute_tolerance_ + relative_tolerance_ * initial_norm);
}

void SimulationEccapfim::throw_unconverged(const std::string& solver, double tolerance) const {
    std::ostringstream message;
    message << "ECCAPFIM: " << solver << " failed after " << nonlinear_iterations << " iterations, residual "
            << std::scientific << nonlinear_residual << " > tolerance " << tolerance;
    throw std::runtime_error(message.str());
}

void SimulationEccapfim::accept_particles(StepParticleStates& states) {
    RECORD_TIMER;
    const IndexRange range = bc_handler.active_range(domain.grid);
    bool absorbed_any = false;

    struct AbsorbedParticle {
        int cell;
        size_t index;
        Vector3R coord;
        Vector3R velocity;
        Face face;
    };

    constexpr int64_t kLocksCount = 1 << 14;
    std::vector<std::atomic<int>> locks(kLocksCount);
#pragma omp parallel for schedule(static)
    for (int i = 0; i < static_cast<int>(kLocksCount); ++i) locks[i].store(0, std::memory_order_relaxed);

    for (StepParticleStates::value_type& entry : states) {
        StepParticleState& state = entry.second;
        ParticlesArray& sp = *state.species;
        // Full rebin: implicit orbits may cross several cells or the periodic seam.
#pragma omp parallel for schedule(static)
        for (int cell = 0; cell < sp.size(); ++cell) {
            sp(cell).clear();
        }

        const int threads = omp_get_max_threads();
        std::vector<std::vector<AbsorbedParticle>> thread_absorbed(threads);
        std::vector<std::array<int64_t, static_cast<size_t>(Face::Count)>> thread_reflected(threads);
        for (std::array<int64_t, static_cast<size_t>(Face::Count)>& counts : thread_reflected) counts.fill(0);

        const int chunk = algorithmsECCAPFIM::particle_cell_chunk(state.trial.capacity());
#pragma omp parallel for schedule(dynamic, chunk)
        for (int cell = 0; cell < state.trial.capacity(); ++cell) {
            const int tid = omp_get_thread_num();
            std::vector<AbsorbedParticle>& local_absorbed = thread_absorbed[tid];
            std::array<int64_t, static_cast<size_t>(Face::Count)>& local_reflected = thread_reflected[tid];
            const std::vector<Particle>& particles = state.trial(cell);
            const std::vector<algorithmsECCAPFIM::OrbitBoundaryEvents>& events = state.events(cell);
            for (size_t p = 0; p < particles.size(); ++p) {
                const Particle& particle = particles[p];
                const algorithmsECCAPFIM::OrbitBoundaryEvents& event = events[p];
                if (event.removed != Face::UNAVAILABLE) {
                    local_absorbed.push_back({cell, p, particle.coord, particle.velocity, event.removed});
                } else {
                    const Vector3I dest_idx = domain.storage_cell_index(particle.coord);
                    const int dest = domain.sind(dest_idx.x(), dest_idx.y(), dest_idx.z());
                    std::atomic<int>& lock = locks[dest & (kLocksCount - 1)];
                    int expected = 0;
                    while (!lock.compare_exchange_weak(expected, 1, std::memory_order_acquire,
                                                       std::memory_order_relaxed)) {
                        expected = 0;
                    }
                    sp(dest).push_back(particle);
                    lock.store(0, std::memory_order_release);
                }

                for (const Face face : ALL_FACES) {
                    const int count = event.reflected(face);
                    if (count != 0)
                        local_reflected[static_cast<size_t>(face)] += count;
                }
            }
        }

        for (const Face face : ALL_FACES) {
            int64_t total_reflected = 0;
            for (int t = 0; t < threads; ++t) total_reflected += thread_reflected[t][static_cast<size_t>(face)];
            if (total_reflected != 0)
                sp.step_state.boundary[face].reflected_count += total_reflected;
        }

        std::vector<AbsorbedParticle> absorbed;
        for (int t = 0; t < threads; ++t)
            absorbed.insert(absorbed.end(), thread_absorbed[t].begin(), thread_absorbed[t].end());
        // Sort in cell order so the energy each impulse removes is exact and reproducible.
        std::sort(absorbed.begin(), absorbed.end(), [](const AbsorbedParticle& a, const AbsorbedParticle& b) {
            return a.cell != b.cell ? a.cell < b.cell : a.index < b.index;
        });
        for (const AbsorbedParticle& item : absorbed) {
            // Neutral species carry no charge in the push or in rho, so they leave none.
            double field_energy = 0.0;
            if (!sp.is_neutral()) {
                field_energy = algorithmsECCAPFIM::remove_absorbed_charge(
                    fieldEn, electric_mask_, range, item.coord, item.face, sp.charge() * sp.mpw(), domain, bc_handler);
                absorbed_any = true;
            }
            sp.step_state.add_loss(item.face, get_energy_particle(item.velocity, sp.mass(), sp.mpw()) + field_energy);
        }

        sp.currentOnGrid = state.current;
    }

    if (absorbed_any)
        algorithmsECCAPFIM::copy_periodic_nodes(fieldEn, domain, bc_handler);
}

void SimulationEccapfim::make_step(int timestep) {
    current_timestep_ = timestep;
    RECORD_TIMER;
    // x^n and v^n remain unchanged while Eh, particle orbits and J are iterated.
    if (iteration_log_)
        logger::info("ECCAPFIM_BEGIN step=" + std::to_string(timestep));
    // The mass matrix is rebuilt every `mass_matrix_every_steps` steps: it is
    // only a preconditioner, so a lagged one changes the iterations, not the
    // converged solution.
    if (timestep - mass_matrix_step_ >= mass_matrix_every_steps_)
        mass_matrix_ready_ = false;
    residual_evaluations_ = 0;
    mass_solve_iterations_ = 0;
    begin_nonlinear_step();
    if (coupled_fields_) {
        solve_fields_coupled();
        accept_nonlinear_step();
        LOG_STEP("ECCAPFIM coupled iterations=" << nonlinear_iterations << " residual=" << nonlinear_residual);
    } else {
        solve_electric_field();

        // Eh = (E^{n+1} + E^n)/2; Faraday advances the self-consistent B field.
        fieldEn = 2.0 * fieldEp - fieldE;
        maxwell.advance_magnetic_field(fieldBn, fieldB, fieldE, fieldEn, dt_);
        algorithmsECCAPFIM::copy_periodic_nodes(fieldEn, domain, bc_handler);
        bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);
        algorithmsECCAPFIM::copy_periodic_nodes(fieldBn, domain, bc_handler);
        bc_handler.apply_to_fields(fieldBn, FieldType::MAGNETIC, domain);

        // The last residual used the accepted Eh: commit those orbits and their J once.
        accept_nonlinear_step();
        LOG_STEP("ECCAPFIM iterations=" << nonlinear_iterations << " residual=" << nonlinear_residual);
    }
}

Vector3R SimulationEccapfim::field_momentum(const Field3d& electric, const Field3d& magnetic) const {
    RECORD_TIMER;
    // Cell (i, j, k) has its centre at (i + 1/2, j + 1/2, k + 1/2): E_x at
    // (i + 1/2, j, k) is averaged over the four edges, B_x at (i, j + 1/2, k + 1/2)
    // over the two faces, and cyclically for y and z.
    const Vector3I n = domain.num_cells();
    double px = 0;
    double py = 0;
    double pz = 0;
#pragma omp parallel for collapse(3) reduction(+ : px, py, pz)
    for (int i = 0; i < n.x(); ++i)
        for (int j = 0; j < n.y(); ++j)
            for (int k = 0; k < n.z(); ++k) {
                const int i0 = algorithmsECCAPFIM::node_owner(i, 0, domain, bc_handler);
                const int i1 = algorithmsECCAPFIM::node_owner(i + 1, 0, domain, bc_handler);
                const int j0 = algorithmsECCAPFIM::node_owner(j, 1, domain, bc_handler);
                const int j1 = algorithmsECCAPFIM::node_owner(j + 1, 1, domain, bc_handler);
                const int k0 = algorithmsECCAPFIM::node_owner(k, 2, domain, bc_handler);
                const int k1 = algorithmsECCAPFIM::node_owner(k + 1, 2, domain, bc_handler);

                const Vector3R E(0.25 * (electric(i0, j0, k0, 0) + electric(i0, j0, k1, 0) + electric(i0, j1, k0, 0) +
                                         electric(i0, j1, k1, 0)),
                                 0.25 * (electric(i0, j0, k0, 1) + electric(i0, j0, k1, 1) + electric(i1, j0, k0, 1) +
                                         electric(i1, j0, k1, 1)),
                                 0.25 * (electric(i0, j0, k0, 2) + electric(i0, j1, k0, 2) + electric(i1, j0, k0, 2) +
                                         electric(i1, j1, k0, 2)));
                const Vector3R B(0.5 * (magnetic(i0, j0, k0, 0) + magnetic(i1, j0, k0, 0)),
                                 0.5 * (magnetic(i0, j0, k0, 1) + magnetic(i0, j1, k0, 1)),
                                 0.5 * (magnetic(i0, j0, k0, 2) + magnetic(i0, j0, k1, 2)));

                const Vector3R density = E.cross(B);
                px += density.x();
                py += density.y();
                pz += density.z();
            }
    return Vector3R(px, py, pz);
}

void SimulationEccapfim::make_diagnostic(int timestep) {
    RECORD_TIMER;
    if (!diagnostic_) {
        diagnostic_ = std::make_unique<Diagnostics>(species);
        outputs_ = OutputFactory::create(system_config.value("diagnostics", nlohmann::json::object()), domain, species,
                                         system_config, fieldEn, fieldBn, fieldE_external, fieldBInit);
    }

    Diagnostics& diag = *diagnostic_;
    const IndexRange range = bc_handler.active_range(domain.grid);
    double kinetic = 0;
    double previous = 0;
    double injected = 0;
    double external_work = 0;
    double lost = 0;

    for (const Species::value_type& entry : species) {
        const std::string& name = entry.first;
        const ParticlesArray* ptr = entry.second.get();
        const ParticleMoments moments = ptr->diagnostic_moments();
        diag.addValue(name, moments.energy());
        diag.addValue(name + "Particles", static_cast<double>(moments.count));
        diag.addValue(name + "Inject", ptr->step_state.injection_energy);
        diag.addValue(name + "XY", moments.kinetic.x() + moments.kinetic.y());
        diag.addValue(name + "Z", moments.kinetic.z());
        diag.addBoundary(name + "_InjectE", ptr->step_state.injection_energy);
        diag.addBoundary(name + "_InjectN", ptr->step_state.injection_count);
        for (const Face face : ALL_FACES) {
            if (face == Face::CYLINDER && !domain.geom.use_cylinder)
                continue;
            const std::unordered_map<Face, BoundaryStepEvents>::const_iterator it = ptr->step_state.boundary.find(face);
            const BoundaryStepEvents stats = it != ptr->step_state.boundary.end() ? it->second : BoundaryStepEvents{};
            const std::string prefix = name + "_" + ALL_FACE_NAMES[static_cast<size_t>(face)];
            diag.addBoundary(prefix + "LostE", stats.lost_energy);
            diag.addBoundary(prefix + "LostN", stats.lost_count);
            diag.addBoundary(prefix + "ReflN", stats.reflected_count);
            diag.addBoundary(prefix + "EmitE", 0);
            diag.addBoundary(prefix + "EmitN", 0);
        }

        lost += ptr->step_state.total_lost_energy();
        kinetic += moments.energy();
        previous += ptr->step_state.kinetic_energy_before_step;
        injected += ptr->step_state.injection_energy;
        // currentOnGrid is produced by the first accepted step; at t=0 it is
        // not yet a physical current and must not contribute to diagnostics.
        if (timestep > 0)
            external_work += dt_ * dot_product_sum(fieldE_external, ptr->currentOnGrid, range);
    }

    const double e = 0.5 * dot_product_sum(fieldEn, fieldEn, range);
    const double b = 0.5 * dot_product_sum(fieldBn, fieldBn, range);
    const double delta =
        e + b - (0.5 * dot_product_sum(fieldE, fieldE, range)) - (0.5 * dot_product_sum(fieldB, fieldB, range));
    // Magnetization enters through J = J_free + curl_B M, so its work M . dB is
    // already part of E . J and of the field energy change.
    const double balance = kinetic - previous - injected + delta - external_work + lost;
    // Prescribed E (er0): Ampere holds on the free DOFs only. The particles
    // gain dt E_h . J over all DOFs, the free E energy changes by
    // dt E_h . (curl_B B_h - J) over the free DOFs and the B energy by
    // -dt B_h . curl_E E_h; the remainder is the boundary work of the step.
    // curl_B and curl_E are not adjoint on the prescribed layer, so no term
    // is folded into the other.
    double dirichlet_work = 0;
    if (has_dirichlet_ && timestep > 0) {
        Field3d free_electric(domain.size(), 3);
        Field3d prescribed(domain.size(), 3);
        blas::cwise_mul(fieldEp, electric_mask_, free_electric);
        blas::sum(1.0, fieldEp.data(), -1.0, free_electric.data(), prescribed.data());
        dirichlet_work = dt_ * (dot_product_sum(prescribed, fieldJ, range) +
                                dot_product_sum(free_electric, maxwell.curlB * fieldBHalf, range) -
                                dot_product_sum(fieldBHalf, maxwell.curlE * fieldEp, range));
    }

    diag.addValue("energyFieldE", e);
    diag.addValue("energyFieldB", b);
    diag.addValue("energyFieldBFull", (0.5 * dot_product_sum(fieldBn + fieldBInit, fieldBn + fieldBInit, range)));
    diag.addValue("totalInjectEnergy", injected);
    diag.addValue("totalEmitEnergy", 0);
    diag.addValue("totalLostEnergy", lost);
    diag.addValue("energyDamping", damping_energy_);
    diag.addValue("deltaKinetic", kinetic - previous);
    diag.addValue("deltaField", delta);
    diag.addValue("JeExWork", external_work);
    diag.addValue("JeRealWork", dt_ * dot_product_sum(fieldEp, fieldJ, range));
    diag.addValue("energyResidualRaw", balance);
    if (has_dirichlet_)
        diag.addValue("dirichletWork", dirichlet_work);
    diag.addValue("energyResidualDiscrete", balance - dirichlet_work);
    diag.addValue("energyConserve", std::abs(balance - dirichlet_work));
    diag.addValue("nonlinearResidual", nonlinear_residual);
    diag.addValue("nonlinearIterations", nonlinear_iterations);
    diag.addValue("nonlinearEvaluations", residual_evaluations_);
    diag.addValue("massSolveIterations", static_cast<double>(mass_solve_iterations_));
    if (accept_rtol_ > 0)
        diag.addValue("acceptedUnconverged", static_cast<double>(accepted_unconverged_));
    // Momentum of the accepted step: sum m w v of the markers and sum E x B of
    // the self fields. The scheme conserves energy, not momentum: the columns
    // show the momentum error.
    Vector3R particle_momentum(0, 0, 0);
    for (const Species::value_type& entry : species)
        for (int cell = 0; cell < entry.second->size(); ++cell)
            for (const Particle& p : (*entry.second)(cell))
                particle_momentum += (entry.second->mass() * entry.second->mpw()) * p.velocity;

    const Vector3R momentum_field = field_momentum(fieldEn, fieldBn);
    const char* axis_name[3] = {"X", "Y", "Z"};
    for (int d = 0; d < 3; ++d) {
        diag.addValue(std::string("momentumParticles") + axis_name[d], particle_momentum[d]);
        diag.addValue(std::string("momentumField") + axis_name[d], momentum_field[d]);
        diag.addValue(std::string("momentumTotal") + axis_name[d], particle_momentum[d] + momentum_field[d]);
    }

    write_diagnostics(
        timestep, diag,
        {domain, species, fieldEn, fieldBn, fieldE_external, fieldBInit, bc_handler, diagnostic_density_shape()},
        outputs_);
}

void SimulationEccapfim::finalize() {
    RECORD_TIMER;
    for (std::unique_ptr<IDiagnosticOutput>& output : outputs_) output->finalize();
    Simulation::finalize();
}
