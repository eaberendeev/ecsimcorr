// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_base.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <map>

#include "config/field_config.h"
#include "config/json_settings.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/DiagnosticMeasurements.h"
#include "diagnostics/EnergyMeasurements.h"
#include "diagnostics/OutputFactory.h"
#include "fields/Damping.h"
#include "fields/solverSLE.h"
#include "io/recovery.h"
#include "particles/particle_path.h"
#include "runtime/log_macros.h"
#include "runtime/profiler.h"
#include "simulation/ecsim/cuda/cuda_options.h"

#ifdef BEREN_ENABLE_CUDA
#include "simulation/ecsim/cuda/cuda_field_solver.h"
#include "simulation/ecsim/cuda/cuda_particle_push.h"
#include "simulation/ecsim/cuda/cuda_point_stencil_host.h"
#include "simulation/ecsim/cuda/cuda_resident.h"
#include "simulation/ecsim/cuda/cuda_response.h"
#endif

namespace {
bool uses_cuda_field_solver() {
    const static bool enabled = ecsim_cuda::stage_enabled("BEREN_CUDA_FIELD_SOLVER");
    return enabled;
}

bool uses_resident_cuda() {
    const static bool enabled = envOptions::getenvParsed<bool>("BEREN_ECSIM_RESIDENT", false);
    return enabled;
}

#ifdef BEREN_ENABLE_CUDA
ecsim_cuda::HostCsr host_csr(const Operator& matrix) {
    return {static_cast<int>(matrix.rows()), matrix.outerIndexPtr(), matrix.innerIndexPtr(), matrix.valuePtr()};
}

std::vector<ecsim_cuda::ResidentWall> resident_walls(const BoundaryConditionHandler& boundaries) {
    std::vector<ecsim_cuda::ResidentWall> walls;
    for (const ParticleBoundaryCondition* condition : boundaries.particle_wall_conditions()) {
        const ElectronReflectionCondition* reflector = dynamic_cast<const ElectronReflectionCondition*>(condition);
        std::vector<Face> faces;
        condition->collect_removing_faces(faces);
        for (Face face : faces) {
            const int axis = static_cast<int>(face) / 2;
            if (face != Face::CYLINDER && (axis >= 3 || boundaries.is_periodic(axis))) {
                throw std::invalid_argument("Resident CUDA needs a nonperiodic axis for each planar wall");
            }
            if (reflector != nullptr && axis != 2) {
                throw std::invalid_argument("Resident CUDA electron reflection supports the Z faces only");
            }
            walls.push_back({face, reflector != nullptr, reflector != nullptr ? reflector->reflection_radius() : 0.0,
                             reflector != nullptr ? reflector->reflection_energy_threshold() : 0.0});
        }
    }
    return walls;
}
#endif
}   // namespace

SimulationEcsimBase::SimulationEcsimBase(const nlohmann::json& system_config, const nlohmann::json& particles_config,
                                         int argc, char** argv, ResidentParticleSnapshots snapshots)
    : Simulation(system_config, particles_config, argc, argv), particle_snapshots_(snapshots) {
}

bool SimulationEcsimBase::resident_step([[maybe_unused]] bool correction, [[maybe_unused]] int corrector_passes,
                                        [[maybe_unused]] ChargeContinuityResidual* continuity,
                                        [[maybe_unused]] double response_tolerance, [[maybe_unused]] double* wall_work,
                                        [[maybe_unused]] bool quadratic_predictor) {
    if (!uses_resident_cuda()) {
        return false;
    }
#ifdef BEREN_ENABLE_CUDA
    RECORD_TIMER;
    if (continuity != nullptr && diagnostic_density_shape() != ShapeType::Quadratic) {
        throw std::invalid_argument("Resident CUDA charge continuity deposits the quadratic shape only");
    }
    if (!resident_state_) {
        if (system_config.contains("Boundary_conditions")) {
            for (const nlohmann::json& condition : system_config.at("Boundary_conditions")) {
                if (condition.contains("second_emission")) {
                    throw std::invalid_argument("Resident CUDA does not yet support secondary emission");
                }
            }
        }
        if (collision_manager.enabled()) {
            throw std::invalid_argument("Resident CUDA currently requires collisions to be disabled");
        }
        if (domain.geom.use_cylinder && (bc_handler.is_periodic(0) || bc_handler.is_periodic(1))) {
            throw std::invalid_argument("Resident CUDA cylinder requires nonperiodic transverse axes");
        }
#if defined(SET_PARTICLE_IDS) || defined(PARTICLE_MASS) || defined(PARTICLE_MPW)
        throw std::invalid_argument("Resident CUDA currently supports the default particle layout");
#endif
        if (field_system.unknowns() == 0) {
            throw std::invalid_argument("Resident CUDA requires at least one electric field unknown");
        }
        std::vector<ecsim_cuda::ResidentWall> walls = resident_walls(bc_handler);

        Array3D<int8_t> all_cells(domain.size());
        for (int cell = 0; cell < all_cells.capacity(); ++cell) {
            all_cells(cell) = 1;
        }
        field_system.cover_cells(all_cells);
        const MaxwellStencils stencils = assemble_maxwell_stencils(domain, bc_handler);
        std::vector<ecsim_cuda::ResidentSpeciesInput> input_species;
        resident_species_.clear();
        for (const Species::value_type& entry : species) {
            ParticlesArray& sp = *entry.second;
            resident_species_.push_back(&sp);
            ecsim_cuda::ResidentSpeciesInput input{sp.charge(),     sp.mass(), sp.mpw(), sp.name() == "Electrons",
                                                   sp.is_neutral(), {}};
            for (int i = 0; i < sp.size(); ++i) {
                for (const Particle& particle : sp(i)) {
                    input.particles.push_back({particle.coord, particle.velocity});
                }
            }
            input_species.push_back(std::move(input));
        }
        const int* positions = field_system.predictor_fixed_positions();
        const double* values = field_system.predictor_fixed_values();
        Field3d damping;
        if (damping_parameters_.type != DampingType::None) {
            damping.resize(domain.size(), 3);
            damping.data().setOnes();
            Field3d magnetic_damping = damping;
            damping_fields(damping, magnetic_damping, domain, damping_parameters_);
        }
        Field3d electric_scale(domain.size(), 3), electric_offset(domain.size(), 3);
        Field3d magnetic_scale(domain.size(), 3), current_scale(domain.size(), 3);
        Field3d density_scale(domain.size(), 1);
        electric_offset.setZero();
        electric_scale.data().setOnes();
        magnetic_scale.data().setOnes();
        current_scale.data().setOnes();
        density_scale.data().setOnes();
        bc_handler.apply_to_fields(electric_offset, FieldType::ELECTRIC, domain);
        bc_handler.apply_to_fields(electric_scale, FieldType::ELECTRIC, domain);
        bc_handler.apply_to_fields(magnetic_scale, FieldType::MAGNETIC, domain);
        bc_handler.apply_to_fields(current_scale, FieldType::CURRENT, domain);
        bc_handler.apply_to_fields(density_scale, FieldType::DENSITY, domain);
        for (int i = 0; i < fieldE.capacity(); ++i) {
            electric_scale[i] = electric_scale[i] != electric_offset[i];
            current_scale[i] = current_scale[i] != 0.0;
        }
        for (int i = 0; i < density_scale.capacity(); ++i) {
            density_scale[i] = density_scale[i] != 0.0;
        }
        Operator mask = field_system.L;
        std::fill_n(mask.valuePtr(), mask.nonZeros(), 1.0);
        bc_handler.apply_to_operator(mask, domain, field_system.storage_index);
        std::vector<char> response_mask(mask.nonZeros());
        for (int i = 0; i < mask.nonZeros(); ++i) {
            response_mask[i] = mask.valuePtr()[i] != 0.0;
        }
        std::map<int, double> dirichlet;
        for (const ElectricDirichletEntry& entry : bc_handler.electric_dirichlet(domain)) {
            dirichlet[entry.row] = entry.value;
        }
        std::vector<int> dirichlet_rows;
        std::vector<double> dirichlet_values;
        for (const std::pair<const int, double>& entry : dirichlet) {
            dirichlet_rows.push_back(entry.first);
            dirichlet_values.push_back(entry.second);
        }
        Vector3I periods;
        Vector3R reflection_center;
        Vector3R exact_inverse_cell_size;
        const bool exact_scaling = envOptions::getenvParsed<bool>("BEREN_CUDA_EXACT_CELL_SCALING", true);
        for (int axis = 0; axis < 3; ++axis) {
            periods[axis] = bc_handler.is_periodic(axis) ? domain.num_cells(axis) : 0;
            reflection_center[axis] = 0.5 * domain.num_cells(axis) * domain.cell_size()[axis];
            if (exact_scaling) {
                int exponent = 0;
                const double spacing = domain.cell_size()[axis];
                if (std::frexp(spacing, &exponent) == 0.5) {
                    const double reciprocal = std::ldexp(1.0, 1 - exponent);
                    if (std::isnormal(reciprocal)) {
                        exact_inverse_cell_size[axis] = reciprocal;
                    }
                }
            }
        }
        const IndexRange active_range = bc_handler.active_range(domain.grid);
        const ecsim_cuda::ResidentGrid grid{ecsim_cuda::vector_field_strides(domain.grid),
                                            domain.size(),
                                            domain.cell_size(),
                                            exact_inverse_cell_size,
                                            domain.geom.box_min,
                                            domain.geom.box_max,
                                            reflection_center,
                                            fieldE.capacity(),
                                            domain.geom.cyl_center,
                                            domain.geom.cyl_radius,
                                            domain.geom.use_cylinder,
                                            active_range.start,
                                            active_range.end};
        std::vector<unsigned char> cylinder_nodes;
        if (domain.geom.use_cylinder) {
            const Vector3I size = domain.size();
            cylinder_nodes.resize(std::size_t(size.x()) * size.y());
            for (int i = 0; i < size.x(); ++i) {
                for (int j = 0; j < size.y(); ++j) {
                    cylinder_nodes[std::size_t(i) * size.y() + j] =
                        node_inside_cylinder_field(domain, i - GHOST_CELLS, j - GHOST_CELLS, 0);
                }
            }
        }
        const std::vector<int> storage_owners = EcsimFieldSystem::periodic_storage_owners(domain, bc_handler);
        const ecsim_cuda::ResidentBoundaryFields boundary{
            storage_owners.data(),         electric_scale.data().data(),
            electric_offset.data().data(), magnetic_scale.data().data(),
            current_scale.data().data(),   density_scale.data().data(),
            fieldE0.data().data(),         dirichlet_rows.data(),
            dirichlet_values.data(),       static_cast<int>(dirichlet_rows.size()),
            response_mask.data(),          host_csr(field_system.fixed_columns())};
        const ecsim_response::cuda::RegularPositions response_positions =
            ecsim_response::cuda::regular_response_positions(field_system.response_layout.position.data());
        const std::array<bool, 3> periodic{periods[0] != 0, periods[1] != 0, periods[2] != 0};
        const ecsim_response::cuda::HostResponseSlots response_slots =
            ecsim_response::cuda::response_slots(field_system.L, domain, periodic, field_system.unknown_index,
                                                 field_system.storage_index, field_system.response_layout.regular);
        const bool use_csr = envOptions::getenvParsed<bool>("BEREN_CUDA_RESIDENT_PREDICTOR_CSR", false);
        const ecsim_response::cuda::HostStencilColumns response_columns =
            use_csr ? ecsim_response::cuda::HostStencilColumns{}
                    : ecsim_response::cuda::stencil_columns(field_system.L, domain, field_system.storage_index,
                                                            field_system.response_layout.regular);
        const bool uses_stencil = !response_columns.row_layout.empty();
        const int stencil_rows = uses_stencil
                                     ? (field_system.L.nonZeros() - std::ssize(response_columns.explicit_columns)) /
                                           ecsim_cuda::response_stencil_slots
                                     : 0;
        std::cout << "Resident predictor uses neighbor offsets for " << stencil_rows << " of "
                  << field_system.unknowns() << " rows\n";
        const ecsim_cuda::ResidentInput input{
            periods,
            grid,
            dt_,
            envOptions::useMixedPrecision(),
            response_tolerance,
            stencils.curlE.outerIndexPtr(),
            stencils.curlB.outerIndexPtr(),
            correction ? host_csr(stencils.divE) : ecsim_cuda::HostCsr{},
            host_csr(field_system.IM),
            field_system.L.outerIndexPtr(),
            field_system.L.innerIndexPtr(),
            &response_positions,
            &response_slots,
            &response_columns,
            field_system.unknown_index.data(),
            field_system.storage_index.data(),
            positions,
            values,
            field_system.predictor_fixed_count(),
            fieldE.data().data(),
            fieldB.data().data(),
            fieldE_external.data().data(),
            fieldBInit.data().data(),
            damping_parameters_.type == DampingType::None ? nullptr : damping.data().data(),
            cylinder_nodes.data(),
            boundary,
            std::move(walls)};
        resident_state_ = std::make_shared<ecsim_cuda::ResidentState>(input, input_species);
    }

    const bool lazy_fields = correction && particle_snapshots_ == ResidentParticleSnapshots::OnDemand &&
                             envOptions::getenvParsed<bool>("BEREN_CUDA_LAZY_FIELDS", true);
    resident_fields_lazy_ = lazy_fields;
    if (damping_parameters_.type != DampingType::None) {
        dampingEnergy_ = resident_state_->apply_damping(lazy_fields ? nullptr : fieldE.data().data(),
                                                        lazy_fields ? nullptr : fieldB.data().data());
    }
    ecsim_cuda::ResidentContinuity norms;
    filtered_current_power_ = resident_state_->step(correction, corrector_passes,
                                                    continuity != nullptr ? &norms : nullptr, quadratic_predictor);
    if (continuity != nullptr) {
        *continuity = {norms.l2, norms.linf};
    }
    if (wall_work != nullptr) {
        *wall_work = resident_state_->wall_work();
    }
    const ecsim_cuda::ResidentFieldEnergies fe = resident_state_->field_energies();
    resident_field_energies_ = {fe.energy_e_old,  fe.energy_b_old,   fe.energy_e,     fe.energy_b,
                                fe.energy_b_full, fe.external_power, fe.current_power};
    has_resident_field_energies_ = correction;
    resident_fields_current_ = !lazy_fields;
    if (!lazy_fields) {
        resident_state_->download_fields(fieldEn.data().data(), fieldBn.data().data(),
                                         correction ? nullptr : fieldEp.data().data(),
                                         correction ? nullptr : fieldJp.data().data());
    }
    for (int i = 0; i < std::ssize(resident_species_); ++i) {
        ParticlesArray& sp = *resident_species_[i];
        resident_moments_[sp.name()] = {resident_state_->kinetic_components(i), resident_state_->particle_count(i)};
        if (!lazy_fields && (correction ? !sp.is_neutral() : sp.charge() != 0.0)) {
            resident_state_->download_current(i, sp.currentOnGrid.data().data());
        }
        const ecsim_cuda::ResidentWallEvents events = resident_state_->wall_events(i);
        for (Face face : ALL_FACES) {
            const int direction = static_cast<int>(face);
            if (events.lost[direction] != 0 || events.reflected[direction] != 0) {
                BoundaryStepEvents& wall = sp.step_state.boundary[face];
                wall.lost_energy += events.lost_energy[direction];
                wall.lost_count += events.lost[direction];
                wall.reflected_count += events.reflected[direction];
            }
        }
    }
    if (particle_snapshots_ == ResidentParticleSnapshots::EveryStep) {
        synchronize_resident_particles();
    }
    return true;
#else
    throw std::invalid_argument("BEREN_ECSIM_RESIDENT requires a build with ENABLE_CUDA=ON");
#endif
}

void SimulationEcsimBase::synchronize_resident_particles() {
#ifdef BEREN_ENABLE_CUDA
    RECORD_TIMER;
    std::vector<ecsim_cuda::ResidentParticle> snapshot;
    for (int i = 0; i < std::ssize(resident_species_); ++i) {
        ParticlesArray& sp = *resident_species_[i];
        snapshot.resize(resident_state_->particle_count(i));
        resident_state_->download_particles(i, snapshot.data());
        for (int cell = 0; cell < sp.size(); ++cell) {
            sp(cell).clear();
        }
        for (const ecsim_cuda::ResidentParticle& particle : snapshot) {
            sp.add_particle(Particle(particle.position, particle.velocity));
        }
    }
#endif
}

void SimulationEcsimBase::synchronize_resident_fields() {
#ifdef BEREN_ENABLE_CUDA
    if (!resident_state_ || resident_fields_current_) {
        return;
    }
    RECORD_TIMER;
    resident_state_->download_fields(fieldEn.data().data(), fieldBn.data().data(), nullptr, nullptr);
    for (int i = 0; i < std::ssize(resident_species_); ++i) {
        ParticlesArray& sp = *resident_species_[i];
        if (!sp.is_neutral()) {
            resident_state_->download_current(i, sp.currentOnGrid.data().data());
        }
    }
    resident_fields_current_ = true;
#endif
}

void SimulationEcsimBase::synchronize_resident_field_planes([[maybe_unused]] const SliceIndices& planes) {
#ifdef BEREN_ENABLE_CUDA
    if (!resident_state_ || resident_fields_current_) {
        return;
    }
    RECORD_TIMER;
    std::vector<int> axes, positions;
    for (int axis = 0; axis < 3; ++axis) {
        for (int pos : planes[axis]) {
            axes.push_back(axis);
            positions.push_back(pos);
        }
    }
    std::vector<double*> currents(resident_species_.size(), nullptr);
    for (int i = 0; i < std::ssize(resident_species_); ++i) {
        if (!resident_species_[i]->is_neutral()) {
            currents[i] = resident_species_[i]->currentOnGrid.data().data();
        }
    }
    resident_state_->download_field_planes(axes, positions, fieldEn.data().data(), fieldBn.data().data(), currents);
#endif
}

const std::map<std::string, ParticleMoments>* SimulationEcsimBase::resident_moments() const {
    return resident_state_ ? &resident_moments_ : nullptr;
}

const DeviceFieldEnergies* SimulationEcsimBase::resident_field_energies() const {
    return resident_state_ && has_resident_field_energies_ ? &resident_field_energies_ : nullptr;
}

bool SimulationEcsimBase::resident_fields_lazy() const {
    return resident_state_ && resident_fields_lazy_;
}

bool SimulationEcsimBase::download_resident_energy_response([[maybe_unused]] Field3d& response) const {
#ifdef BEREN_ENABLE_CUDA
    if (resident_state_) {
        resident_state_->download_energy_response(response.data().data());
        return true;
    }
#endif
    return false;
}

void SimulationEcsimBase::assembleLmat2(double dt) {
    RECORD_TIMER;
    if (occupied_cells_.size() != domain.size()) {
        occupied_cells_.resize(domain.size());
    }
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
    const bool changed_pattern = field_system.cover_cells(occupied_cells_);
    field_system.zero_response();
    if (ecsim_response::uses_cuda_response()) {
        if (changed_pattern) {
            cuda_predictor_.reset();
            cuda_response_.reset();
        }
        std::vector<const ParticlesArray*> charged_particles;
        charged_particles.reserve(charged_species.size());
        for (const Species::value_type& entry : species) {
            if (!entry.second->is_neutral()) {
                charged_particles.push_back(entry.second.get());
            }
        }
        ecsim_response::accumulate_cuda(charged_particles, fieldBFull, domain, dt, field_system.unknown_index,
                                        field_system.L, &fieldJp, &cuda_response_);
        return;
    }
    ecsim_response::accumulate_species<SHAPE>(species, fieldBFull, domain, dt, field_system.unknown_index,
                                              field_system.response_layout, field_system.L, &fieldJp);
}

const Operator& SimulationEcsimBase::predict_electric_field(Field3d& Ep, const Field3d& E, const Field3d& E_ex,
                                                            const Field3d& B, Field3d& J, double tolerance) {
    RECORD_TIMER;
    const double dt = dt_;

    // (I-M+L) Ep = E + dt/2 (curlB B - J) - L E_external.
    timer::commonTimer timerRhs("make rhs");
    Field3d storage_rhs = E + 0.5 * dt * (maxwell.curlB * B - J);
    // Ep is overwritten by the solution; until then it holds L E_external on storage.
    // With smoothing the particles see S E', so their response to E_external is S L E_external.
    Field3d external_response = field_system.L * field_system.restrict(E_ex);
    smoothing_.apply(external_response);
    field_system.prolong(external_response, Ep);
    storage_rhs -= Ep;
    const Field3d rhs = restrict_field_rhs(storage_rhs);
    timerRhs.finish();

    Field3d solution = field_system.restrict(E);
    const double err = smoothing_.active() ? solve_smoothed_predictor(rhs, solution, tolerance)
                                           : solve_predictor(rhs, solution, tolerance);
    field_system.prolong(solution, storage_rhs, Ep);
    LOG_STEP("  solver error = " << err << "\n");
    return field_system.prepared_predictor_matrix();
}

// (I-M + S L S) x = rhs: the response to the smoothed field of the particles, deposited through S.
double SimulationEcsimBase::solve_smoothed_predictor(const Field3d& rhs, Field3d& solution, double tolerance) const {
    RECORD_TIMER;
    Field3d smoothed(field_system.unknowns()), response(field_system.unknowns());
    const std::function<void(const Field3d&, Field3d&)> apply = [&](const Field3d& x, Field3d& y) {
        smoothed = x;
        smoothing_.apply(smoothed);
        response.data() = field_system.L * smoothed.data();
        smoothing_.apply(response);
        y.data() = field_system.IM * x.data();
        y.data() += response.data();
    };
    const Field3d guess = solution;
    return solve_linear_operator(apply, rhs, solution, guess, tolerance);
}

Field3d SimulationEcsimBase::smoothed_field(const Field3d& field) const {
    Field3d out = field;
    smoothing_.apply_storage(out);
    return out;
}

double SimulationEcsimBase::solve_predictor(const Field3d& rhs, Field3d& solution, double tolerance) {
#ifdef BEREN_ENABLE_CUDA
    if (cuda_response_ && uses_cuda_field_solver()) {
        RECORD_TIMER;
        if (!cuda_predictor_) {
            Operator response_mask = field_system.L;
            std::fill_n(response_mask.valuePtr(), response_mask.nonZeros(), 1.0);
            bc_handler.apply_to_operator(response_mask, domain, field_system.storage_index);
            std::vector<char> allowed(response_mask.nonZeros());
            for (int i = 0; i < response_mask.nonZeros(); ++i) {
                allowed[i] = response_mask.valuePtr()[i] != 0.0;
            }
            const int* positions = field_system.predictor_fixed_positions();
            const double* values = field_system.predictor_fixed_values();
            cuda_response_->configure_predictor(allowed.data(), positions, values,
                                                field_system.predictor_fixed_count());
        }
        const ecsim_cuda::DeviceCsr matrix = cuda_response_->predictor(LMAT_VALUE_TOLERANCE);
        if (cuda_predictor_) {
            cuda_predictor_->update_device_values();
        } else {
            cuda_predictor_ = std::make_shared<ecsim_cuda::FieldSolver>(matrix, envOptions::useMixedPrecision());
        }
        return cuda_predictor_->solve(rhs.data().data(), solution.data().data(), SLE_SOLVER_MAX_ITERATIONS, tolerance);
    }
#endif
    return solve_field(field_system.predictor_matrix(), rhs, solution, tolerance);
}

double SimulationEcsimBase::solve_field(const Operator& matrix, const Field3d& rhs, Field3d& solution,
                                        double tolerance) const {
    [[maybe_unused]] const bool use_cuda = uses_cuda_field_solver();
#ifdef BEREN_ENABLE_CUDA
    if (use_cuda) {
        RECORD_TIMER;
        const bool mixed_precision = envOptions::useMixedPrecision();
        if (&matrix == &field_system.IM) {
            if (!cuda_corrector_) {
                cuda_corrector_ = std::make_shared<ecsim_cuda::FieldSolver>(
                    matrix.rows(), matrix.outerIndexPtr(), matrix.innerIndexPtr(), matrix.valuePtr(), mixed_precision);
            }
            return cuda_corrector_->solve(rhs.data().data(), solution.data().data(), SLE_SOLVER_MAX_ITERATIONS,
                                          tolerance);
        }
        ecsim_cuda::FieldSolver predictor(matrix.rows(), matrix.outerIndexPtr(), matrix.innerIndexPtr(),
                                          matrix.valuePtr(), mixed_precision);
        return predictor.solve(rhs.data().data(), solution.data().data(), SLE_SOLVER_MAX_ITERATIONS, tolerance);
    }
#endif
    return solve_linear_system<BicgstabSolver<Field3d>>(matrix, rhs, solution, solution, tolerance);
}

bool SimulationEcsimBase::push_velocities_on_gpu([[maybe_unused]] ParticlesArray& particles,
                                                 [[maybe_unused]] const Field3d& electric,
                                                 [[maybe_unused]] const Field3d& magnetic,
                                                 [[maybe_unused]] bool compatible_electric,
                                                 [[maybe_unused]] double* predictor_power) const {
    [[maybe_unused]] const static bool enabled = ecsim_cuda::stage_enabled("BEREN_CUDA_PARTICLE_PUSH");
#ifdef BEREN_ENABLE_CUDA
    if (enabled) {
        const double power = ecsim_cuda::push_velocities(particles, electric, magnetic, dt_, predictor_power != nullptr,
                                                         compatible_electric);
        if (predictor_power != nullptr) {
            *predictor_power += power;
        }
        return true;
    }
#endif
    return false;
}

// "FieldSmoothing": {"passes": n, "center": c}: see FieldSmoothing. Components that the
// field boundaries prescribe take no part.
void SimulationEcsimBase::init_smoothing() {
    const nlohmann::json config = system_config.value("FieldSmoothing", nlohmann::json::object());
    const int passes = config.value("passes", 0);
    const double center = config.value("center", 0.5);
    if (passes > 0 && system_config.value("Scheme", std::string()) != "ecsim_corr") {
        throw std::invalid_argument("FieldSmoothing is implemented for ecsim_corr only");
    }
    if (passes > 0 && ecsim_cuda::any_stage_enabled()) {
        throw std::invalid_argument("FieldSmoothing is not implemented for the CUDA backends yet");
    }
    Field3d scale(domain.size(), 3), offset(domain.size(), 3);
    scale.data().setOnes();
    offset.setZero();
    bc_handler.apply_to_fields(scale, FieldType::ELECTRIC, domain);
    bc_handler.apply_to_fields(offset, FieldType::ELECTRIC, domain);
    Field3d active(domain.size(), 3);
    for (int i = 0; i < active.capacity(); ++i) {
        active[i] = scale[i] != offset[i] ? 1.0 : 0.0;
    }
    smoothing_.init(field_system, domain, active, passes, center);
}

Field3d SimulationEcsimBase::restrict_field_rhs(Field3d& storage_rhs) const {
    // Единая Дирихле-маска er0 (mode "solv") в правой части
    impose_dirichlet_rhs(storage_rhs, bc_handler.electric_dirichlet(domain), domain);
    return field_system.restrict_rhs(storage_rhs);
}

void SimulationEcsimBase::init_fields() {
    RECORD_TIMER;
    cuda_corrector_.reset();
    cuda_predictor_.reset();
    cuda_response_.reset();
    resident_state_.reset();
    resident_species_.clear();
    resident_moments_.clear();
    has_resident_field_energies_ = false;
    resident_fields_lazy_ = false;
    resident_fields_current_ = true;
    damping_parameters_ = damping_parameters_from_config(system_config);
    {
        MaxwellStencils stencils = assemble_maxwell_stencils(domain, bc_handler);
        field_system.init(stencils, domain, dt_, bc_handler);
        maxwell.init(std::move(stencils));
    }
    init_smoothing();
    fieldJp.resize(domain.size(), 3);

    fieldE.resize(domain.size(), 3);
    fieldEn.resize(domain.size(), 3);
    fieldEp.resize(domain.size(), 3);
    fieldB.resize(domain.size(), 3);
    fieldBn.resize(domain.size(), 3);
    fieldBInit.resize(domain.size(), 3);
    fieldBFull.resize(domain.size(), 3);
    fieldE_external.resize(domain.size(), 3);

    // Diagnostics may read the predictor and the response field before the first step.
    fieldJp.setZero();
    fieldEp.setZero();
    fieldBFull.setZero();

    fieldE.setZero();
    fieldB.setZero();

    if (get_checked<double>(system_config, "StartFromTime") > 0) {
        read_fields_from_recovery(fieldE, fieldB);
    } else {
        // Self-consistent E^0 and B^0 of a fresh run, e.g. a wave perturbation.
        if (std::unique_ptr<ElectricFieldConfig> config =
                create_electric_field_config(system_config, "InitialFieldE")) {
            config->apply(fieldE, domain);
        }
        if (std::unique_ptr<MagneticFieldConfig> config =
                create_magnetic_field_config(system_config, "InitialFieldB")) {
            config->apply(fieldB, domain);
        }
    }

    bc_handler.init_electric_field(fieldE, domain);

    // fieldEn должен получить уже установленный Дирихле-профиль fieldE
    fieldEn = fieldE;
    fieldBn = fieldB;

    // Поле-шаблон предписанных er0-значений (нули вне кольца) для учёта работы
    fieldE0.resize(domain.size(), 3);
    fieldE0.setZero();
    bc_handler.init_electric_field(fieldE0, domain);

    fieldE_external.setZero();
    if (auto e_cfg = create_electric_field_config(system_config, "ExternalFieldE")) {
        e_cfg->apply(fieldE_external, domain);
        std::cout << "Electric field config: " << fieldE_external.norm() << std::endl;
    }

    fieldBInit.setZero();
    if (auto b_cfg = create_magnetic_field_config(system_config, "ExternalFieldB")) {
        b_cfg->apply(fieldBInit, domain);
    }
}

void SimulationEcsimBase::prepare_step(const int timestep) {
    RECORD_TIMER;
    const double dt = dt_;
    for (const Species::value_type& kv : species) {
        ParticlesArray& sp = *kv.second;
        if (resident_state_) {
            sp.step_state.begin_step(resident_moments_.at(sp.name()).energy());
            if (!resident_fields_lazy_) {
                sp.currentOnGrid.setZero();
            }
        } else {
            sp.begin_step();
        }
        std::vector<Particle> injected;
        const bool append_to_species = !resident_state_ || particle_snapshots_ == ResidentParticleSnapshots::EveryStep;
        sp.step_state.injection_energy = inject_particles_step(
            sp, particle_sources.at(sp.name()).injection, timestep, domain, dt,
            system_config.value("co_locate_species", true), resident_state_ ? &injected : nullptr, append_to_species);
#ifdef BEREN_ENABLE_CUDA
        if (!injected.empty()) {
            const std::vector<ParticlesArray*>::const_iterator entry =
                std::find(resident_species_.cbegin(), resident_species_.cend(), &sp);
            assert(entry != resident_species_.cend());
            const int index = static_cast<int>(entry - resident_species_.cbegin());
            std::vector<ecsim_cuda::ResidentParticle> upload;
            upload.reserve(injected.size());
            for (const Particle& particle : injected) {
                upload.push_back({particle.coord, particle.velocity});
            }
            resident_state_->append_particles(index, upload);
        }
#endif
    }

    dampingEnergy_ = uses_resident_cuda() ? 0.0 : damping_fields(fieldEn, fieldBn, domain, damping_parameters_);
    if (!resident_fields_lazy_) {
        fieldE = fieldEn;
        fieldB = fieldBn;
        fieldJp.setZero();
    }
}

SimulationEcsimBase::~SimulationEcsimBase() = default;

void SimulationEcsimBase::make_diagnostic(const int timestep) {
    RECORD_TIMER;

    if (timestep == 0) {
        timer::commonTimer timerPrepare("zero-step diagnostic");
        fieldEp.setZero();

        for (auto& kv : species) {
            auto& sp = *kv.second;
            sp.currentOnGrid.setZero();
        }
    }

    initialize_diagnostic_outputs();

    if (resident_state_ && resident_fields_lazy_ && !resident_fields_current_) {
        bool need_full_fields = false;
        bool need_planes = false;
        SliceIndices planes{};
        for (const std::unique_ptr<IDiagnosticOutput>& out : outputs_) {
            if (!out->reads_fields(timestep)) {
                continue;
            }
            const SliceIndices* out_planes = out->read_field_planes(timestep);
            if (out_planes == nullptr) {
                need_full_fields = true;
                break;
            }
            include_slice_indices(planes, *out_planes);
            need_planes = true;
        }
        if (need_full_fields) {
            synchronize_resident_fields();
        } else if (need_planes) {
            synchronize_resident_field_planes(planes);
        }
    }

    if (!resident_state_) {
        prepare_diagnostic_currents();
    }
    diagnostic_values(*diagnostic_ptr_);
    std::function<void()> synchronize_particles;
    if (resident_state_ && particle_snapshots_ == ResidentParticleSnapshots::OnDemand) {
        synchronize_particles = std::bind_front(&SimulationEcsimBase::synchronize_resident_particles, this);
    }
    DiagnosticSources sources{domain,          species,    fieldEn,    fieldBn,
                              fieldE_external, fieldBInit, bc_handler, diagnostic_density_shape()};
    // The device deposits the quadratic charge shape; other density shapes use the particle snapshot.
    DeviceParticleMoments device_moments;
#ifdef BEREN_ENABLE_CUDA
    if (resident_state_ && diagnostic_density_shape() == ShapeType::Quadratic) {
        device_moments.density = [this](const std::string& name, Field3d& density) {
            resident_state_->download_density(resident_species_index(name), density.data().data());
        };
        device_moments.second_moments = [this](const std::string& name, const SliceIndices& planes, Field3d& moments) {
            std::vector<int> axes, positions;
            for (int axis = 0; axis < 3; ++axis) {
                for (int position : planes[axis]) {
                    axes.push_back(axis);
                    positions.push_back(position);
                }
            }
            resident_state_->download_second_moments(resident_species_index(name), axes, positions,
                                                     domain.cylindrical_axis(), moments.data().data());
        };
        device_moments.spectrum = [this](const std::string& name) -> EnergySpectrum {
            std::vector<int> counts;
            double minimum = 0.0, maximum = 0.0;
            resident_state_->download_spectrum(resident_species_index(name), counts, minimum, maximum);
            return EnergySpectrum(counts, minimum, maximum);
        };
        sources.device_moments = &device_moments;
    }
#endif
    write_diagnostics(timestep, *diagnostic_ptr_, sources, outputs_, synchronize_particles);
}

int SimulationEcsimBase::resident_species_index(const std::string& name) const {
    for (int i = 0; i < std::ssize(resident_species_); ++i) {
        if (resident_species_[i]->name() == name) {
            return i;
        }
    }
    throw std::invalid_argument("Resident CUDA has no species " + name);
}

void SimulationEcsimBase::initialize_diagnostic_outputs() {
    RECORD_TIMER;
    if (!diagnostic_ptr_) {
        nlohmann::json diagnostic_config =
            system_config.contains("diagnostics") ? system_config["diagnostics"] : nlohmann::json::object();
        outputs_ = OutputFactory::create(diagnostic_config, domain, species, system_config, fieldEn, fieldBn,
                                         fieldE_external, fieldBInit);
        diagnostic_ptr_ = std::make_unique<Diagnostics>(species);
    }
}

bool SimulationEcsimBase::charge_continuity_requested(int timestep) {
    initialize_diagnostic_outputs();
    for (const auto& output : outputs_) {
        if (output->checks_charge_continuity(timestep)) {
            return true;
        }
    }
    return false;
}

void SimulationEcsimBase::finalize() {
    for (auto& out : outputs_) {
        out->finalize();
    }
    Simulation::finalize();
}

EnergyFields SimulationEcsimBase::energy_fields() const {
    return {.E = fieldE,
            .En = fieldEn,
            .Ep = fieldEp,
            .B = fieldB,
            .Bn = fieldBn,
            .B_prescribed = fieldBInit,
            .E_external = fieldE_external,
            .Jp = fieldJp};
}
