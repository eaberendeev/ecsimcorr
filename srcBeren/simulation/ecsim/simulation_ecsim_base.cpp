// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_base.h"

#include <algorithm>
#include <iostream>

#include "config/field_config.h"
#include "config/json_settings.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/DiagnosticMeasurements.h"
#include "diagnostics/EnergyMeasurements.h"
#include "diagnostics/OutputFactory.h"
#include "fields/Damping.h"
#include "fields/solverSLE.h"
#include "io/recovery.h"
#include "runtime/log_macros.h"
#include "runtime/profiler.h"

#include "cuda_options.h"

#ifdef BEREN_ENABLE_CUDA
#include "cuda_field_solver.h"
#include "cuda_particle_push.h"
#include "cuda_point_stencil_host.h"
#include "cuda_resident.h"
#include "simulation/ecsim/response/cuda_response.h"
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
#endif
}   // namespace

SimulationEcsimBase::SimulationEcsimBase(const nlohmann::json& system_config, const nlohmann::json& particles_config,
                                         int argc, char** argv)
    : Simulation(system_config, particles_config, argc, argv) {
}

bool SimulationEcsimBase::resident_step([[maybe_unused]] bool correction) {
    if (!uses_resident_cuda())
        return false;
#ifdef BEREN_ENABLE_CUDA
    RECORD_TIMER;
    if (!resident_state_) {
        for (int axis = 0; axis < 3; ++axis)
            if (!bc_handler.is_periodic(axis))
                throw std::invalid_argument("Resident CUDA requires periodic boundaries on all axes");
        for (const nlohmann::json& condition : system_config.at("Boundary_conditions"))
            if (condition.size() != 1 || !condition.contains("periodic"))
                throw std::invalid_argument("Resident CUDA currently supports periodic boundary conditions only");
        if (domain.geom.use_cylinder || collision_manager.enabled())
            throw std::invalid_argument("Resident CUDA currently requires rectangular geometry without collisions");
#if defined(SET_PARTICLE_IDS) || defined(PARTICLE_MASS) || defined(PARTICLE_MPW)
        throw std::invalid_argument("Resident CUDA currently supports the default particle layout");
#endif
        if (field_system.unknowns() == 0 ||
            std::find(field_system.unknown_index.begin(), field_system.unknown_index.end(), -1) !=
                field_system.unknown_index.end())
            throw std::invalid_argument("Resident CUDA requires electric unknowns at every periodic node");

        field_system.cover_cells(std::vector<char>(domain.total_size(), 1));
        const MaxwellStencils stencils = assemble_maxwell_stencils(domain, bc_handler);
        std::vector<ecsim_cuda::ResidentSpeciesInput> input_species;
        resident_species_.clear();
        for (const Species::value_type& entry : species) {
            ParticlesArray& sp = *entry.second;
            resident_species_.push_back(&sp);
            ecsim_cuda::ResidentSpeciesInput input{sp.charge(), sp.mass(), sp.mpw(), {}};
            for (int i = 0; i < sp.size(); ++i)
                for (const Particle& particle : sp(i))
                    input.particles.push_back({particle.coord, particle.velocity});
            input_species.push_back(std::move(input));
        }
        const std::vector<int>& positions = field_system.predictor_fixed_positions();
        const std::vector<double>& values = field_system.predictor_fixed_values();
        Field3d damping;
        if (damping_parameters_.type != DampingType::None) {
            damping.resize(domain.size(), 3);
            damping.data().setOnes();
            Field3d magnetic_damping = damping;
            damping_fields(damping, magnetic_damping, domain, damping_parameters_);
        }
        const ecsim_cuda::ResidentGrid grid{ecsim_cuda::vector_field_strides(domain.grid), domain.cell_size(),
                                            domain.geom.box_min, domain.geom.box_max, fieldE.capacity()};
        const ecsim_cuda::ResidentInput input{
            domain.num_cells(), grid, dt_, envOptions::useMixedPrecision(), host_csr(stencils.curlE),
            host_csr(stencils.curlB), host_csr(field_system.M), host_csr(field_system.IM), host_csr(field_system.L),
            field_system.unknown_index.data(), field_system.storage_index.data(), positions.data(), values.data(),
            static_cast<int>(positions.size()), fieldE.data().data(), fieldB.data().data(),
            fieldE_external.data().data(), fieldBInit.data().data(),
            damping_parameters_.type == DampingType::None ? nullptr : damping.data().data()};
        resident_state_ = std::make_shared<ecsim_cuda::ResidentState>(input, input_species);
    }

    if (damping_parameters_.type != DampingType::None)
        dampingEnergy_ = resident_state_->apply_damping(fieldE.data().data(), fieldB.data().data());
    resident_state_->step(correction);
    // Keep a host snapshot for the existing diagnostics and restart formats.
    // Neither the fields nor the particles are uploaded from these snapshots.
    resident_state_->download_fields(fieldEn.data().data(), fieldBn.data().data(), fieldEp.data().data(),
                                      fieldJp.data().data(), correction ? nullptr : field_system.L.valuePtr());
    std::vector<ecsim_cuda::ResidentParticle> snapshot;
    for (int i = 0; i < std::ssize(resident_species_); ++i) {
        ParticlesArray& sp = *resident_species_[i];
        snapshot.resize(sp.get_total_num_of_particles());
        resident_state_->download_species(i, snapshot.data(),
                                          correction && !sp.is_neutral() ? sp.currentOnGrid.data().data() : nullptr);
        for (int cell = 0; cell < sp.size(); ++cell)
            sp(cell).clear();
        for (const ecsim_cuda::ResidentParticle& particle : snapshot)
            sp.add_particle(Particle(particle.position, particle.velocity));
    }
    return true;
#else
    throw std::invalid_argument("BEREN_ECSIM_RESIDENT requires a build with ENABLE_CUDA=ON");
#endif
}

void SimulationEcsimBase::assembleLmat2(double dt) {
    RECORD_TIMER;
    occupied_cells_.assign(domain.total_size(), 0);
    for (const Species::value_type& entry : species)
        if (!entry.second->is_neutral())
            ecsim_response::mark_occupied_cells(*entry.second, occupied_cells_);
    const bool changed_pattern = field_system.cover_cells(occupied_cells_);
    field_system.clear_response();
    if (ecsim_response::uses_cuda_response()) {
        if (changed_pattern) {
            cuda_predictor_.reset();
            cuda_response_.reset();
        }
        std::vector<const ParticlesArray*> charged_particles;
        charged_particles.reserve(charged_species.size());
        for (const Species::value_type& entry : species)
            if (!entry.second->is_neutral())
                charged_particles.push_back(entry.second.get());
        ecsim_response::accumulate_cuda(charged_particles, fieldBFull, domain, dt, field_system.unknown_index,
                                        field_system.L, &fieldJp, &cuda_response_);
        return;
    }
    for (const Species::value_type& entry : species) {
        const ParticlesArray& particlesArray = *entry.second;
        ecsim_response::accumulate_species<SHAPE>(particlesArray, fieldBFull, domain, dt, field_system.unknown_index,
                                                  field_system.response_layout, field_system.L);
    }
}

void SimulationEcsimBase::predict_electric_field(Field3d& Ep, const Field3d& E, const Field3d& E_ex, const Field3d& B,
                                                 Field3d& J) {
    RECORD_TIMER;
    const double dt = dt_;

    // (I-M+L) Ep = E + dt/2 (curlB B - J) - L E_external.
    timer::commonTimer timerRhs("make rhs");
    Field3d storage_rhs = E + 0.5 * dt * (maxwell.curlB * B - J);
    // Ep is overwritten by the solution; until then it holds L E_external on storage.
    field_system.prolong(field_system.L * field_system.restrict(E_ex), Ep);
    storage_rhs -= Ep;
    // Единая Дирихле-маска er0 (mode "solv") в правой части
    impose_dirichlet_rhs(storage_rhs, bc_handler.electric_dirichlet(domain), domain);
    const Field3d rhs = field_system.restrict_rhs(storage_rhs);
    timerRhs.finish();

    Field3d solution = field_system.restrict(E);
    const double err = solve_predictor(rhs, solution);
    field_system.prolong(solution, storage_rhs, Ep);
    LOG_STEP("  solver error = " << err << "\n");
}

double SimulationEcsimBase::solve_predictor(const Field3d& rhs, Field3d& solution) {
#ifdef BEREN_ENABLE_CUDA
    if (cuda_response_ && uses_cuda_field_solver()) {
        RECORD_TIMER;
        if (!cuda_predictor_) {
            Operator response_mask = field_system.L;
            std::fill_n(response_mask.valuePtr(), response_mask.nonZeros(), 1.0);
            bc_handler.apply_to_operator(response_mask, domain, field_system.storage_index);
            std::vector<char> allowed(response_mask.nonZeros());
            for (int i = 0; i < response_mask.nonZeros(); ++i)
                allowed[i] = response_mask.valuePtr()[i] != 0.0;
            const std::vector<int>& positions = field_system.predictor_fixed_positions();
            const std::vector<double>& values = field_system.predictor_fixed_values();
            cuda_response_->configure_predictor(allowed.data(), positions.data(), values.data(),
                                                 std::ssize(positions));
        }
        const ecsim_cuda::DeviceCsr matrix = cuda_response_->predictor(LMAT_VALUE_TOLERANCE);
        if (cuda_predictor_)
            cuda_predictor_->update_device_values();
        else
            cuda_predictor_ = std::make_shared<ecsim_cuda::FieldSolver>(matrix, envOptions::useMixedPrecision());
        return cuda_predictor_->solve(rhs.data().data(), solution.data().data(), SLE_SOLVER_MAX_ITERATIONS,
                                       SLE_SOLVER_TOLERANCE);
    }
#endif
    return solve_field(field_system.predictor_matrix(), rhs, solution);
}

double SimulationEcsimBase::solve_field(const Operator& matrix, const Field3d& rhs, Field3d& solution) const {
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
                                          SLE_SOLVER_TOLERANCE);
        }
        ecsim_cuda::FieldSolver predictor(matrix.rows(), matrix.outerIndexPtr(), matrix.innerIndexPtr(),
                                          matrix.valuePtr(), mixed_precision);
        return predictor.solve(rhs.data().data(), solution.data().data(), SLE_SOLVER_MAX_ITERATIONS,
                               SLE_SOLVER_TOLERANCE);
    }
#endif
    return solve_linear_system<BicgstabSolver<Field3d>>(matrix, rhs, solution, solution);
}

bool SimulationEcsimBase::push_velocities_on_gpu([[maybe_unused]] ParticlesArray& particles,
                                                 [[maybe_unused]] const Field3d& electric,
                                                 [[maybe_unused]] const Field3d& magnetic,
                                                 [[maybe_unused]] double* predictor_power) const {
    [[maybe_unused]] const static bool enabled = ecsim_cuda::stage_enabled("BEREN_CUDA_PARTICLE_PUSH");
#ifdef BEREN_ENABLE_CUDA
    if (enabled) {
        const double power = ecsim_cuda::push_velocities(particles, electric, magnetic, dt_, predictor_power != nullptr);
        if (predictor_power != nullptr)
            *predictor_power += power;
        return true;
    }
#endif
    return false;
}

void SimulationEcsimBase::init_fields() {
    RECORD_TIMER;
    cuda_corrector_.reset();
    cuda_predictor_.reset();
    cuda_response_.reset();
    resident_state_.reset();
    resident_species_.clear();
    damping_parameters_ = damping_parameters_from_config(system_config);
    {
        MaxwellStencils stencils = assemble_maxwell_stencils(domain, bc_handler);
        field_system.init(stencils, domain, dt_, bc_handler);
        maxwell.init(std::move(stencils));
    }
    fieldJp.resize(domain.size(), 3);

    fieldE.resize(domain.size(), 3);
    fieldEn.resize(domain.size(), 3);
    fieldEp.resize(domain.size(), 3);
    fieldB.resize(domain.size(), 3);
    fieldBn.resize(domain.size(), 3);
    fieldBInit.resize(domain.size(), 3);
    fieldBFull.resize(domain.size(), 3);
    fieldE_external.resize(domain.size(), 3);

    fieldJp.setZero();

    fieldE.setZero();
    fieldB.setZero();

    if (get_checked<int>(system_config, "StartFromTime") > 0) {
        read_fields_from_recovery(fieldE, fieldB);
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
        sp.begin_step();
        std::vector<Particle> injected;
        sp.step_state.injection_energy =
            inject_particles_step(sp, particle_sources.at(sp.name()).injection, timestep, domain, dt,
                                  system_config.value("co_locate_species", true), resident_state_ ? &injected : nullptr);
#ifdef BEREN_ENABLE_CUDA
        if (!injected.empty()) {
            const std::vector<ParticlesArray*>::const_iterator entry =
                std::find(resident_species_.cbegin(), resident_species_.cend(), &sp);
            assert(entry != resident_species_.cend());
            const int index = static_cast<int>(entry - resident_species_.cbegin());
            std::vector<ecsim_cuda::ResidentParticle> upload;
            upload.reserve(injected.size());
            for (const Particle& particle : injected)
                upload.push_back({particle.coord, particle.velocity});
            resident_state_->append_particles(index, upload);
        }
#endif
    }

    dampingEnergy_ = uses_resident_cuda() ? 0.0 : damping_fields(fieldEn, fieldBn, domain, damping_parameters_);
    fieldE = fieldEn;
    fieldB = fieldBn;
    fieldJp.setZero();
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

    prepare_diagnostic_currents();
    diagnostic_values(*diagnostic_ptr_);
    write_diagnostics(
        timestep, *diagnostic_ptr_,
        {domain, species, fieldEn, fieldBn, fieldE_external, fieldBInit, bc_handler, diagnostic_density_shape()},
        outputs_);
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
    for (const auto& output : outputs_)
        if (output->checks_charge_continuity(timestep))
            return true;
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
