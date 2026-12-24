// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_base.h"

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

SimulationEcsimBase::SimulationEcsimBase(const nlohmann::json& system_config, const nlohmann::json& particles_config,
                                         int argc, char** argv)
    : Simulation(system_config, particles_config, argc, argv) {
}

void SimulationEcsimBase::assembleLmat2(double dt, bool distribute) {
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
    field_system.cover_cells(occupied_cells_);
    auto* touched = field_system.zero_response(distribute);
    ecsim_response::accumulate_species<SHAPE>(species, fieldBFull, domain, dt, field_system.unknown_index,
                                              field_system.response_layout, field_system.L, &fieldJp, touched);
    if (distribute) {
        field_system.reduce_response();
    }
    sum_current(fieldJp);
}

// Select the union of blocks with any nonzero contribution. Inactive
// entries already equal zero on all ranks. Fall back for dense currents.
void SimulationEcsimBase::sum_current(Field3d& current) {
    RECORD_TIMER;
    const int n = current.size();
    if (Mpi::num_procs() == 1 || n == 0) {
        return;
    }
    constexpr int width = 64;
    const int blocks = (n - 1) / width + 1;
    double* values = current.data().data();
    current_blocks_.resize(blocks);
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        int any = 0;
        const int first = b * width;
        const int count = std::min(width, n - first);
#pragma omp simd reduction(| : any)
        for (int i = 0; i < count; ++i) {
            any |= values[first + i] != 0.0;
        }
        current_blocks_[b] = any;
    }
    MPI_Allreduce(MPI_IN_PLACE, current_blocks_.data(), blocks, MPI_UNSIGNED_CHAR, MPI_MAX, MPI_COMM_WORLD);
    current_offsets_.resize(blocks);
    int total = 0;
    for (int b = 0; b < blocks; ++b) {
        current_offsets_[b] = total;
        if (current_blocks_[b]) {
            total += std::min(width, n - b * width);
        }
    }
    if (total == 0) {
        return;
    }
    if (total > n / 2) {
        allreduce_fields(current);
        return;
    }
    current_values_.resize(total);
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        if (current_blocks_[b]) {
            std::copy_n(values + b * width, std::min(width, n - b * width),
                        current_values_.data() + current_offsets_[b]);
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, current_values_.data(), total, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        if (current_blocks_[b]) {
            std::copy_n(current_values_.data() + current_offsets_[b], std::min(width, n - b * width),
                        values + b * width);
        }
    }
}

const Operator& SimulationEcsimBase::predict_electric_field(Field3d& Ep, const Field3d& E, const Field3d& E_ex,
                                                            const Field3d& B, Field3d& J) {
    RECORD_TIMER;
    const double dt = dt_;

    // (I-M+L) Ep = E + dt/2 (curlB B - J) - L E_external.
    timer::commonTimer timerRhs("make rhs");
    Field3d curlB = maxwell.curlB * B;
    Field3d storage_rhs = E + 0.5 * dt * (curlB - J);
    // Ep is overwritten by the solution; until then it holds L E_external on storage.
    // Avoid a sparse product and an Allgatherv for an exactly zero field.
    int nonzero = 0;
#pragma omp parallel for schedule(static) reduction(| : nonzero)
    for (int i = 0; i < E_ex.capacity(); ++i) {
        nonzero |= E_ex[i] != 0.0;
    }
    if (!field_system.cuts.empty()) {
        Mpi::allreduce_max(nonzero);
    }
    if (nonzero) {
        field_system.prolong(field_system.apply_response(E_ex), Ep);
        storage_rhs -= Ep;
    }
    const Field3d rhs = restrict_field_rhs(storage_rhs);
    timerRhs.finish();
    const Operator& A = field_system.predictor_matrix();
    Field3d solution = field_system.restrict(E);
    const double err = solve_field_system(A, rhs, solution, field_system.cuts);
    field_system.prolong(solution, storage_rhs, Ep);
    LOG_STEP("  solver error = " << err << "\n");
    return A;
}

Field3d SimulationEcsimBase::restrict_field_rhs(Field3d& storage_rhs) const {
    // Единая Дирихле-маска er0 (mode "solv") в правой части
    impose_dirichlet_rhs(storage_rhs, bc_handler.electric_dirichlet(domain), domain);
    return field_system.restrict_rhs(storage_rhs);
}

void SimulationEcsimBase::init_fields() {
    RECORD_TIMER;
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
    for (auto& kv : species) {
        ParticlesArray& sp = *kv.second;
        sp.begin_step();
        sp.step_state.injection_energy =
            inject_particles_step(sp, particle_sources.at(sp.name()).injection, timestep, domain, dt,
                                  system_config.value("co_locate_species", true));
    }

    dampingEnergy_ = damping_fields(fieldEn, fieldBn, domain, damping_parameters_);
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
