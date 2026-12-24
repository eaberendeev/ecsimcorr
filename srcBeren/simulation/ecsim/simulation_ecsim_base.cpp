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
    field_system.cover_cells(occupied_cells_);
    field_system.zero_response();
    ecsim_response::accumulate_species<SHAPE>(species, fieldBFull, domain, dt, field_system.unknown_index,
                                              field_system.response_layout, field_system.L, &fieldJp,
                                              &field_system.local_row_of_unknown());
    field_system.reduce_response();
    field_system.halo().exchange_add_current(fieldJp.data().data(), 3);
}

const Operator& SimulationEcsimBase::predict_electric_field(Field3d& Ep, const Field3d& E, const Field3d& E_ex,
                                                            const Field3d& B, Field3d& J) {
    RECORD_TIMER;
    const double dt = dt_;

    // (I-M+L) Ep = E + dt/2 (curlB B - J) - L E_external.
    timer::commonTimer timerRhs("make rhs");
    if (curlB_cached_.capacity() != B.capacity()) {
        curlB_cached_.resize(B.sizes(), B.nd());
    }
    if (rhs_scratch_.capacity() != E.capacity()) {
        rhs_scratch_.resize(E.sizes(), E.nd());
    }
    field_system.fused_predictor_rhs(E, B, J, dt, curlB_cached_, rhs_scratch_);
    curlB_cached_valid_ = (&B == &fieldB);
    // Avoid a sparse product and an Allgatherv when external field is zero.
    int nonzero = 0;
    {
        const Vector3I lo = field_system.halo().lo();
        const Vector3I hi = field_system.halo().hi();
        const int ny = E_ex.sizes().y(), nz = E_ex.sizes().z();
        const int zlen = 3 * (hi.z() - lo.z());
        const double* __restrict__ ex_ptr = E_ex.data().data();
#pragma omp parallel for collapse(2) schedule(static) reduction(| : nonzero)
        for (int i = lo.x(); i < hi.x(); ++i) {
            for (int j = lo.y(); j < hi.y(); ++j) {
                const int base = 3 * ((i * ny + j) * nz + lo.z());
                int loc = 0;
#pragma omp simd reduction(| : loc)
                for (int k = 0; k < zlen; ++k) {
                    loc |= ex_ptr[base + k] != 0.0;
                }
                nonzero |= loc;
            }
        }
    }
    Mpi::allreduce_max(nonzero);
    const bool apply_ext = (nonzero != 0);
    if (&E_ex == &fieldE_external) {
        has_external_E_ = apply_ext;
        if (apply_ext && fieldE_full_scratch_.capacity() != E.capacity()) {
            fieldE_full_scratch_.resize(E.sizes(), E.nd());
        }
    }
    if (apply_ext) {
        field_system.prolong(field_system.apply_response(E_ex), Ep);
        const Vector3I lo = field_system.halo().lo();
        const Vector3I hi = field_system.halo().hi();
        const int ny = E.sizes().y(), nz = E.sizes().z();
        const int zlen = 3 * (hi.z() - lo.z());
        double* __restrict__ rptr = rhs_scratch_.data().data();
        const double* __restrict__ ep_ptr = Ep.data().data();
#pragma omp parallel for collapse(2) schedule(static)
        for (int i = lo.x(); i < hi.x(); ++i) {
            for (int j = lo.y(); j < hi.y(); ++j) {
                const int base = 3 * ((i * ny + j) * nz + lo.z());
#pragma omp simd
                for (int k = 0; k < zlen; ++k) {
                    rptr[base + k] -= ep_ptr[base + k];
                }
            }
        }
    }
    impose_dirichlet_rhs(rhs_scratch_, bc_handler.electric_dirichlet(domain), domain);
    if (field_system.has_fixed_columns()) {
        field_system.halo().exchange_halo(rhs_scratch_.data().data(), 3);
    }
    const Field3d rhs = field_system.restrict_rhs_local(rhs_scratch_);
    timerRhs.finish();
    const Operator& A = field_system.predictor_matrix();
    Field3d solution = field_system.restrict_local(E);
    const double err = field_system.solve_predictor(A, rhs, solution);
    field_system.prolong_local(solution, rhs_scratch_, Ep);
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
    has_external_E_ = false;
    if (auto e_cfg = create_electric_field_config(system_config, "ExternalFieldE")) {
        e_cfg->apply(fieldE_external, domain);
        const double norm = fieldE_external.norm();
        has_external_E_ = (norm != 0.0);
        std::cout << "Electric field config: " << norm << std::endl;
    }
    curlB_cached_.resize(domain.size(), 3);
    curlB_cached_.setZero();
    rhs_scratch_.resize(domain.size(), 3);
    rhs_scratch_.setZero();
    if (has_external_E_) {
        fieldE_full_scratch_.resize(domain.size(), 3);
        fieldE_full_scratch_.setZero();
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
    if (damping_parameters_.type != DampingType::None) {
        field_system.halo().exchange_halo(fieldEn.data().data(), 3);
        field_system.halo().exchange_halo(fieldBn.data().data(), 3);
    }
    field_system.copy_padded(fieldEn, fieldE);
    field_system.copy_padded(fieldBn, fieldB);
    field_system.zero_padded(fieldJp);
    curlB_cached_valid_ = false;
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
    if (Mpi::num_procs() > 1) {
        bool need_global = false;
        for (const auto& out : outputs_) {
            if (out->needs_global_fields(timestep)) {
                need_global = true;
                break;
            }
        }
        if (need_global) {
            field_system.halo().gather_all(fieldEn.data().data(), 3);
            field_system.halo().gather_all(fieldBn.data().data(), 3);
            field_system.halo().gather_all(fieldEp.data().data(), 3);
            field_system.halo().gather_all(fieldE.data().data(), 3);
            field_system.halo().gather_all(fieldB.data().data(), 3);
            field_system.halo().gather_all(fieldJp.data().data(), 3);
        }
    }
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
