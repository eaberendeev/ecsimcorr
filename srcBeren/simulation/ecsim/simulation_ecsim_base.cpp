// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_base.h"

#include <cmath>
#include <iostream>
#include <unordered_map>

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
    field_system.update_coverage(species, occupied_cells_);
    field_system.zero_response();
    ecsim_response::accumulate_species<SHAPE>(species, fieldBFull, domain, dt, field_system.unknown_index,
                                              field_system.response_layout, field_system.L, &fieldJp,
                                              &field_system.local_row_of_unknown());
    field_system.reduce_response();
    field_system.exchange_add_current(fieldJp);
}

const Operator& SimulationEcsimBase::predict_electric_field(Field3d& Ep, const Field3d& E, const Field3d& E_ex,
                                                            const Field3d& B, Field3d& J) {
    RECORD_TIMER;
    const double dt = dt_;

    // (I-M+L) Ep = E + dt/2 (curlB B - J) - L E_external.
    timer::commonTimer timerRhs("make rhs");
    if (curlB_cached_.capacity() != B.capacity() || curlB_cached_.origin() != B.origin()) {
        field_system.allocate_field(curlB_cached_, B.nd());
    }
    if (rhs_scratch_.capacity() != E.capacity() || rhs_scratch_.origin() != E.origin()) {
        field_system.allocate_field(rhs_scratch_, E.nd());
    }
    field_system.fused_predictor_rhs(E, B, J, dt, curlB_cached_, rhs_scratch_);
    curlB_cached_valid_ = (&B == &fieldB);

    // Avoid a sparse product when external field is zero.
    int nonzero = 0;
    {
        const Vector3I lo = field_system.halo().lo();
        const Vector3I hi = field_system.halo().hi();
        const int zlen = 3 * (hi.z() - lo.z());
        const double* __restrict__ ex_ptr = E_ex.data().data();
#pragma omp parallel for collapse(2) schedule(static) reduction(| : nonzero)
        for (int i = lo.x(); i < hi.x(); ++i) {
            for (int j = lo.y(); j < hi.y(); ++j) {
                const int base = E_ex.local_flat_index(i, j, lo.z(), 0);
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
        if (apply_ext &&
            (fieldE_full_scratch_.capacity() != E.capacity() || fieldE_full_scratch_.origin() != E.origin())) {
            field_system.allocate_field(fieldE_full_scratch_, E.nd());
        }
    }
    if (apply_ext) {
        const Field3d ext_resp = field_system.apply_response_local(E_ex);
        field_system.prolong_local(ext_resp, Ep);
        const Vector3I lo = field_system.halo().lo();
        const Vector3I hi = field_system.halo().hi();
        const int zlen = 3 * (hi.z() - lo.z());
        double* __restrict__ rptr = rhs_scratch_.data().data();
        const double* __restrict__ ep_ptr = Ep.data().data();
#pragma omp parallel for collapse(2) schedule(static)
        for (int i = lo.x(); i < hi.x(); ++i) {
            for (int j = lo.y(); j < hi.y(); ++j) {
                const int ro = rhs_scratch_.local_flat_index(i, j, lo.z(), 0);
                const int eo = Ep.local_flat_index(i, j, lo.z(), 0);
#pragma omp simd
                for (int k = 0; k < zlen; ++k) {
                    rptr[ro + k] -= ep_ptr[eo + k];
                }
            }
        }
    }
    impose_dirichlet_rhs(rhs_scratch_, bc_handler.electric_dirichlet(domain), domain);
    if (field_system.has_fixed_columns()) {
        field_system.exchange_halo(rhs_scratch_);
    }
    const Field3d rhs = field_system.restrict_rhs_local(rhs_scratch_);
    timerRhs.finish();
    const Operator& A = field_system.predictor_matrix();
    Field3d solution = field_system.restrict_local(E);
    const double err = field_system.solve_predictor(A, rhs, solution, /*local_vectors=*/true);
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

    field_system.allocate_field(fieldJp, 3);
    field_system.allocate_field(fieldE, 3);
    field_system.allocate_field(fieldEn, 3);
    field_system.allocate_field(fieldEp, 3);
    field_system.allocate_field(fieldB, 3);
    field_system.allocate_field(fieldBn, 3);
    field_system.allocate_field(fieldBInit, 3);
    field_system.allocate_field(fieldBFull, 3);
    field_system.allocate_field(fieldE_external, 3);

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
    field_system.exchange_halo(fieldE);
    field_system.exchange_halo(fieldB);

    // fieldEn должен получить уже установленный Дирихле-профиль fieldE
    fieldEn = fieldE;
    fieldBn = fieldB;

    // Поле-шаблон предписанных er0-значений (нули вне кольца) для учёта работы
    field_system.allocate_field(fieldE0, 3);
    fieldE0.setZero();
    bc_handler.init_electric_field(fieldE0, domain);

    fieldE_external.setZero();
    has_external_E_ = false;
    if (std::unique_ptr<ElectricFieldConfig> e_cfg = create_electric_field_config(system_config, "ExternalFieldE")) {
        e_cfg->apply(fieldE_external, domain);
        field_system.exchange_halo(fieldE_external);
        const double norm =
            std::sqrt(dot_product_sum(fieldE_external, fieldE_external, {Vector3I(0, 0, 0), domain.size()}));
        has_external_E_ = (norm != 0.0);
        if (Mpi::is_root()) {
            std::cout << "Electric field config: " << norm << std::endl;
        }
    }
    field_system.allocate_field(curlB_cached_, 3);
    curlB_cached_.setZero();
    field_system.allocate_field(rhs_scratch_, 3);
    rhs_scratch_.setZero();
    if (has_external_E_) {
        field_system.allocate_field(fieldE_full_scratch_, 3);
        fieldE_full_scratch_.setZero();
    }

    fieldBInit.setZero();
    if (std::unique_ptr<MagneticFieldConfig> b_cfg = create_magnetic_field_config(system_config, "ExternalFieldB")) {
        b_cfg->apply(fieldBInit, domain);
        field_system.exchange_halo(fieldBInit);
    }
}

void SimulationEcsimBase::init_particles(const nlohmann::json& j) {
    Simulation::init_particles(j);
    for (Species::value_type& kv : species) {
        field_system.allocate_field(kv.second->currentOnGrid, 3);
        kv.second->currentOnGrid.setZero();
    }
}

void SimulationEcsimBase::prepare_step(const int timestep) {
    RECORD_TIMER;
    const double dt = dt_;
    for (Species::value_type& kv : species) {
        ParticlesArray& sp = *kv.second;
        sp.begin_step();
        sp.step_state.injection_energy =
            inject_particles_step(sp, particle_sources.at(sp.name()).injection, timestep, domain, dt,
                                  system_config.value("co_locate_species", true));
    }

    dampingEnergy_ = damping_fields(fieldEn, fieldBn, domain, damping_parameters_);
    if (damping_parameters_.type != DampingType::None) {
        field_system.exchange_halo(fieldEn);
        field_system.exchange_halo(fieldBn);
    }
    field_system.copy_padded(fieldEn, fieldE);
    field_system.copy_padded(fieldBn, fieldB);
    field_system.zero_padded(fieldJp);
    curlB_cached_valid_ = false;
}

SimulationEcsimBase::~SimulationEcsimBase() = default;

bool SimulationEcsimBase::has_global_field_outputs() const {
    if (!system_config.contains("diagnostics") || !system_config["diagnostics"].is_object()) {
        return false;
    }
    const nlohmann::json& diag = system_config["diagnostics"];
    if (!diag.contains("outputs") || !diag["outputs"].is_array()) {
        return false;
    }
    for (const nlohmann::json& cfg : diag["outputs"]) {
        if (!cfg.is_object() || !cfg.contains("type") || !cfg["type"].is_string()) {
            continue;
        }
        const std::string type = cfg["type"].get<std::string>();
        if (type == "fields_2d" || type == "fields_3d" || type == "full3d_all" || type == "probes" ||
            type == "recovery") {
            return true;
        }
    }
    return false;
}

void SimulationEcsimBase::make_diagnostic(const int timestep) {
    RECORD_TIMER;

    if (timestep == 0) {
        timer::commonTimer timerPrepare("zero-step diagnostic");
        fieldEp.setZero();

        for (Species::value_type& kv : species) {
            kv.second->currentOnGrid.setZero();
        }
    }

    initialize_diagnostic_outputs();
    prepare_diagnostic_currents();
    diagnostic_values(*diagnostic_ptr_);

    bool need_global_fields = false;
    bool need_global_currents = false;
    if (Mpi::num_procs() > 1) {
        for (const std::unique_ptr<IDiagnosticOutput>& out : outputs_) {
            if (out->needs_global_fields(timestep)) {
                need_global_fields = true;
            }
            if (out->needs_global_currents(timestep)) {
                need_global_currents = true;
            }
        }
    }

    if (need_global_fields) {
        if (diag_uses_global_buffers_) {
            field_system.gather_field(fieldEn, diag_fieldEn_);
            field_system.gather_field(fieldBn, diag_fieldBn_);
        } else {
            field_system.halo().gather_all_global(fieldEn.data().data(), 3);
            field_system.halo().gather_all_global(fieldBn.data().data(), 3);
        }
    }

    // Temporarily swap local per-species currentOnGrid with gathered global buffers
    // ONLY on timesteps where a current slice/3D dump is actually written.
    std::unordered_map<std::string, Field3d> saved_local_currents;
    if (need_global_currents) {
        for (Species::value_type& kv : species) {
            ParticlesArray& sp = *kv.second;
            if (sp.currentOnGrid.is_local()) {
                Field3d global_j;
                field_system.gather_field(sp.currentOnGrid, global_j);
                saved_local_currents.emplace(kv.first, std::move(sp.currentOnGrid));
                sp.currentOnGrid = std::move(global_j);
            } else {
                field_system.halo().gather_all_global(sp.currentOnGrid.data().data(), 3);
            }
        }
    }

    const Field3d& out_En = diag_uses_global_buffers_ ? diag_fieldEn_ : fieldEn;
    const Field3d& out_Bn = diag_uses_global_buffers_ ? diag_fieldBn_ : fieldBn;
    const Field3d& out_E_ext = diag_uses_global_buffers_ ? diag_fieldE_external_ : fieldE_external;
    const Field3d& out_BInit = diag_uses_global_buffers_ ? diag_fieldBInit_ : fieldBInit;

    write_diagnostics(timestep, *diagnostic_ptr_,
                      {domain, species, out_En, out_Bn, out_E_ext, out_BInit, bc_handler, diagnostic_density_shape()},
                      outputs_);

    for (std::pair<const std::string, Field3d>& saved : saved_local_currents) {
        species.at(saved.first)->currentOnGrid = std::move(saved.second);
    }
}

void SimulationEcsimBase::initialize_diagnostic_outputs() {
    RECORD_TIMER;
    if (!diagnostic_ptr_) {
        nlohmann::json diagnostic_config =
            system_config.contains("diagnostics") ? system_config["diagnostics"] : nlohmann::json::object();
        diag_uses_global_buffers_ = field_system.halo().use_local_storage() && has_global_field_outputs();
        if (diag_uses_global_buffers_) {
            diag_fieldEn_.resize(domain.size(), 3);
            diag_fieldBn_.resize(domain.size(), 3);
            field_system.gather_field(fieldE_external, diag_fieldE_external_);
            field_system.gather_field(fieldBInit, diag_fieldBInit_);
        }
        const Field3d& out_En = diag_uses_global_buffers_ ? diag_fieldEn_ : fieldEn;
        const Field3d& out_Bn = diag_uses_global_buffers_ ? diag_fieldBn_ : fieldBn;
        const Field3d& out_E_ext = diag_uses_global_buffers_ ? diag_fieldE_external_ : fieldE_external;
        const Field3d& out_BInit = diag_uses_global_buffers_ ? diag_fieldBInit_ : fieldBInit;
        outputs_ = OutputFactory::create(diagnostic_config, domain, species, system_config, out_En, out_Bn, out_E_ext,
                                         out_BInit);
        diagnostic_ptr_ = std::make_unique<Diagnostics>(species);
    }
}

bool SimulationEcsimBase::charge_continuity_requested(int timestep) {
    initialize_diagnostic_outputs();
    for (const std::unique_ptr<IDiagnosticOutput>& output : outputs_) {
        if (output->checks_charge_continuity(timestep)) {
            return true;
        }
    }
    return false;
}

void SimulationEcsimBase::finalize() {
    for (std::unique_ptr<IDiagnosticOutput>& out : outputs_) {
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
