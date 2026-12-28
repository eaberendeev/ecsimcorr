// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_corr.h"

#include <stdexcept>
#include <string>

#include "algorithms_ecsim_corr.h"
#include "coupling/current.h"
#include "diagnostics/DensityMeasurements.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/EnergyMeasurements.h"
#include "runtime/log_macros.h"
#include "runtime/profiler.h"

void SimulationEcsimCorr::init_fields() {
    SimulationEcsimBase::init_fields();
    corrector_passes_ = system_config.value("CorrectorPasses", 0);
    if (corrector_passes_ < 0) {
        throw std::invalid_argument("CorrectorPasses must not be negative");
    }
    quadratic_point_predictor_ = system_config.value("QuadraticPointPredictor", false);
    field_system.allocate_field(fieldJe, 3);
    fieldJe.setZero();
    if (corrector_passes_ > 0) {
        field_system.allocate_field(trial_current_, 3);
    }
}

void SimulationEcsimCorr::prepare_step(int timestep) {
    SimulationEcsimBase::prepare_step(timestep);
    fieldJe.setZero();
}

std::optional<Field3d> SimulationEcsimCorr::begin_continuity_audit(int timestep) {
    // rho^n is sampled after this step's injection, before either half-drift.
    // No density grid is allocated on unchecked steps.
    continuity_.reset();
    if (!charge_continuity_requested(timestep)) {
        return std::nullopt;
    }
    return measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
}

void SimulationEcsimCorr::end_continuity_audit(const std::optional<Field3d>& charge_before) {
    if (!charge_before) {
        return;
    }
    Field3d global_Je;
    field_system.gather_field(fieldJe, global_Je);
    const Field3d charge_after = measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
    // The secondaries are not in charge_after yet; their birth current is not in fieldJe.
    continuity_ = measure_charge_continuity(*charge_before, charge_after, global_Je, maxwell.divE, dt_);
}

// First half: x^n -> x^{n+1/2}; v^n is unchanged except at walls.
void SimulationEcsimCorr::drift_half_step_and_assemble_response() {
    RECORD_TIMER;
    const double dt = dt_;

    sum_fields(fieldB, fieldBInit, fieldBFull);

    for (std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        ParticlesArray& sp = kv.second.get();
        ParticleBoundaryEvents events;
        coupling::drift_and_deposit_current<SHAPE_CH>(sp, 0.5 * dt, sp.currentOnGrid,
                                                      bc_handler.path_policy(sp, domain, &events));
        // Apply the x^n -> x^{n+1/2} decisions before redistribution changes
        // particle addresses. The snapshots are not used after this call.
        if (events.has_outside()) {
            bc_handler.apply_to_particles(sp, species, domain, &events);
        }
        sp.update_cells(domain);
    }

    // Response L and predicted current Jp(x^{n+1/2}, v^n) in one pass.
    assembleLmat2(dt);

    // Discrete filtered-current power <E0, Jp_raw>, measured before the mask.
    filtered_current_power_ = dot_product_sum(fieldE0, fieldJp, bc_handler.active_range(domain.grid));
    bc_handler.apply_nonperiodic_to_fields(fieldJp, FieldType::CURRENT, domain);
    field_system.apply_boundaries_to_L(bc_handler);
}

void SimulationEcsimCorr::predict_and_refine_electric_field() {
    // Solve (I - M + L) E'_{n+1/2} = E^n + (dt/2)(curl B^n - Jp) - L E_ext.
    // The assembled matrix A stays valid across optional refinement passes.
    const Operator& A = predict_electric_field(fieldEp, fieldE, fieldE_external, fieldB, fieldJp);
    bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);

    if (quadratic_point_predictor_) {
        refine_quadratic_point_predictor(A);
    }
    for (int pass = 0; pass < corrector_passes_; ++pass) {
        deposit_trial_current();
        refine_predicted_field(A);
    }
}

// The predictor current Jp and response L use the linear shape, while the
// particles feel the compatible quadratic-across force. One quasi-Newton step
// replaces the linear point current by the compatible one, using I-M+L as the
// approximate Jacobian; trajectory current and conservation are untouched.
void SimulationEcsimCorr::refine_quadratic_point_predictor(const Operator& A) {
    const Field3d residual = quadratic_point_residual();
    const double res_norm = field_system.norm(residual);
    const double error = field_system.solve_and_add_correction(A, residual, fieldEp, bc_handler);
    LOG_STEP("  quadratic predictor: initial residual=" << res_norm << " solver error=" << error << "\n");
}

// Residual of (I-M) E' = E^n + dt/2 (curl B - J_q) on this rank's owned unknowns,
// with J_q the trial point current at E'+E_external and the predictor's Dirichlet
// rows and fixed components.
Field3d SimulationEcsimCorr::quadratic_point_residual() {
    const Field3d& electric = total_predicted_electric_field();
    Field3d current;
    field_system.allocate_field(current, 3);
    current.setZero();
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species) {
        deposit_trial_point_current<SHAPE_CH>(entry.second.get(), electric, fieldBFull, dt_, current);
    }
    field_system.exchange_add_current(current);
    bc_handler.apply_nonperiodic_to_fields(current, FieldType::CURRENT, domain);
    Field3d curlB_tmp;
    field_system.allocate_field(curlB_tmp, 3);
    Field3d storage_rhs;
    field_system.allocate_field(storage_rhs, 3);
    storage_rhs.setZero();
    field_system.fused_predictor_rhs(fieldE, fieldB, current, dt_, curlB_tmp, storage_rhs);
    const Field3d rhs_local = field_system.restrict_dirichlet_rhs(storage_rhs, bc_handler);
    const Field3d im_ep = field_system.apply_IM_local(field_system.restrict_all(fieldEp));
    return rhs_local - im_ep;
}

// A corrector pass deposits the second half-paths in E' like
// push_and_deposit_second_half, but leaves the particles at x^{n+1/2}, v^n and
// their first half-path current in currentOnGrid.
void SimulationEcsimCorr::deposit_trial_current() {
    RECORD_TIMER;
    const Field3d& fieldE_full = total_predicted_electric_field();

    fieldJe.setZero();
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        const ParticlesArray& sp = kv.second.get();
        // Both half currents are local until exchange_add_current below.
        trial_current_ = sp.currentOnGrid;
        trial_push_and_deposit<SHAPE_CH>(sp, fieldE_full, fieldBFull, dt_, trial_current_,
                                         bc_handler.path_policy(sp, domain));
        field_system.exchange_add_current(trial_current_);
        trial_current_ *= 0.5;
        bc_handler.apply_nonperiodic_to_fields(trial_current_, FieldType::CURRENT, domain);
        fieldJe += trial_current_;
    }
}

// One quasi-Newton step towards E' = (E^n + E^{n+1})/2 with L standing for the
// derivative of the deposited current: (I-M+L) dE = (I-M)(E^n/2 - E') + b/2.
void SimulationEcsimCorr::refine_predicted_field(const Operator& A) {
    RECORD_TIMER;
    Field3d endpoint_storage;
    field_system.allocate_field(endpoint_storage, 3);
    endpoint_storage.setZero();
    field_system.fused_endpoint_rhs_into(fieldE, step_curlB_, fieldJe, dt_, endpoint_storage);
    const Field3d endpoint = field_system.restrict_dirichlet_rhs(endpoint_storage, bc_handler);
    const Field3d diff_global = 0.5 * field_system.restrict_all(fieldE) - field_system.restrict_all(fieldEp);
    const Field3d rhs = field_system.apply_IM_local(diff_global) + 0.5 * endpoint;
    const double rhs_norm = field_system.norm(rhs);
    if (rhs_norm == 0.0) {
        return;
    }
    const double err = field_system.solve_and_add_correction(A, rhs, fieldEp, bc_handler);
    LOG_STEP("  corrector pass: |(I-M)(E_mid-E')|=" << rhs_norm << " solver error=" << err << "\n");
}

SimulationEcsimCorr::SecondHalfStepResults SimulationEcsimCorr::push_and_deposit_second_half() {
    RECORD_TIMER;
    const double dt = dt_;
    const Field3d& fieldE_full = total_predicted_electric_field();

    SecondHalfStepResults second_half_step;
    fieldJe.setZero();
    for (std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        ParticlesArray& sp = kv.second.get();
        SpeciesSecondHalfStep& result = second_half_step[sp.name()];
        fused_push_and_deposit<SHAPE_CH>(sp, fieldE_full, fieldBFull, dt, sp.currentOnGrid, result.predictor_power,
                                         bc_handler.path_policy(sp, domain, &result.boundary_events), &result.kinetic);
        field_system.exchange_add_current(sp.currentOnGrid);
        sp.currentOnGrid *= 0.5;
        bc_handler.apply_nonperiodic_to_fields(sp.currentOnGrid, FieldType::CURRENT, domain);
        fieldJe += sp.currentOnGrid;
    }
    return second_half_step;
}

void SimulationEcsimCorr::solve_endpoint_electric_field() {
    solve_electric_field_from_deposited_current(fieldEn, fieldE, fieldB, fieldJe, dt_, &step_curlB_);
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);
}

// The deposited paths already fixed absorption/reflection. Rescale velocities
// first so wall losses and emission see corrected velocities, then apply saved
// boundary decisions before redistributing particles across cells.
void SimulationEcsimCorr::correct_particle_energy_and_apply_boundaries(SecondHalfStepResults& second_half_step) {
    RECORD_TIMER;
    const double dt = dt_;

    for (std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        ParticlesArray& sp = kv.second.get();
        SpeciesSecondHalfStep& result = second_half_step.at(sp.name());
        rescale_velocities_for_energy_balance(sp, dt, result.predictor_power, result.kinetic);
        if (result.boundary_events.has_outside()) {
            bc_handler.apply_to_particles(sp, species, domain, &result.boundary_events);
        }
        second_half_step.erase(sp.name());
        sp.update_cells(domain);
    }
}

void SimulationEcsimCorr::make_step(const int timestep) {
    RECORD_TIMER_PARAMS(timestep);
    const std::optional<Field3d> charge_before = begin_continuity_audit(timestep);

    // 1. Neutral drift and charged first half-drift x^n -> x^{n+1/2} + response L, Jp.
    advance_neutral_particles(dt_);
    drift_half_step_and_assemble_response();

    // 2. Implicit predictor E'_{n+1/2} (with optional quadratic/corrector refinement).
    predict_and_refine_electric_field();

    // 3. Boris push v^n -> v' and second half-drift x^{n+1/2} -> x^{n+1} -> Je.
    SecondHalfStepResults second_half = push_and_deposit_second_half();

    // 4. Endpoint Maxwell solve for E^{n+1}, exact energy-balance velocity rescaling, and Faraday B^{n+1}.
    solve_endpoint_electric_field();
    correct_particle_energy_and_apply_boundaries(second_half);
    advance_magnetic_field();

    // 5. Optional charge-continuity check and wall secondary-emission birth impulse.
    end_continuity_audit(charge_before);
    add_wall_birth_field();
    commit_step_secondaries();
}

// Secondaries born on a wall carry its charge back into the domain: their
// birth current enters E^{n+1} as an impulse, -dt J_birth, so div E holds
// their charge in the same step. The change of field energy is a source,
// like the kinetic energy of the secondaries.
void SimulationEcsimCorr::add_wall_birth_field() {
    RECORD_TIMER;
    birth_field_energy_ = 0.0;
    if (!has_wall_births(bc_handler.pending_secondaries())) {
        return;
    }
    Field3d current;
    field_system.allocate_field(current, 3);
    current.setZero();
    deposit_wall_birth_current(bc_handler.pending_secondaries(), species, domain, dt_, current,
                               field_system.periodic());
    field_system.exchange_add_current(current);
    bc_handler.apply_nonperiodic_to_fields(current, FieldType::CURRENT, domain);
    const IndexRange irange = bc_handler.active_range(domain.grid);
    const double energy_before = 0.5 * dot_product_sum(fieldEn, fieldEn, irange);
    add_scaled_field(fieldEn, -dt_, current);
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);
    field_system.exchange_halo(fieldEn);
    birth_field_energy_ = 0.5 * dot_product_sum(fieldEn, fieldEn, irange) - energy_before;
}

void SimulationEcsimCorr::prepare_diagnostic_currents() {
    // Corr retains the deposited path current. Recomputing point current after
    // velocity rescaling/collisions would change its temporal level and work.
}

void SimulationEcsimCorr::diagnostic_values(Diagnostics& diagnostic) const {
    diagnostic.charge_continuity = continuity_;
    measure_corr_energy(diagnostic, species, energy_fields(), bc_handler.active_range(domain.grid), dt_, dampingEnergy_,
                        filtered_current_power_, birth_field_energy_);
}
