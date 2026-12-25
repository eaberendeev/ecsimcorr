// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_corr.h"

#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

#include "algorithms_ecsim_corr.h"
#include "coupling/current.h"
#include "diagnostics/DensityMeasurements.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/EnergyMeasurements.h"
#include "fields/Coil.h"
#include "fields/Damping.h"
#include "fields/solverSLE.h"
#include "grid/domain.h"
#include "io/recovery.h"
#include "io/text_input.h"
#include "particles/particle_array.h"
#include "runtime/log_macros.h"
#include "runtime/profiler.h"
#include "simulation/ecsim/algorithms_ecsim.h"
#include "utils/containers.h"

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
    field_system.zero_padded(fieldJe);
}

SimulationEcsimCorr::SecondHalfStepResults SimulationEcsimCorr::advance_velocities_and_deposit_second_half_current() {
    RECORD_TIMER;
    const double dt = dt_;

    // fieldBFull is already computed on [pad_lo, pad_hi) in drift_half_step_and_assemble_response.
    const Field3d* fieldE_full = &fieldEp;
    if (has_external_E_) {
        field_system.sum_padded(fieldEp, fieldE_external, fieldE_full_scratch_);
        fieldE_full = &fieldE_full_scratch_;
    }

    SecondHalfStepResults second_half_step;
    for (std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        ParticlesArray& sp = kv.second.get();
        SpeciesSecondHalfStep& result = second_half_step[sp.name()];
        fused_push_and_deposit<SHAPE_CH>(sp, *fieldE_full, fieldBFull, dt, sp.currentOnGrid, result.predictor_power,
                                         bc_handler.path_policy(sp, domain, &result.boundary_events), &result.kinetic);
        field_system.exchange_add_current(sp.currentOnGrid);
        Mpi::allreduce_sum(result.predictor_power);
        Mpi::allreduce_sum(result.kinetic);
        field_system.scale_owned(sp.currentOnGrid, 0.5);
        bc_handler.apply_nonperiodic_to_fields(sp.currentOnGrid, FieldType::CURRENT, domain);
    }

    return second_half_step;
}

// A corrector pass deposits the second half-paths in E' like
// advance_velocities_and_deposit_second_half_current, but leaves the particles
// at x^{n+1/2}, v^n and their first half-path current in currentOnGrid.
// fieldJe receives the averaged current of both half-paths.
void SimulationEcsimCorr::deposit_trial_current() {
    RECORD_TIMER;
    field_system.sum_padded(fieldB, fieldBInit, fieldBFull);
    Field3d fieldE_full;
    field_system.allocate_field(fieldE_full, 3);
    field_system.sum_padded(fieldEp, fieldE_external, fieldE_full);

    field_system.zero_padded(fieldJe);
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        const ParticlesArray& sp = kv.second.get();
        // Both half currents are local until exchange_add_current below.
        field_system.copy_padded(sp.currentOnGrid, trial_current_);
        trial_push_and_deposit<SHAPE_CH>(sp, fieldE_full, fieldBFull, dt_, trial_current_,
                                         bc_handler.path_policy(sp, domain));
        field_system.exchange_add_current(trial_current_);
        field_system.scale_owned(trial_current_, 0.5);
        bc_handler.apply_nonperiodic_to_fields(trial_current_, FieldType::CURRENT, domain);
        field_system.add_owned(trial_current_, fieldJe);
    }
}

// Residual of (I-M) E' = E^n + dt/2 (curl B - J_q) on this rank's owned unknowns,
// with J_q the trial point current at E'+E_external and the predictor's Dirichlet
// rows and fixed components.
Field3d SimulationEcsimCorr::quadratic_point_residual() {
    const double dt = dt_;
    Field3d electric;
    field_system.allocate_field(electric, 3);
    field_system.sum_padded(fieldEp, fieldE_external, electric);
    Field3d current;
    field_system.allocate_field(current, 3);
    current.setZero();
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species) {
        deposit_trial_point_current<SHAPE_CH>(entry.second.get(), electric, fieldBFull, dt, current);
    }
    field_system.exchange_add_current(current);
    bc_handler.apply_nonperiodic_to_fields(current, FieldType::CURRENT, domain);
    Field3d curlB_tmp;
    field_system.allocate_field(curlB_tmp, 3);
    Field3d storage_rhs;
    field_system.allocate_field(storage_rhs, 3);
    storage_rhs.setZero();
    field_system.fused_predictor_rhs(fieldE, fieldB, current, dt, curlB_tmp, storage_rhs);
    impose_dirichlet_rhs(storage_rhs, bc_handler.electric_dirichlet(domain), domain);
    if (field_system.has_fixed_columns()) {
        field_system.exchange_halo(storage_rhs);
    }
    const Field3d rhs_local = field_system.restrict_rhs_local(storage_rhs);
    const Field3d im_ep = field_system.apply_IM_local(field_system.restrict_all(fieldEp));
    return rhs_local - im_ep;
}

// Particles are pushed by the predicted field E', while E^{n+1} follows from
// their Esirkepov current, so E' differs from (E^n+E^{n+1})/2. One quasi-Newton
// step towards equality, with the ECSIM response L standing for the derivative
// of that current: (I-M+L) dE = (I-M) ((E^n+E^{n+1})/2 - E'). E^{n+1} itself is
// not needed: (I-M) E^{n+1} = b on the field unknowns, so the right-hand side is
// (I-M) (E^n/2 - E') + b/2.
void SimulationEcsimCorr::refine_predicted_field(const Operator& A) {
    RECORD_TIMER;
    Field3d endpoint_storage;
    field_system.allocate_field(endpoint_storage, 3);
    endpoint_storage.setZero();
    field_system.fused_endpoint_rhs_into(fieldE, curlB_cached_, fieldJe, dt_, endpoint_storage);
    impose_dirichlet_rhs(endpoint_storage, bc_handler.electric_dirichlet(domain), domain);
    if (field_system.has_fixed_columns()) {
        field_system.exchange_halo(endpoint_storage);
    }
    const Field3d endpoint = field_system.restrict_rhs_local(endpoint_storage);
    const Field3d diff_global = 0.5 * field_system.restrict_all(fieldE) - field_system.restrict_all(fieldEp);
    const Field3d rhs = field_system.apply_IM_local(diff_global) + 0.5 * endpoint;
    double rhs_sq = rhs.squaredNorm();
    Mpi::allreduce_sum(rhs_sq);
    if (rhs_sq == 0.0) {
        return;
    }
    Field3d solution(field_system.local_unknowns());
    solution.setZero();
    const double err = field_system.solve_predictor(A, rhs, solution, /*local_vectors=*/true);
    LOG_STEP("  corrector pass: |(I-M)(E_mid-E')|=" << std::sqrt(rhs_sq) << " solver error=" << err << "\n");
    Field3d correction;
    field_system.allocate_field(correction, 3);
    correction.setZero();
    field_system.prolong_local(solution, correction);
    fieldEp += correction;
    bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
}

// First half: x^n -> x^{n+1/2}; v^n is unchanged except at walls.
void SimulationEcsimCorr::drift_half_step_and_assemble_response() {
    RECORD_TIMER;
    const double dt = dt_;

    field_system.sum_padded(fieldB, fieldBInit, fieldBFull);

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

    // L and the predicted current J(x_{n+1/2}, v_n) in one pass.
    assembleLmat2(dt);

    // Discrete filtered-current power <E0,Jp_raw>, measured before the mask.
    filtered_current_power_ = dot_product_sum(fieldE0, fieldJp, bc_handler.active_range(domain.grid));
    bc_handler.apply_nonperiodic_to_fields(fieldJp, FieldType::CURRENT, domain);

    field_system.apply_boundaries_to_L(bc_handler);
}

// The deposited paths already fixed absorption/reflection. Rescale first,
// then apply those saved decisions before redistributing particles.
void SimulationEcsimCorr::correct_particle_energy_and_apply_boundaries(SecondHalfStepResults& second_half_step) {
    RECORD_TIMER;
    const double dt = dt_;

    for (std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        ParticlesArray& sp = kv.second.get();
        SpeciesSecondHalfStep& result = second_half_step.at(sp.name());
        // Rescale velocities first so wall losses and emission see the corrected velocities,
        // then apply saved boundary decisions before redistributing particles across cells.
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

    const double dt = dt_;
    // rho^n is sampled after this step's injection, before either half-drift.
    // No density grid is allocated on unchecked steps.
    continuity_.reset();
    const bool check_continuity = charge_continuity_requested(timestep);
    std::optional<Field3d> charge_before;
    if (check_continuity) {
        charge_before = measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
    }
    advance_neutral_particles(dt);

    drift_half_step_and_assemble_response();

    {
        // --- solve A*E'_{n+1/2}=f(E_n, B_n, J(x_{n+1/2})); A lives through the passes.
        const Operator& A = predict_electric_field(fieldEp, fieldE, fieldE_external, fieldB, fieldJp);
        bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
        // The predictor current Jp and the response L use the linear shape, while the
        // particles feel the compatible quadratic-across force. The mismatch acts as a
        // hyper-resistivity on the transverse field. One quasi-Newton step replaces the
        // linear point current by the compatible one, with I-M+L as the approximate
        // derivative; the trajectory current and the scheme's conservation are untouched.
        if (quadratic_point_predictor_) {
            const Field3d residual = quadratic_point_residual();
            double res_sq = residual.squaredNorm();
            Mpi::allreduce_sum(res_sq);
            Field3d update(field_system.local_unknowns());
            update.setZero();
            const double error = field_system.solve_predictor(A, residual, update, /*local_vectors=*/true);
            Field3d correction;
            field_system.allocate_field(correction, 3);
            correction.setZero();
            field_system.prolong_local(update, correction);
            fieldEp += correction;
            bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
            LOG_STEP("  quadratic predictor: initial residual=" << std::sqrt(res_sq) << " solver error=" << error
                                                                << "\n");
        }
        for (int pass = 0; pass < corrector_passes_; ++pass) {
            deposit_trial_current();
            refine_predicted_field(A);
        }
    }

    // Keep outgoing particles in the same storage until correction and
    // application of these saved decisions. Field solves do not move particles.
    SecondHalfStepResults second_half_step = advance_velocities_and_deposit_second_half_current();
    {
        timer::commonTimer timerCollect("collect_current_local");
        field_system.zero_padded(fieldJe);
        for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
            field_system.add_owned(kv.second.get().currentOnGrid, fieldJe);
        }
    }
    solve_electric_field_from_deposited_current(fieldEn, fieldE, fieldB, fieldJe, dt_);
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);

    correct_particle_energy_and_apply_boundaries(second_half_step);

    // calculate fieldB locally on owned rows + halo sync
    field_system.advance_magnetic_field_local(fieldBn, fieldB, fieldE, fieldEn, dt_);
    bc_handler.apply_to_fields(fieldBn, FieldType::MAGNETIC, domain);

    if (check_continuity) {
        Field3d global_Je;
        field_system.gather_field(fieldJe, global_Je);
        const Field3d charge_after = measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
        // The secondaries are not in charge_after yet; their birth current is not in fieldJe.
        continuity_ = measure_charge_continuity(*charge_before, charge_after, global_Je, maxwell.divE, dt);
    }

    // Secondaries did not contribute to this step's current/response.
    // Make them visible to endpoint diagnostics and the next step.
    add_wall_birth_field();
    bc_handler.flush_species(species);
    for (Species::value_type& kv : species) {
        kv.second->exchange_pending();
        kv.second->reduce_step_state();
    }
}

// Secondaries born on a wall carry its charge back into the domain: their
// birth current enters E^{n+1} as an impulse, -dt J_birth, so div E holds
// their charge in the same step. The change of field energy is a source,
// like the kinetic energy of the secondaries.
void SimulationEcsimCorr::add_wall_birth_field() {
    RECORD_TIMER;
    birth_field_energy_ = 0.0;
    int any_births = has_wall_births(bc_handler.pending_secondaries()) ? 1 : 0;
    Mpi::allreduce_max(any_births);
    if (any_births == 0) {
        return;
    }
    Field3d current(domain.size(), 3);
    current.setZero();
    deposit_wall_birth_current(bc_handler.pending_secondaries(), species, domain, dt_, current);
    allreduce_fields(current);
    bc_handler.apply_to_fields(current, FieldType::CURRENT, domain);
    const IndexRange irange = bc_handler.active_range(domain.grid);
    const double energy_before = 0.5 * dot_product_sum(fieldEn, fieldEn, irange);
    const Vector3I b = fieldEn.storage_begin();
    const Vector3I e = fieldEn.storage_end();
    const int zlen = 3 * (e.z() - b.z());
    double* __restrict__ en_ptr = fieldEn.data().data();
    const double* __restrict__ j_ptr = current.data().data();
#pragma omp parallel for collapse(2) schedule(static)
    for (int i = b.x(); i < e.x(); ++i) {
        for (int j = b.y(); j < e.y(); ++j) {
            const int en_off = fieldEn.local_flat_index(i, j, b.z(), 0);
            const int j_off = current.local_flat_index(i, j, b.z(), 0);
#pragma omp simd
            for (int k = 0; k < zlen; ++k) {
                en_ptr[en_off + k] -= dt_ * j_ptr[j_off + k];
            }
        }
    }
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
